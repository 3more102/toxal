#include "toxal/fem/transient_heat_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <stdexcept>
#include <string_view>

int main(int argc, char** argv) {
    using namespace toxal::fem;
    const auto require = [](bool ok, const char* msg) {
        if (!ok) throw std::runtime_error(msg);
    };
    try {
        require(argc >= 3 && argc <= 6,
                "Usage: verify RATIO absolute|constant|moving [standard|tight] [wide|mega] [checked]");
        const double ratio = std::stod(argv[1]);
        const std::string_view mode = argv[2];
        const std::string_view tolerance=argc>=4 ? argv[3] : "standard";
        const std::string_view scale=argc>=5 ? argv[4] : "wide";
        const bool checked=argc==6 && std::string_view(argv[5])=="checked";
        require(argc<6 || checked,"Unknown balance gate mode");
        const bool tight=tolerance=="tight";
        require(tolerance=="standard" || tight,"Unknown tolerance mode");
        require(scale=="wide" || scale=="mega","Unknown mesh scale");
        require(std::isfinite(ratio) && ratio >= 1.0 && ratio <= 1e10,
                "Ratio outside experiment domain");
        require(mode == "absolute" || mode == "constant" || mode == "moving",
                "Unknown reference mode");
        const bool mega=scale=="mega";
        const std::size_t nx=mega ? 128u : 64u;
        const std::size_t ny=mega ? 128u : 64u;
        const std::size_t nz=mega ? 48u : 32u;
        constexpr double area=.125, start=.25, dt=.125;
        constexpr double budget=1e-6;
        const double base = mode == "absolute" ? 300.0 : 0.0;
        const double drift = mode == "moving" ? 0.0 : 2.0;
        const auto phi = [ratio](double x) {
            return x <= .5 ? x/ratio : .5/ratio + (x-.5);
        };
        const auto exact = [&](double x, double t) {
            return (base+drift*t)+(40+20*t)*phi(x);
        };
        const auto c = [](double x) {return x <= .5 ? 4000.0 : 4.0;};
        auto box=make_box_mesh_3d(0,1,0,.5,0,.25,nx,ny,nz);
        TransientHeat3DProblem p;
        p.diffusion.mesh=std::move(box.mesh);
        const auto& mesh=p.diffusion.mesh;
        for (const auto& cell : mesh.elements) {
            const double x=(mesh.nodes[cell[0]].x+mesh.nodes[cell[1]].x+
                            mesh.nodes[cell[2]].x+mesh.nodes[cell[3]].x)/4;
            p.diffusion.cell_diffusivity.push_back(c(x)>4 ? ratio : 1.0);
        }
        p.volumetric_capacity=[&](double x,double y,double){return c(x)*(1+y);};
        p.diffusion.source=[&](double x,double y,double){return c(x)*(1+y)*(drift+20*phi(x));};
        for (const auto& n : mesh.nodes) p.initial_temperature.push_back(exact(n.x,start));
        for (const auto& face : box.boundary_faces) {
            const auto on=[&](double x) {
                return std::ranges::all_of(face,[&](auto i){return mesh.nodes[i].x == x;});
            };
            if (on(0)) p.time_dependent_dirichlet_faces.push_back({face,
                [&](double,double,double,double t){return base+drift*t;}});
            if (on(1)) p.time_dependent_robin_faces.push_back({face,
                [](double,double,double,double t){return 10+4*t;},
                [&](double,double,double,double t){return exact(1,t)+(40+20*t)/(10+4*t);}});
        }

        // Independent wall conduction from the actual P1 face-adjacent
        // fields. Each wall triangle has one off-wall tetra vertex. Because
        // all three wall vertex temperatures are equal, grad_x is exactly
        // (u_off-u_wall)/dx, with no assembled matrix or PDE residual.
        struct Sample { std::size_t wall, off; };
        std::vector<Sample> wall;
        for (const auto& cell : mesh.elements) {
            unsigned n_on=0;
            std::size_t on=0, off=0;
            for (auto id : cell) {
                if (mesh.nodes[id].x == 0.) { ++n_on; on=id; }
                else off=id;
            }
            if (n_on == 3) {
                require(mesh.nodes[off].x == 1.0/nx,"Unexpected wall tetra width");
                wall.push_back({on,off});
            }
        }
        require(wall.size() == 2*ny*nz,"Incomplete left wall coverage");

        std::array<long double,3> wall_flux{}, rounded_exact_wall_flux{};
        std::size_t published=0;
        double field_err=0, storage_err=0, reaction_err=0, balance=0;
        double geometric_err=0, quantized_err=0, weak_minus_geometric=0;
        double source_err=0, robin_err=0, residual_fraction=0;
        std::size_t iters=0;
        bool solved_ok=false, balance_reject=false;
        std::size_t rejected_step=0;
        double rejected_time=0, rejected_residual=0;
        std::string diagnostic;
        TransientHeat3DOptions o;
        o.start_time=start; o.time_step=dt; o.steps=2;
        o.scheme=TransientHeat3DScheme::CrankNicolson;
        o.retain_step_solutions=false;
        o.solver_options={4000,tight ? 1e-14 : 1e-12,tight ? 1e-15 : 1e-13,
                           toxal::linalg::PreconditionerType::IncompleteCholesky0};
        o.on_step=[&](std::size_t step,double t,const auto& u) {
            require(step == published && step < wall_flux.size(),
                    "Unexpected callback index");
            require(u.size() == mesh.nodes.size(),"Incomplete field");
            for (std::size_t i=0;i<u.size();++i) {
                const double e=std::abs(u[i]-exact(mesh.nodes[i].x,t));
                require(std::isfinite(e),"Non-finite field");
                field_err=std::max(field_err,e);
            }
            for (const auto& [on,off] : wall) {
                require(u[on]==exact(0,t),"Unexpected wall temperature");
                wall_flux[step] += static_cast<long double>(u[off])-u[on];
                rounded_exact_wall_flux[step] +=
                    static_cast<long double>(exact(mesh.nodes[off].x,t))-exact(0,t);
            }
            const long double factor=-static_cast<long double>(ratio)*nx*area/wall.size();
            wall_flux[step]*=factor;
            rounded_exact_wall_flux[step]*=factor;
            ++published;
        };
        try {
            const auto result=checked ? solve_transient_heat_3d_with_balance_limit(p,budget,o)
                                      : solve_transient_heat_3d(p,o);
            require(published == 3 && result.diagnostics.size() == 2 &&
                    result.linear_solvers.size() == 2, "Incomplete solution");
            for (std::size_t k=0;k<o.steps;++k) {
                const auto t=start+(k+1)*dt;
                const auto& d=result.diagnostics.at(k);
                const auto& solver=result.linear_solvers.at(k);
                const double heat=area*1.25*.5*(c(.25)*exact(.25,t)+c(.75)*exact(.75,t));
                const double analytical=-area*dt*(40+20*(t-.5*dt));
                const double source=area*1.25*.5*dt*
                    (c(.25)*(drift+20*phi(.25))+c(.75)*(drift+20*phi(.75)));
                source_err=std::max(source_err,std::abs(d.source_energy-source));
                robin_err=std::max(robin_err,std::abs(d.robin_energy+analytical));
                require(d.neumann_energy==0.0, "Unexpected Neumann exchange");
                const auto geometric=(wall_flux[k]+wall_flux[k+1])*(dt*.5);
                const auto quantized=(rounded_exact_wall_flux[k]+rounded_exact_wall_flux[k+1])*(dt*.5);
                storage_err=std::max(storage_err,std::abs(d.heat_content-heat));
                reaction_err=std::max(reaction_err,std::abs(d.dirichlet_energy-analytical));
                balance=std::max(balance,std::abs(d.balance_residual));
                geometric_err=std::max(geometric_err,static_cast<double>(std::abs(geometric-analytical)));
                quantized_err=std::max(quantized_err,static_cast<double>(std::abs(quantized-analytical)));
                weak_minus_geometric=std::max(weak_minus_geometric,
                    static_cast<double>(std::abs(d.dirichlet_energy-geometric)));
                const double gate=std::max(o.solver_options.absolute_tolerance,
                    o.solver_options.relative_tolerance*solver.initial_residual_norm);
                residual_fraction=std::max(residual_fraction,solver.residual_norm/gate);
                require(solver.converged && std::isfinite(solver.residual_norm) &&
                        solver.residual_norm<=gate,"Returned result misses CG gate");
                iters+=solver.iterations;
            }
            solved_ok=true;
        } catch (const TransientHeat3DBalanceLimitExceeded& e) {
            require(checked && e.limit_joules()==budget && published==e.step(),
                    "Balance rejection published the invalid frame");
            rejected_step=e.step();
            rejected_time=e.time();
            rejected_residual=e.residual_joules();
            balance_reject=true;
        } catch (const std::runtime_error& e) {
            diagnostic=e.what();
            require(diagnostic.starts_with("Transient 3D step ") &&
                    diagnostic.find(" failed: ") != std::string::npos,e.what());
        }
        const char* classification = balance_reject ? "balance_reject" :
            !solved_ok ? "linear_reject" :
            field_err<=2e-7 && storage_err<=1e-5 && reaction_err<=budget &&
            balance<=budget && geometric_err<=budget && source_err<=budget && robin_err<=budget ? "pass" : "physical_reject";
        std::cout<<std::setprecision(17)<<mesh.elements.size()<<','<<ratio<<','<<mode<<','<<tight<<','
                 <<checked<<','<<classification<<','<<published<<',';
        if (solved_ok) {
            std::cout<<iters<<','<<residual_fraction<<','<<field_err<<','<<storage_err<<','
                     <<reaction_err<<','<<geometric_err<<','<<quantized_err<<','<<weak_minus_geometric<<','<<balance<<','<<source_err<<','<<robin_err;
        } else {
            std::cout<<",,,,,,,,,,";
            std::cerr<<diagnostic<<'\n';
        }
        std::cout<<',';
        if (balance_reject) {
            std::cout<<rejected_step<<','<<rejected_time<<','<<rejected_residual;
        } else {
            std::cout<<",,";
        }
        std::cout<<'\n';
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n'; return 1;
    }
}
