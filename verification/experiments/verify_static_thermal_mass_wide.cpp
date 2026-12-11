#include "toxal/fem/transient_heat_3d.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

int main(int argc,char** argv) {
    using namespace toxal::fem;
    const auto require=[](bool ok,const char* msg) {
        if (!ok) throw std::runtime_error(msg);
    };
    try {
        const std::string_view mode=argc==2 ? argv[1] : "";
        const bool tight=mode=="--high-tight";
        const bool high=mode=="--high" || tight;
        require(argc==1 || high,"Expected no args, --high or --high-tight");
        const double ratio=high ? 1e6 : 1e4;
        constexpr double area=0.125, start=0.25, dt=0.125;
        const auto phi=[ratio](double x){ return x<=0.5 ? x/ratio : 0.5/ratio+(x-0.5); };
        const auto exact=[&](double x,double t){return 300+2*t+(40+20*t)*phi(x);};
        const auto c=[](double x){return x<=0.5 ? 4000.0 : 4.0;};
        auto box=make_box_mesh_3d(0,1,0,0.5,0,0.25,64,64,32);
        TransientHeat3DProblem p;
        p.diffusion.mesh=std::move(box.mesh);
        for (const auto& cell:p.diffusion.mesh.elements) {
            const double x=(p.diffusion.mesh.nodes[cell[0]].x + p.diffusion.mesh.nodes[cell[1]].x +
                            p.diffusion.mesh.nodes[cell[2]].x + p.diffusion.mesh.nodes[cell[3]].x)/4;
            p.diffusion.cell_diffusivity.push_back(x<=0.5 ? ratio : 1.0);
        }
        p.volumetric_capacity=[&](double x,double y,double){return c(x)*(1+y);};
        p.diffusion.source=[&](double x,double y,double){return c(x)*(1+y)*(2+20*phi(x));};
        for (const auto& n:p.diffusion.mesh.nodes) p.initial_temperature.push_back(exact(n.x,start));
        for (const auto& face:box.boundary_faces) {
            const auto on=[&](double x) {
                return std::ranges::all_of(face,[&](auto i){return p.diffusion.mesh.nodes[i].x==x;});
            };
            if (on(0)) p.time_dependent_dirichlet_faces.push_back({face,
                [](double,double,double,double t){return 300+2*t;}});
            if (on(1)) p.time_dependent_robin_faces.push_back({face,
                [](double,double,double,double t){return 10+4*t;},
                [&](double,double,double,double t){return exact(1,t)+(40+20*t)/(10+4*t);}});
        }
        TransientHeat3DOptions o;
        o.start_time=start; o.time_step=dt; o.steps=2;
        o.scheme=TransientHeat3DScheme::CrankNicolson;
        o.solver_options={4000,tight ? 1e-14 : 1e-12,tight ? 1e-15 : 1e-13,toxal::linalg::PreconditionerType::IncompleteCholesky0};
        double field_error=0, heat_error=0, reaction_error=0, balance=0;
        o.on_step=[&](std::size_t,double time,const auto& u) {
            for (std::size_t i=0;i<u.size();++i) {
                const double e=std::abs(u[i]-exact(p.diffusion.mesh.nodes[i].x,time));
                require(std::isfinite(e),"Non-finite field");
                field_error=std::max(field_error,e);
            }
        };
        const auto result=solve_transient_heat_3d(p,o);
        std::size_t iters=0;
        for (std::size_t k=0;k<o.steps;++k) {
            const auto t=start+(k+1)*dt;
            const auto& d=result.diagnostics.at(k);
            const auto& solver=result.linear_solvers.at(k);
            const double heat=area*1.25*0.5*(c(0.25)*exact(0.25,t)+c(0.75)*exact(0.75,t));
            heat_error=std::max(heat_error,std::abs(d.heat_content-heat));
            const double reaction=area*dt*(40+20*(t-0.5*dt));
            reaction_error=std::max(reaction_error,std::abs(d.dirichlet_energy+reaction));
            balance=std::max(balance,std::abs(d.balance_residual));
            require(solver.converged &&
                    solver.residual_norm<=std::max(o.solver_options.absolute_tolerance,
                        o.solver_options.relative_tolerance*solver.initial_residual_norm),
                    "Wide IC(0) did not meet the unmodified CG residual gate");
            iters+=solver.iterations;
        }
        std::cout<<std::setprecision(17)
                 <<"cells,K_ratio,iterations,max_field_K,max_storage_J,max_reaction_J,max_balance_J\n"
                 <<p.diffusion.mesh.elements.size()<<','<<ratio<<','<<iters<<','<<field_error<<','
                 <<heat_error<<','<<reaction_error<<','<<balance<<'\n';
        require(field_error<2e-7 && heat_error<1e-5 && reaction_error<1e-6 && balance<1e-6,
                "Wide static-mass physical gate exceeded");
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n'; return 1;
    }
}
