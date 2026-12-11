#include "toxal/fem/transient_heat_3d.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <sys/resource.h>

int main(int argc,char** argv) {
    using namespace toxal::fem;
    const auto require=[](bool ok,const char* what){if (!ok) throw std::runtime_error(what);};
    try {
        require(argc==2,"Expected path for exact result trace");
        std::ofstream trace(argv[1],std::ios::binary);
        require(static_cast<bool>(trace),"Cannot open trace");
        const auto bits=[&](std::uint64_t x) {
            for (unsigned i=0;i<64;i+=8) trace.put(static_cast<char>((x>>i)&255U));
        };
        const auto value=[&](double v){bits(std::bit_cast<std::uint64_t>(v));};
        constexpr double area=.125, ratio=1e4, start=.25, step=.125;
        const auto g=[](double t){return 1+.25*t;};
        const auto phi=[](double x){return x<=.5 ? x/ratio : .5/ratio+(x-.5);};
        const auto c=[](double x){return x<=.5 ? 4000. : 4.;};
        const auto temp=[&](double x,double t){return (300+2*t+(40+20*t)*phi(x))/g(t);};
        const auto q=[](double t){return (1+.5*t)*(40+20*t);};
        auto box=make_box_mesh_3d(0,1,0,.5,0,.25,64,64,32);
        TransientHeat3DProblem p;
        p.diffusion.mesh=std::move(box.mesh);
        p.time_dependent_diffusivity=[&](double x,double,double,double t) {
            return (x<=.5 ? ratio : 1.)*g(t)*(1+.5*t);
        };
        p.time_dependent_volumetric_capacity=[&](double x,double,double,double t){return c(x)*g(t);};
        p.time_dependent_source=[&](double x,double,double,double){return c(x)*(2+20*phi(x));};
        const auto& mesh=p.diffusion.mesh;
        for (const auto& v:mesh.nodes) p.initial_temperature.push_back(temp(v.x,start));
        for (const auto& face:box.boundary_faces) {
            const auto on=[&](double x) {
                return std::ranges::all_of(face,[&](auto k){return mesh.nodes[k].x==x;});
            };
            if (on(0)) p.time_dependent_dirichlet_faces.push_back({face,
                [&](double,double,double,double t){return temp(0,t);}});
            if (on(1)) p.time_dependent_robin_faces.push_back({face,
                [](double,double,double,double t){return 10+4*t;},
                [&](double,double,double,double t){return temp(1,t)+q(t)/(10+4*t);}});
        }
        TransientHeat3DOptions o;
        o.scheme=TransientHeat3DScheme::CrankNicolson;
        o.start_time=start; o.time_step=step; o.steps=2;
        o.solver_options={4000,1e-12,1e-13,toxal::linalg::PreconditionerType::IncompleteCholesky0};
        o.retain_step_solutions=false;
        double field_error=0,storage_error=0,reaction_error=0,balance=0;
        std::size_t frames=0,iterations=0;
        o.on_step=[&](std::size_t i,double t,const auto& field) {
            require(i==frames++ && t==start+i*step,"Invalid accepted timeline");
            bits(i); value(t); bits(field.size());
            for (std::size_t j=0;j<field.size();++j) {
                const auto err=std::abs(field[j]-temp(mesh.nodes[j].x,t));
                require(std::isfinite(err),"Nonfinite computed temperature");
                field_error=std::max(field_error,err);
                value(field[j]);
            }
        };
        const auto t0=std::chrono::steady_clock::now();
        const auto r=solve_transient_heat_3d(p,o);
        const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        require(frames==3 && r.diagnostics.size()==2 && r.linear_solvers.size()==2,"Incomplete solve");
        for (std::size_t i=0;i<o.steps;++i) {
            const double a=start+i*step,b=a+step;
            const auto& d=r.diagnostics.at(i);
            const auto& cg=r.linear_solvers.at(i);
            const double heat=area*.5*g(b)*(c(.25)*temp(.25,b)+c(.75)*temp(.75,b));
            const double reaction=area*.5*step*(q(a)+q(b));
            storage_error=std::max(storage_error,std::abs(d.heat_content-heat));
            reaction_error=std::max(reaction_error,std::abs(d.dirichlet_energy+reaction));
            balance=std::max(balance,std::abs(d.balance_residual));
            require(cg.converged && cg.residual_norm<=std::max(1e-13,1e-12*cg.initial_residual_norm),
                    "Unverified CG residual");
            iterations+=cg.iterations;
            value(d.heat_content); value(d.source_energy); value(d.robin_energy);
            value(d.neumann_energy); value(d.dirichlet_energy); value(d.balance_residual);
            bits(cg.iterations); value(cg.initial_residual_norm); value(cg.residual_norm);
        }
        trace.close();
        require(static_cast<bool>(trace),"Failed to write trace");
        struct rusage usage{};
        require(getrusage(RUSAGE_SELF,&usage)==0,"Cannot measure RSS");
        std::cout<<"cells,ratio,frames,iterations,max_field_K,max_storage_J,max_reaction_J,max_balance_J,solver_s,peak_KiB\n"
                 <<std::setprecision(17)<<mesh.elements.size()<<','<<ratio<<','<<frames<<','<<iterations<<','
                 <<field_error<<','<<storage_error<<','<<reaction_error<<','<<balance<<','<<elapsed<<','
                 <<usage.ru_maxrss<<'\n';
        require(field_error<2e-7 && storage_error<1e-5 && reaction_error<1e-6 && balance<1e-6,
                "Manufactured physical gate exceeded");
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n'; return 1;
    }
}
