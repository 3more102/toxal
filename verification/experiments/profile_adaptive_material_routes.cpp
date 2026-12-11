#include "toxal/fem/adaptive_heat_3d.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>
#if defined(__linux__)
#include <sys/resource.h>
#endif

namespace {
using namespace toxal::fem;
void check(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}
double exact(double x,double y,double z,double t) { return 2.+x+2.*y+3.*z+t/4.; }
SymmetricTensor3D tensor(double x) { return {4.+x,3.,2.,.5+x/4.,-.25,.375}; }
constexpr double dt = .5;
}

int main(int argc,char** argv) {
    try {
        check(argc==3,"usage: PROBE 8|32|48 ss|sd|ds|dd");
        const std::string_view size=argv[1], mode=argv[2];
        check(size=="8"||size=="32"||size=="48","invalid grid");
        check(mode=="ss"||mode=="sd"||mode=="ds"||mode=="dd","invalid profile route");
        const unsigned n=size=="8"?8U:(size=="32"?32U:48U);
        auto box=make_box_mesh_3d(0.,1.,0.,1.,0.,1.,n,n,n);
        TransientHeat3DProblem p;
        for (const auto& face:box.boundary_faces) {
            const auto on=[&](auto project,double value) {
                return std::all_of(face.begin(),face.end(),[&](auto id) {
                    return project(box.mesh.nodes[id])==value;
                });
            };
            const auto x=[](auto v){return v.x;};
            const auto y=[](auto v){return v.y;};
            const auto z=[](auto v){return v.z;};
            if(on(x,0.)) {
                p.time_dependent_dirichlet_faces.push_back({face,exact});
            } else if(on(x,1.)) {
                p.time_dependent_robin_faces.push_back({face,
                    [](double,double,double,double){return 2.;},
                    [](double a,double b,double c,double t){return exact(a,b,c,t)+2.875;}});
            } else if(on(y,0.)||on(y,1.)) {
                const double sign=on(y,0.)?1.:-1.;
                p.time_dependent_neumann_faces.push_back({face,
                    [sign](double a,double,double,double){return sign*(7.625+a/4.);}});
            } else {
                check(on(z,0.)||on(z,1.),"unclassified surface");
                const double sign=on(z,0.)?1.:-1.;
                p.time_dependent_neumann_faces.push_back({face,
                    [sign](double,double,double,double){return sign*6.5;}});
            }
        }
        p.diffusion.mesh=std::move(box.mesh);
        const auto& nodes=p.diffusion.mesh.nodes;
        for(const auto& v:nodes) p.initial_temperature.push_back(exact(v.x,v.y,v.z,0.));
        // These counters are valid for the serial callback path only.
        // All four representations return the same materials at every argument.
        std::uint64_t k_calls=0,c_calls=0;
        if(mode[0]=='s') {
            p.diffusion.diffusivity_tensor=[&](double x,double,double){++k_calls; return tensor(x);};
        } else {
            p.time_dependent_diffusivity_tensor=[&](double x,double,double,double){++k_calls; return tensor(x);};
        }
        if(mode[1]=='s') {
            p.volumetric_capacity=[&](double,double,double){++c_calls; return 1.;};
        } else {
            p.time_dependent_volumetric_capacity=[&](double,double,double,double){++c_calls; return 1.;};
        }
        p.time_dependent_source=[](double,double,double,double){return -1.25;};
        AdaptiveHeat3DOptions opt;
        opt.end_time=1.5;
        opt.initial_step=opt.max_step=dt;
        opt.absolute_tolerance=1e-8;
        opt.relative_tolerance=0.;
        opt.solver_options.relative_tolerance=1e-13;
        double max_field_error=0.;
        std::size_t frames=0;
        std::uint64_t fingerprint=14695981039346656037ULL;
        opt.on_step=[&](std::size_t i,double t,const auto& field) {
            check(i==frames++&&i<=3&&t==static_cast<double>(i)*dt&&field.size()==nodes.size(),
                  "wrong accepted grid");
            for(std::size_t j=0;j<nodes.size();++j) {
                const auto& v=nodes[j];
                check(std::isfinite(field[j]),"nonfinite field");
                max_field_error=std::max(max_field_error,std::abs(field[j]-exact(v.x,v.y,v.z,t)));
                auto bits=std::bit_cast<std::uint64_t>(field[j]);
                for(unsigned byte=0;byte<8;++byte) {
                    fingerprint=(fingerprint^(bits&255U))*1099511628211ULL;
                    bits>>=8;
                }
            }
        };
        const auto start=std::chrono::steady_clock::now();
        const auto result=solve_adaptive_heat_3d(p,opt);
        const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        check(frames==4&&result.accepted_steps==3&&result.rejected_steps==0&&
              result.substep_solvers.size()==6&&result.diagnostics.size()==3&&
              result.final_time==opt.end_time&&max_field_error<=1e-8,"discrete field or grid mismatch");
        double max_energy_error=0.;
        std::size_t i=0;
        for(const auto& d:result.diagnostics) {
            check(d.time==static_cast<double>(++i)*dt,"ledger clock mismatch");
            for(double error:{d.heat_content-(5.+d.time/4.),d.source_energy+1.25*dt,
                             d.dirichlet_energy+4.25*dt,d.robin_energy-5.75*dt,
                             d.neumann_energy,d.balance_residual}) {
                check(std::isfinite(error)&&std::abs(error)<=1e-8,"independent energy mismatch");
                max_energy_error=std::max(max_energy_error,std::abs(error));
            }
        }
        std::cout<<std::setprecision(17)<<mode<<','<<n<<','<<p.diffusion.mesh.elements.size()<<','
                 <<nodes.size()<<','<<nodes.size()-1ULL*(n+1)*(n+1)<<','<<k_calls<<','<<c_calls
                 <<','<<result.full_step_operator_builds<<','<<result.half_step_operator_builds
                 <<','<<max_field_error<<','<<max_energy_error<<','<<std::hex<<fingerprint<<std::dec<<'\n';
        std::cerr<<std::setprecision(17)<<mode<<','<<n<<','<<elapsed;
#if defined(__linux__)
        rusage resources{};
        check(getrusage(RUSAGE_SELF,&resources)==0,"missing peak RSS");
        std::cerr<<','<<resources.ru_maxrss;
#endif
        std::cerr<<'\n';
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
