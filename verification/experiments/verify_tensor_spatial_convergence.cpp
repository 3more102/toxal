#include "space_time_tensor_fixture.hpp"
#include "toxal/fem/error_norms_3d.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>

#if defined(__linux__)
#include <sys/resource.h>
#endif

namespace {
using namespace thermal_tensor_witness;
constexpr double dt=.25;
constexpr std::size_t steps=4;
double exact(double x,double y,double z,double t) {
    return temperature(x,y,z,t)+x*(1.-x);
}

struct Evidence {
    ErrorNorms3D norms{};
    double storage_error{}, robin_error{}, reaction_error{}, balance{}, solve_seconds{};
};

Evidence run(unsigned n, bool omit_curvature_flux) {
    auto p=make_problem(n,"full");
    const auto& mesh=p.diffusion.mesh;
    for (std::size_t i=0; i<mesh.nodes.size(); ++i) {
        const auto& v=mesh.nodes[i];
        p.initial_temperature[i]=exact(v.x,v.y,v.z,0.);
    }
    for (auto& face:p.time_dependent_robin_faces) {
        face.ambient_value=[](double x,double y,double z,double t) {
            return exact(x,y,z,t)+.75/(2.+t);
        };
    }
    if (!omit_curvature_flux) {
        for (auto& face:p.time_dependent_neumann_faces) {
            const auto on=[&](auto coord,double limit) {
                return std::all_of(face.face.begin(),face.face.end(),[&](auto j){
                    return coord(mesh.nodes[j])==limit;
                });
            };
            const auto y=[](const auto& v){return v.y;};
            const auto z=[](const auto& v){return v.z;};
            const bool is_y=on(y,0.) || on(y,1.);
            check(is_y || on(z,0.) || on(z,1.),"unexpected Neumann face");
            const double sign=(on(y,0.) || on(z,0.)) ? 1. : -1.;
            face.outward_flux=[base=face.outward_flux,sign,is_y](double x,double y0,double z0,double t) {
                const double cross=is_y ? .5+x/4. : -.25;
                return base(x,y0,z0,t)+sign*cross*(1.-2.*x);
            };
        }
    }
    p.time_dependent_source=[base=p.time_dependent_source](double x,double y,double z,double t) {
        return base(x,y,z,t)+x*(1.-x)/4.+8.+(1.+t/4.)*(4.*x-1.);
    };
    p.source_quadrature=TransientHeatSourceQuadrature3D::DegreeThree;
    TransientHeat3DOptions opts;
    opts.scheme=TransientHeat3DScheme::CrankNicolson;
    opts.time_step=dt;
    opts.steps=steps;
    opts.retain_step_solutions=false;
    opts.solver_options.relative_tolerance=1e-13;
    opts.solver_options.preconditioner=toxal::linalg::PreconditionerType::IncompleteCholesky0;
    Evidence evidence;
    std::size_t accepted=0;
    opts.on_accepted_step=[&](std::size_t i,const auto&,const auto& row,const auto& solve) {
        ++accepted;
        check(solve.converged && i==accepted && row.time==static_cast<double>(i)*dt,
              "unexpected accepted step");
        const double t=row.time, m=t-dt/2.;
        const double analytical_storage=storage(t)+(1.+t/4.)/6.;
        const double analytical_source=dt*(9.+1./24.+m/8.);
        check(std::abs(row.source_energy-analytical_source)<1e-9,"wrong source integral");
        check(std::abs(row.neumann_energy)<1e-9,"nonzero paired Neumann integral");
        check(std::isfinite(row.balance_residual) && std::abs(row.balance_residual)<1e-9,
              "discrete heat budget did not close");
        for (double value:{row.heat_content,row.robin_energy,row.dirichlet_energy}) {
            check(std::isfinite(value),"nonfinite integrated thermal quantity");
        }
        evidence.storage_error=std::max(evidence.storage_error,std::abs(row.heat_content-analytical_storage));
        evidence.robin_error=std::max(evidence.robin_error,std::abs(row.robin_energy-.75*dt));
        evidence.reaction_error=std::max(evidence.reaction_error,std::abs(row.dirichlet_energy+8.25*dt));
        evidence.balance=std::max(evidence.balance,std::abs(row.balance_residual));
    };
    const auto started=std::chrono::steady_clock::now();
    const auto actual=solve_transient_heat_3d(p,opts);
    evidence.solve_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
    check(accepted==steps && actual.final_time==1.,"incomplete time history");
    const ExactScalarField3D oracle{
        [](double x,double y,double z){return exact(x,y,z,1.);},
        [](double x,double,double){return 2.-2.*x;},
        [](double,double,double){return 2.;},[](double,double,double){return 3.;}
    };
    evidence.norms=compute_error_norms_3d(mesh,actual.temperature,oracle);
    check(std::isfinite(evidence.norms.l2) && evidence.norms.l2>0. &&
          std::isfinite(evidence.norms.h1_seminorm) && evidence.norms.h1_seminorm>0. &&
          mesh.elements.size()==6ULL*n*n*n && mesh.nodes.size()==1ULL*(n+1)*(n+1)*(n+1),
          "invalid norms or mesh dimensions");
    std::cout<<n<<','<<mesh.elements.size()<<','<<1ULL*n*(n+1)*(n+1)<<','
             <<(omit_curvature_flux?"missing_cross_flux":"complete")<<','<<evidence.norms.l2<<','
             <<evidence.norms.h1_seminorm<<','<<evidence.storage_error<<','<<evidence.robin_error<<','
             <<evidence.reaction_error<<','<<evidence.balance<<','<<evidence.solve_seconds;
#if defined(__linux__)
    rusage usage{};
    check(getrusage(RUSAGE_SELF,&usage)==0,"missing RSS");
    std::cout<<','<<usage.ru_maxrss;
#endif
    std::cout<<'\n';
    return evidence;
}
}

int main(int argc,char** argv) {
    try {
        using thermal_tensor_witness::check;
        check(argc==1 || (argc==2 && std::string_view(argv[1])=="larger"),"usage: WITNESS [larger]");
        std::cout<<std::setprecision(17);
        const std::array<unsigned,3> grids=argc==2 ? std::array<unsigned,3>{8,16,32} : std::array<unsigned,3>{4,8,16};
        auto coarse=run(grids[0],false);
        for (std::size_t i=1; i<grids.size(); ++i) {
            const auto fine=run(grids[i],false);
            const double l2=std::log2(coarse.norms.l2/fine.norms.l2);
            const double h1=std::log2(coarse.norms.h1_seminorm/fine.norms.h1_seminorm);
            std::cout<<"order,"<<grids[i]<<','<<l2<<','<<h1<<'\n';
            check(l2>1.7 && l2<2.3 && h1>.8 && h1<1.2,"spatial convergence order out of bounds");
            check(fine.storage_error<.4*coarse.storage_error &&
                  fine.robin_error<.4*coarse.robin_error &&
                  fine.reaction_error<.4*coarse.reaction_error,
                  "independent energy terms did not converge under refinement");
            coarse=fine;
        }
        const auto bad=run(grids.back(),true);
        check(bad.norms.l2>2.*coarse.norms.l2,"omitted cross flux escaped detection");
        std::cout<<"missing_cross_flux_rejected,l2_ratio,"<<bad.norms.l2/coarse.norms.l2<<'\n';
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
