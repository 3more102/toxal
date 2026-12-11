#include "toxal/fvm/steady_heat_3d.hpp"

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <utility>

namespace {
using namespace toxal::fvm;
constexpr double hot = 310.0, old_ambient = 290.0, new_ambient = 290.1, h = 4.0;
constexpr double k_left = 0.5, k_right = 20.0, split = 0.5;

void require(bool ok,const char* reason) {
    if (!ok) throw std::runtime_error(reason);
}

struct Measure {
    SteadyHeat3DResult solve;
    double seconds;
    SteadyHeat3DTimings timings;
};

Measure measure(const SteadyHeat3DProblem& p,const toxal::linalg::SolverOptions& options,
                std::span<const double> seed,bool profile=false) {
    const auto begin=std::chrono::steady_clock::now();
    SteadyHeat3DTimings timings;
    auto solve=profile?solve_steady_heat_3d(p,options,seed,timings):solve_steady_heat_3d(p,options,seed);
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
    require(solve.linear_solver.converged,"Failed to reach the common residual threshold.");
    if (profile) {
        const auto counted=timings.grid_seconds+timings.assembly_seconds+timings.multigrid_setup_seconds+
            timings.linear_solver_seconds+timings.heat_audit_seconds;
        require(std::isfinite(counted) && counted>=0.0 && counted<=seconds+1e-8,
                "Internal phase times exceeded the outer solve time.");
        const auto& cg=timings.cg;
        const auto cg_counted=cg.setup_seconds+cg.matvec_seconds+cg.preconditioner_seconds;
        const auto products=cg.initial_matvec.seconds+cg.direction_matvec.seconds+
            cg.true_residual_matvec.seconds;
        require(cg.initial_matvec.calls==1 && cg.direction_matvec.calls==solve.linear_solver.iterations &&
                cg.true_residual_matvec.calls>=1 &&
                cg.matvec_calls==cg.initial_matvec.calls+cg.direction_matvec.calls+
                                 cg.true_residual_matvec.calls &&
                std::abs(products-cg.matvec_seconds)<1e-8,"CG product stages did not reconcile.");
        require(std::isfinite(cg_counted) && cg_counted>=0.0 &&
                cg_counted<=timings.linear_solver_seconds+1e-8 &&
                cg.matvec_calls>=solve.linear_solver.iterations+2 &&
                cg.preconditioner_calls==solve.linear_solver.iterations,
                "Internal CG phase or call accounting failed.");
    }
    return {std::move(solve),seconds,timings};
}

double audit(const SteadyHeat3DResult& r,std::size_t n,double ambient) {
    const auto q=(hot-ambient)/(split/k_left+(1.0-split)/k_right+1.0/h);
    const auto field=r.linear_solver.solution.size();
    require(field==n*n*n && r.x_face_heat_W.size()==(n+1)*n*n,"Incomplete result.");
    double max_error=0.0;
    const auto width=static_cast<double>(n);
    for (std::size_t i=0;i<field;++i) {
        const auto x=(static_cast<double>(i%n)+0.5)/width;
        const auto exact=hot-q*(std::min(x,split)/k_left+std::max(x-split,0.0)/k_right);
        const auto error=std::abs(r.linear_solver.solution[i]-exact);
        require(std::isfinite(error),"Nonfinite field.");
        max_error=std::max(max_error,error);
    }
    double outlet=0.0;
    for (std::size_t i=n;i<r.x_face_heat_W.size();i+=n+1) outlet+=r.x_face_heat_W[i];
    require(max_error<2e-7 && std::abs(outlet-q)<1e-6 &&
            std::abs(r.signed_balance_defect_W)<1e-6,"Independent field or energy audit failed.");
    return max_error;
}
} // namespace

int main(int argc,char** argv) {
    try {
        const bool profile=argc==4 && std::string_view(argv[3])=="--profile";
        require(argc==3 || profile,
                "Usage: toxal_fvm_steady_warm_start_3d N cold-first|warm-first [--profile]");
        const std::string_view size=argv[1],order=argv[2];
        std::size_t n=0;
        const auto parsed=std::from_chars(size.data(),size.data()+size.size(),n);
        require(parsed.ec==std::errc{} && parsed.ptr==size.data()+size.size() &&
                n>=4 && n<=96 && n%2==0,"N must be even and between 4 and 96.");
        require(order=="cold-first" || order=="warm-first","Invalid solve order.");
        SteadyHeat3DProblem p;
        p.nx=p.ny=p.nz=n;
        p.width_m=p.height_m=p.depth_m=1.0;
        p.geometric_multigrid=true;
        p.conductivity_W_m_K.resize(n*n*n);
        for (std::size_t i=0;i<p.conductivity_W_m_K.size();++i)
            p.conductivity_W_m_K[i]=i%n<n/2?k_left:k_right;
        p.boundary[0]={HeatBoundaryKind::Temperature,[](double,double,double){return hot;},0};
        auto ambient=old_ambient;
        p.boundary[1]={HeatBoundaryKind::Convection,[&](double,double,double){return ambient;},h};
        const toxal::linalg::SolverOptions controls{2000,0.0,1e-8,toxal::linalg::PreconditionerType::None};
        auto prior=measure(p,controls,{});
        (void)audit(prior.solve,n,old_ambient);
        ambient=new_ambient;
        Measure cold,warm;
        const std::span<const double> seed=prior.solve.linear_solver.solution;
        if (order=="cold-first") {
            cold=measure(p,controls,{},profile);
            warm=measure(p,controls,seed,profile);
        } else {
            warm=measure(p,controls,seed,profile);
            cold=measure(p,controls,{},profile);
        }
        const auto a=audit(cold.solve,n,new_ambient),b=audit(warm.solve,n,new_ambient);
        const auto& rc=cold.solve.linear_solver;
        const auto& rw=warm.solve.linear_solver;
        require(rc.residual_norm<=controls.absolute_tolerance &&
                rw.residual_norm<=controls.absolute_tolerance &&
                rw.initial_residual_norm<rc.initial_residual_norm &&
                rw.iterations<rc.iterations,"Warm-start iteration or common residual gate failed.");
        std::cout<<std::setprecision(13)<<n<<','<<n*n*n<<','<<order<<','<<rc.iterations<<','
                 <<rw.iterations<<','<<cold.seconds<<','<<warm.seconds<<','<<a<<','<<b<<','
                 <<rc.residual_norm<<','<<rw.residual_norm<<','<<rc.initial_residual_norm<<','
                 <<rw.initial_residual_norm<<','<<cold.solve.signed_balance_defect_W<<','
                 <<warm.solve.signed_balance_defect_W;
        if (profile) {
            for (const auto* t : {&cold.timings,&warm.timings})
                std::cout<<','<<t->grid_seconds<<','<<t->assembly_seconds<<','
                         <<t->multigrid_setup_seconds<<','<<t->linear_solver_seconds<<','
                         <<t->heat_audit_seconds;
            for (const auto* t : {&cold.timings,&warm.timings})
                std::cout<<','<<t->cg.setup_seconds<<','<<t->cg.matvec_seconds<<','
                         <<t->cg.preconditioner_seconds<<','<<t->cg.matvec_calls<<','
                         <<t->cg.preconditioner_calls;
            for (const auto* t : {&cold.timings,&warm.timings})
                std::cout<<','<<t->cg.initial_matvec.seconds<<','<<t->cg.direction_matvec.seconds
                         <<','<<t->cg.true_residual_matvec.seconds
                         <<','<<t->cg.initial_matvec.calls<<','<<t->cg.direction_matvec.calls
                         <<','<<t->cg.true_residual_matvec.calls;
        }
        std::cout<<'\n';
    } catch (const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
