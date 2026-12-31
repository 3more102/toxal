#include "test_framework.hpp"
#include "toxal/fem/poisson_1d.hpp"
#include <limits>
using namespace toxal::fem;
namespace {
void reject(const Poisson1DProblem&p,Poisson1DQuadraticSolve mode=Poisson1DQuadraticSolve::Condensed){
    bool rejected=false;
    try{(void)solve_poisson_1d_p2(p,mode);}catch(const std::exception&){rejected=true;}
    TOXAL_REQUIRE(rejected);
}
}
TOXAL_TEST(poisson_1d_p2_exact_quadratic_and_reduced_solver_size){
    for(auto e:{1U,2U,17U})for(auto mode:{Poisson1DQuadraticSolve::Full,Poisson1DQuadraticSolve::Condensed}){
        Poisson1DProblem p{2,e,3,[](double){return 6.;},2,5};
        const auto r=solve_poisson_1d_p2(p,mode);
        TOXAL_REQUIRE(r.linear_solver.converged);
        TOXAL_REQUIRE(r.full_system_converged);
        TOXAL_REQUIRE(r.coordinates.size()==2*e+1);
        TOXAL_REQUIRE(r.values.size()==2*e+1);
        TOXAL_REQUIRE(r.linear_solver.solution.size()==(mode==Poisson1DQuadraticSolve::Full?2*e+1:e+1));
        for(std::size_t i=0;i<r.coordinates.size();++i){
            double x=r.coordinates[i];
            TOXAL_REQUIRE_NEAR(r.values[i],2+1.5*x+x*(2-x),1e-8);
        }
    }
}
TOXAL_TEST(poisson_1d_p2_quartic_full_condensed_agree_and_residual_is_physical){
    Poisson1DProblem p{1,24,2,[](double x){return -2*(2-12*x+12*x*x);},1,3};
    toxal::linalg::SolverOptions opt;opt.relative_tolerance=1e-12;opt.absolute_tolerance=1e-12;
    const auto a=solve_poisson_1d_p2(p,Poisson1DQuadraticSolve::Full,opt);
    const auto b=solve_poisson_1d_p2(p,Poisson1DQuadraticSolve::Condensed,opt);
    TOXAL_REQUIRE(a.full_system_converged&&b.full_system_converged);
    for(std::size_t i=0;i<a.values.size();++i)TOXAL_REQUIRE_NEAR(a.values[i],b.values[i],1e-9);
    toxal::linalg::SolverOptions cap=opt;cap.max_iterations=1;
    const auto c=solve_poisson_1d_p2(p,Poisson1DQuadraticSolve::Condensed,cap);
    TOXAL_REQUIRE(!c.linear_solver.converged&&!c.full_system_converged);
    TOXAL_REQUIRE(c.full_residual_norm>0&&std::isfinite(c.full_residual_norm));
}
TOXAL_TEST(poisson_1d_p2_rejects_invalid_inputs_stiffness_and_capacity){
    Poisson1DProblem p;p.source=[](double){return 1.;};
    auto bad=p;bad.elements=0;reject(bad);
    bad=p;bad.elements=std::numeric_limits<std::size_t>::max();reject(bad);
    bad=p;bad.conductivity=std::numeric_limits<double>::max();reject(bad);
    bad=p;bad.length=0.;reject(bad);
    bad=p;bad.source=[](double){return std::numeric_limits<double>::quiet_NaN();};reject(bad);
    bad=p;bad.left_value=std::numeric_limits<double>::infinity();reject(bad);
    reject(p,static_cast<Poisson1DQuadraticSolve>(99));
}
