#include "toxal/physics/semiconductor_poisson_1d.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <limits>
using namespace toxal::physics;
namespace {
constexpr double q=1.602176634e-19,kb=1.380649e-23,eps0=8.8541878128e-12;
unsigned checks=0;
void verify(bool value,const char* text){++checks;if(!value)throw std::runtime_error(text);}
void near(double a,double b,double tol,const char* text){verify(std::isfinite(a)&&std::abs(a-b)<=tol,text);}
template<class F>void rejects(F f){bool yes=false;try{f();}catch(const std::invalid_argument&){yes=true;}verify(yes,"invalid continuation input accepted");}
SemiconductorPoisson1DProblem screening(double A=6,double L=10,std::size_t n=64){
    SemiconductorPoisson1DProblem p;p.relative_permittivity=11.7;p.temperature_K=300;p.intrinsic_density_per_m3=1e16;
    const double vt=kb*p.temperature_K/q,ld=std::sqrt(eps0*p.relative_permittivity*vt/(2*q*p.intrinsic_density_per_m3));
    p.length_m=L*ld;p.net_doping_per_m3.assign(n+1,0.);
    p.left_potential_V=A*vt;
    p.right_potential_V=4*vt*std::atanh(std::tanh(A/4)*std::exp(-L));return p;
}
void check_work(const SemiconductorPoissonContinuation1DResult& r,const SemiconductorPoissonContinuation1DOptions& o){
    std::size_t it=0,bt=0;double last=0;
    for(auto s:r.stages){
        verify(s.attempted_fraction>last&&s.attempted_fraction<=1,"invalid stage sequence");
        verify(s.newton_iterations<=o.stage_newton.max_iterations,"stage exceeds local cap");
        verify(s.accepted==(s.normalized_residual<=o.stage_newton.relative_tolerance),"stage residual/acceptance mismatch");
        if(s.accepted)last=s.attempted_fraction;
        it+=s.newton_iterations;bt+=s.line_search_backtracks;
    }
    verify(it==r.total_newton_iterations&&bt==r.total_line_search_backtracks,"work count mismatch");
    verify(it<=o.max_total_newton_iterations&&r.stages.size()<=o.max_stage_attempts,"global budget exceeded");
    verify(last==r.reached_fraction&&r.converged==(last==1.),"partial continuation mislabeled");
}
}
int main(){
 try{
    // Same total Newton budget and line-search cap, direct solver fails at
    // its first correction while continuation supplies a qualified target.
    auto hard=screening(18,20,64);
    SemiconductorPoisson1DOptions direct;direct.max_iterations=100;direct.max_backtracks=1;
    verify(!solve_semiconductor_poisson_1d(hard,direct).converged,"hard fixture no longer exercises direct early failure");
    SemiconductorPoissonContinuation1DOptions o;o.stage_newton=direct;o.stage_newton.max_iterations=20;
    o.initial_fraction_step=.5;o.max_total_newton_iterations=100;
    auto r=solve_semiconductor_poisson_continuation_1d(hard,o);
    verify(r.converged&&r.reached_fraction==1,"continuation failed to recover target");
    verify(r.stop_reason==SemiconductorContinuationStopReason1D::TargetSatisfied,"wrong target stop reason");
    check_work(r,o);
    auto exact=solve_semiconductor_poisson_1d(hard);
    verify(exact.converged,"relaxed direct control failed");
    for(std::size_t i=0;i<exact.potential_V.size();++i)
        near(r.last_accepted_solution.potential_V[i],exact.potential_V[i],1e-10,"recovered field differs from direct control");
    // Exercise adaptive rejection/halving and convergence with small local budget.
    auto easy=screening();
    o={};o.stage_newton.max_iterations=3;o.initial_fraction_step=1;o.max_stage_attempts=256;
    auto adaptive=solve_semiconductor_poisson_continuation_1d(easy,o);
    verify(adaptive.converged,"adaptive local-cap continuation failed");check_work(adaptive,o);
    verify(!adaptive.stages.empty()&&!adaptive.stages[0].accepted,"missing first rejected stage");
    near(adaptive.stages[1].attempted_fraction,.5,0.,"failed stage did not halve fraction step");
    // An accepted intermediate solution must be identified as partial.
    o={};o.max_stage_attempts=1;o.initial_fraction_step=.25;
    auto partial=solve_semiconductor_poisson_continuation_1d(easy,o);
    verify(!partial.converged&&partial.reached_fraction==.25&&partial.last_accepted_solution.converged,"partial state mislabeled");check_work(partial,o);
    near(partial.last_accepted_solution.potential_V.front(),.25*(*easy.left_potential_V),1e-15,"partial boundary mismatch");
    verify(partial.stop_reason==SemiconductorContinuationStopReason1D::StageAttemptLimit,"wrong stage budget stop");
    o={};o.initial_fraction_step=1;o.max_total_newton_iterations=1;
    auto budget=solve_semiconductor_poisson_continuation_1d(easy,o);
    verify(!budget.converged&&budget.total_newton_iterations<=1,"iteration budget bypass");check_work(budget,o);
    verify(budget.stop_reason==SemiconductorContinuationStopReason1D::NewtonBudgetExhausted,"wrong Newton budget stop");
    o={};o.initial_fraction_step=1;o.minimum_fraction_step=.75;o.stage_newton.max_iterations=1;
    auto floor=solve_semiconductor_poisson_continuation_1d(easy,o);
    verify(!floor.converged&&floor.stop_reason==SemiconductorContinuationStopReason1D::MinimumStepReached,"wrong minimum step stop");
    check_work(floor,o);
    o={};auto invalid=easy;invalid.net_doping_per_m3[0]=std::numeric_limits<double>::quiet_NaN();rejects([&]{(void)solve_semiconductor_poisson_continuation_1d(invalid,o);});
    invalid=easy;invalid.right_potential_V=100;rejects([&]{(void)solve_semiconductor_poisson_continuation_1d(invalid,o);});
    o.minimum_fraction_step=2;rejects([&]{(void)solve_semiconductor_poisson_continuation_1d(easy,o);});
    std::cout<<"Native continuation checks: "<<checks<<" passed\n";
 }catch(const std::exception& e){std::cerr<<"Failed after "<<checks<<" checks: "<<e.what()<<'\n';return 1;}
}
