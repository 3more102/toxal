#include "toxal/physics/semiconductor_poisson_1d.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace toxal::physics;
constexpr double q=1.602176634e-19;
constexpr double kb=1.380649e-23;
constexpr double eps0=8.8541878128e-12;
unsigned checks=0;
void check(bool x,const char*m){++checks;if(!x)throw std::runtime_error(m);}
void near(double x,double y,double t,const char*m){check(std::isfinite(x)&&std::abs(x-y)<=t,m);}
template<class F>void invalid(F f){bool b=false;try{f();}catch(const std::invalid_argument&){b=true;}check(b,"invalid input not rejected");}
SemiconductorPoisson1DProblem base(std::size_t n=128){
    SemiconductorPoisson1DProblem p;
    p.relative_permittivity=11.7;p.temperature_K=300.;p.intrinsic_density_per_m3=1e16;
    double vt=kb*p.temperature_K/q,ld=std::sqrt(eps0*p.relative_permittivity*vt/(2*q*p.intrinsic_density_per_m3));
    p.length_m=10*ld;p.net_doping_per_m3.assign(n+1,0.);return p;
}
int main(){
 try{
    for(double d:{-200.,0.,200.}){
      auto p=base(32);std::fill(p.net_doping_per_m3.begin(),p.net_doping_per_m3.end(),2*p.intrinsic_density_per_m3*d);
      auto r=solve_semiconductor_poisson_1d(p);
      check(r.converged&&r.newton_iterations==0,"uniform neutrality");
      for(std::size_t i=0;i<r.potential_V.size();i++){
        near(r.potential_V[i]/r.thermal_voltage_V,std::asinh(d),2e-13,"uniform potential");
        near(r.electron_density_per_m3[i]*r.hole_density_per_m3[i]/1e32,1.,2e-13,"mass action");
        near(r.charge_C_per_m3[i]/(2*q*p.intrinsic_density_per_m3*std::max(1.,std::abs(d))),0.,2e-13,"neutral charge");
      }
    }
    auto p=base(256);
    double vt=kb*p.temperature_K/q;
    p.left_potential_V=6*vt;
    p.right_potential_V=4*std::atanh(std::tanh(1.5)*std::exp(-10.))*vt;
    auto a=solve_semiconductor_poisson_1d(p);check(a.converged&&a.newton_iterations>0,"intrinsic screening convergence");
    double maxerr=0.;
    for(std::size_t i=0;i<a.potential_V.size();i++){
        double exact=4*std::atanh(std::tanh(1.5)*std::exp(-10.*i/(a.potential_V.size()-1)));
        maxerr=std::max(maxerr,std::abs(a.potential_V[i]/vt-exact));
    }
    check(maxerr<.01,"intrinsic analytic screening accuracy");
    auto p2=base(128);
    for(std::size_t i=0;i<p2.net_doping_per_m3.size();i++)
        p2.net_doping_per_m3[i]=2*p2.intrinsic_density_per_m3*20*std::tanh((static_cast<double>(i)/128-.5)*12.);
    auto b=solve_semiconductor_poisson_1d(p2);
    check(b.converged,"graded junction");
    for(std::size_t i=0;i<b.potential_V.size();i++)
        near(b.potential_V[i],-b.potential_V[b.potential_V.size()-1-i],1e-10,"junction antisymmetry");
    double dx=p2.length_m/128.,Q=0.;
    for(std::size_t i=1;i+1<b.charge_C_per_m3.size();i++)Q+=b.charge_C_per_m3[i]*dx;
    near(Q,eps0*p2.relative_permittivity*(b.face_electric_field_V_per_m.back()-b.face_electric_field_V_per_m.front()),1e-15,"discrete Gauss");
    auto stress=base(256);
    stress.left_potential_V=12*vt;
    stress.right_potential_V=4*vt*std::atanh(std::tanh(3.)*std::exp(-10.));
    auto damped=solve_semiconductor_poisson_1d(stress);
    check(damped.converged&&damped.line_search_backtracks>0,"strong screening exercises damping");
    SemiconductorPoisson1DOptions opt;opt.max_iterations=1;
    auto c=solve_semiconductor_poisson_1d(p,opt);check(!c.converged,"iteration limited honest");
    auto bad=p;bad.temperature_K=0.;invalid([&]{(void)solve_semiconductor_poisson_1d(bad);});
    bad=p;bad.net_doping_per_m3.clear();invalid([&]{(void)solve_semiconductor_poisson_1d(bad);});
    bad=p;bad.left_potential_V=100.;invalid([&]{(void)solve_semiconductor_poisson_1d(bad);});
    bad=p;bad.net_doping_per_m3[0]=NAN;invalid([&]{(void)solve_semiconductor_poisson_1d(bad);});
    std::cout<<"Native semiconductor equilibrium checks: "<<checks<<" passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
