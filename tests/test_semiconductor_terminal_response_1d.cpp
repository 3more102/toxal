#include "toxal/physics/semiconductor_terminal_response_1d.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <limits>
using namespace toxal::physics;
namespace {
constexpr double q=1.602176634e-19,kb=1.380649e-23,eps0=8.8541878128e-12;
unsigned checks=0;
void verify(bool x,const char* why){++checks;if(!x)throw std::runtime_error(why);}
void near(double a,double b,double t,const char* why){verify(std::isfinite(a)&&std::abs(a-b)<=t,why);}
SemiconductorPoisson1DProblem base(int n,double L){
    SemiconductorPoisson1DProblem p;p.relative_permittivity=11.7;p.temperature_K=300;p.intrinsic_density_per_m3=1e16;
    const double vt=kb*p.temperature_K/q,ld=std::sqrt(eps0*p.relative_permittivity*vt/(2*q*p.intrinsic_density_per_m3));
    p.length_m=L*ld;p.net_doping_per_m3.assign(static_cast<std::size_t>(n)+1,0.);
    p.left_potential_V=0.;p.right_potential_V=0.;return p;
}
template<class F> void rejects(F f){bool x=false;try{f();}catch(const std::exception&){x=true;}verify(x,"bad terminal response accepted");}
std::array<double,2> corrected_charge(const SemiconductorPoisson1DProblem& p,const SemiconductorPoisson1DOptions& o){
    auto s=solve_semiconductor_poisson_1d(p,o);verify(s.converged,"FD perturbation failed");
    const double eps=eps0*p.relative_permittivity,dx=p.length_m/static_cast<double>(s.potential_V.size()-1);
    return {eps*s.face_electric_field_V_per_m.front()-.5*dx*s.charge_C_per_m3.front(),
           -eps*s.face_electric_field_V_per_m.back()-.5*dx*s.charge_C_per_m3.back()};
}
}
int main(){
 try{
    auto p=base(128,2.);
    auto r=solve_semiconductor_terminal_response_1d(p);
    const double C0=eps0*p.relative_permittivity/r.equilibrium.intrinsic_debye_length_m;
    const double exact=1./std::tanh(2.),cross=-1./std::sinh(2.);
    near(r.capacitance_F_m2[0][0]/C0,exact,4e-5,"intrinsic screened self capacitance");
    near(r.capacitance_F_m2[0][1]/C0,cross,3e-5,"intrinsic screened mutual capacitance");
    verify(std::abs(r.capacitance_F_m2[0][0]/C0-exact)<std::abs(r.edge_capacitance_F_m2[0][0]/C0-exact),"half-cell reconstruction did not improve self capacitance");
    near(r.capacitance_F_m2[0][1],r.capacitance_F_m2[1][0],C0*1e-12,"reciprocity");
    for(int j=0;j<2;++j){
      near(r.derivative_balance_defect_F_m2[j]/C0,0.,1e-10,"derivative Gauss balance");
      verify(r.normalized_tangent_residual[j]<1e-12,"tangent residual");
    }
    verify(r.potential_sensitivity.size()==129,"tangent length");
    near(r.potential_sensitivity.front()[0],1,0,"left sensitivity boundary");near(r.potential_sensitivity.back()[1],1,0,"right sensitivity boundary");
    for(std::size_t i=0;i<r.potential_sensitivity.size();++i){
      const double x=2.*static_cast<double>(i)/128.;
      near(r.potential_sensitivity[i][0],std::sinh(2.-x)/std::sinh(2.),2e-5,"continuum intrinsic tangent");
    }
    // One-interior-node exact discrete tridiagonal response.
    auto small=base(2,2.);auto a=solve_semiconductor_terminal_response_1d(small);
    near(a.potential_sensitivity[1][0],1./3.,1e-12,"single-row left tangent");
    near(a.potential_sensitivity[1][1],1./3.,1e-12,"single-row right tangent");
    // Asymmetric prescribed electrostatic contacts and nonzero graded doping.
    p=base(128,8.);
    for(std::size_t i=0;i<p.net_doping_per_m3.size();++i)
        p.net_doping_per_m3[i]=2*p.intrinsic_density_per_m3*20*std::tanh((static_cast<double>(i)/128.-.5)*12.);
    const double vt=kb*p.temperature_K/q;p.left_potential_V=2*vt;p.right_potential_V=-vt;
    SemiconductorPoisson1DOptions o;o.relative_tolerance=1e-12;
    r=solve_semiconductor_terminal_response_1d(p,o);
    near(r.capacitance_F_m2[0][1]-r.capacitance_F_m2[1][0],0.,C0*1e-11,"nonlinear reciprocal response");
    const double h=vt*1e-4;
    for(int j=0;j<2;++j){
      auto plus=p,minus=p;
      if(j==0){*plus.left_potential_V+=h;*minus.left_potential_V-=h;}
      else{*plus.right_potential_V+=h;*minus.right_potential_V-=h;}
      auto qp=corrected_charge(plus,o),qm=corrected_charge(minus,o);
      for(int i=0;i<2;++i)near((qp[i]-qm[i])/(2*h),r.capacitance_F_m2[i][j],C0*2e-6,"nonlinear central FD");
      near(r.derivative_balance_defect_F_m2[j]/C0,0.,1e-9,"nonlinear derivative balance");
    }
    near(r.charge_balance_defect_C_m2,0.,C0*vt*1e-8,"total charge balance");
    auto bad=p;bad.left_potential_V.reset();rejects([&]{(void)solve_semiconductor_terminal_response_1d(bad);});
    bad=p;bad.right_potential_V=100.;rejects([&]{(void)solve_semiconductor_terminal_response_1d(bad);});
    bad=p;bad.net_doping_per_m3[5]=std::numeric_limits<double>::quiet_NaN();rejects([&]{(void)solve_semiconductor_terminal_response_1d(bad);});
    o.max_iterations=1;rejects([&]{(void)solve_semiconductor_terminal_response_1d(p,o);});
    std::cout<<"Native semiconductor terminal response checks: "<<checks<<" passed\n";
 }catch(const std::exception& e){std::cerr<<"Failed after "<<checks<<" checks: "<<e.what()<<'\n';return 1;}
}
