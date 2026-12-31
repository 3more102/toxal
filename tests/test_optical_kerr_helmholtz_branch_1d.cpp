#include "toxal/physics/optical_kerr_helmholtz_1d.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal::optics;
void req(bool b,const char*m){if(!b)throw std::runtime_error(m);}
struct Fixture {std::vector<double>x;std::vector<KerrHelmholtz1DCell>c;};
Fixture fixture(unsigned n,double length,double eps,double chi){
 Fixture f;f.x.resize(n+1);for(unsigned i=0;i<=n;++i)f.x[i]=600e-9*length*i/n;
 f.c.assign(n,{eps,chi});return f;
}
void check(const KerrHelmholtzBranchResult1D&r,const KerrHelmholtzBranchOptions1D&o){
 req(!r.points.empty(),"empty accepted branch");for(const auto&p:r.points){
  double tangent=p.arclength_parameter_tangent*p.arclength_parameter_tangent;
  for(auto v:p.arclength_field_tangent)tangent+=std::norm(v)/p.arclength_field_tangent.size();
  req(std::abs(tangent-1)<1e-10,"unit weighted tangent");
  req(p.fraction>=0&&p.fraction<=1&&p.maximum_relative_constitutive_shift<=o.bounds.max_relative_constitutive_shift&&p.maximum_field_amplitude<=o.bounds.max_field_amplitude,"accepted bounds");
  req(p.scaled_residual<=o.bounds.scaled_residual_tolerance*(1+p.maximum_field_amplitude)&&p.arc_constraint_defect<=o.bounds.scaled_residual_tolerance,"accepted residual and arc");
  req(p.predictor_correction_rms<=p.accepted_arclength&&p.augmented_min_scaled_pivot>0&&p.tangent_defect<1e-7,"locality/tangent diagnostics");
  if(o.compute_condition_estimate)req(std::isfinite(p.augmented_condition_inf_estimate)&&p.augmented_condition_inf_estimate>=1.,"condition estimate");
 }}
int main(){try{
 KerrHelmholtzBranchOptions1D o;o.compute_condition_estimate=true;
 auto a=fixture(16,.4,2.,.4);auto r=trace_kerr_helmholtz_branch_1d(600e-9,1,1,a.x,a.c,o);
 check(r,o);req(r.points.back().fraction>.99&&r.parameter_tangent_sign_changes==0,"regular branch near parameter boundary");
 auto b=fixture(16,.031272354384102106,193.93892600056267,154.20695407353352);
 o.bounds.max_relative_constitutive_shift=.8;o.initial_arclength=.06;
 auto f=trace_kerr_helmholtz_branch_1d(600e-9,1,1,b.x,b.c,o);
 check(f,o);req(f.parameter_tangent_sign_changes==2,"two local parameter reversals");
 req(f.points.back().fraction>.99&&f.points.size()>20,"branch traced through reversals");
 auto c=o;c.bounds.max_relative_constitutive_shift=.02;
 auto limited=trace_kerr_helmholtz_branch_1d(600e-9,1,1,b.x,b.c,c);check(limited,c);
 req(limited.status==KerrHelmholtzBranchStatus1D::ParameterOrConstitutiveBoundary&&limited.points.back().fraction<.3,"explicit bound stop");
 c=o;c.maximum_attempts=1;auto short_run=trace_kerr_helmholtz_branch_1d(600e-9,1,1,b.x,b.c,c);check(short_run,c);
 req(short_run.status==KerrHelmholtzBranchStatus1D::AttemptLimit&&short_run.points.size()<=2,"explicit attempt limit");
 c=o;c.maximum_points=1;auto p=trace_kerr_helmholtz_branch_1d(600e-9,1,1,b.x,b.c,c);req(p.status==KerrHelmholtzBranchStatus1D::PointLimit&&p.points.size()==1,"point limit");
 bool bad=false;c=o;c.maximum_arclength=.001;try{(void)trace_kerr_helmholtz_branch_1d(600e-9,1,1,b.x,b.c,c);}catch(const std::invalid_argument&){bad=true;}req(bad,"bad arc options");
 auto d=fixture(130,.4,2.,.4);bad=false;try{(void)trace_kerr_helmholtz_branch_1d(600e-9,1,1,d.x,d.c,o);}catch(const std::invalid_argument&){bad=true;}req(bad,"dense bound");
 std::cout<<"Native pseudo-arclength regular and two-reversal branch, tangent/condition, locality, explicit limit controls passed\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
