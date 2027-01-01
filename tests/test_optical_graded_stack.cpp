#include "toxal/physics/optical_graded_stack.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal::optics;
void require(bool x,const char*m){if(!x)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9;
  std::array<LinearDielectricProfile,1>a{{{Complex{2.25,.2},Complex{2.25,.2},w*.4}}};
  std::array<Layer,1>b{{{passive_index(a[0].epsilon_left),a[0].thickness_m}}};
  auto ref=normal_incidence_log_stack(w,1,1,b);
  for(auto m:{GradedStackMethod::MidpointSecondOrder,GradedStackMethod::CommutatorFreeFourthOrder}){
   auto r=solve_graded_dielectric_log_stack(w,1,1,a,8,m);
   require(std::abs(r.reflection-ref.reflection)<1e-13&&std::abs(r.log_transmittance-ref.log_transmittance)<1e-13,"constant exact limit");
  }
  a[0]={Complex{1.5,.01},Complex{4.,.1},w*.6};
  auto exact=solve_graded_dielectric_log_stack(w,1,1.3,a,128);
  auto c4=solve_graded_dielectric_log_stack(w,1,1.3,a,4),c8=solve_graded_dielectric_log_stack(w,1,1.3,a,8);
  auto m4=solve_graded_dielectric_log_stack(w,1,1.3,a,4,GradedStackMethod::MidpointSecondOrder),m8=solve_graded_dielectric_log_stack(w,1,1.3,a,8,GradedStackMethod::MidpointSecondOrder);
  require(std::abs(c4.reflection-exact.reflection)>8*std::abs(c8.reflection-exact.reflection),"fourth-order refinement trend");
  require(std::abs(m4.reflection-exact.reflection)>3*std::abs(m8.reflection-exact.reflection),"midpoint refinement trend");
  GradedRefinementOptions o;o.maximum_subdivisions=256;
  auto r=refine_graded_dielectric_log_stack(w,1,1.3,a,o);
  require(r.status==GradedRefinementStatus::ConvergenceEstimate&&r.evaluations>=3&&r.reflection_difference<=o.reflection_tolerance,"convergence heuristic");
  o.maximum_subdivisions=2;r=refine_graded_dielectric_log_stack(w,1,1.3,a,o);
  require(r.status==GradedRefinementStatus::BudgetLimit&&r.evaluations==2,"budget limit explicit");
  a[0]={Complex{1.,4.},Complex{2.,8.},1000*w};
  auto opaque=solve_graded_dielectric_log_stack(w,1,1,a,32);
  require(opaque.transmittance==0&&std::isfinite(opaque.log_transmittance),"graded opaque logT retained");
  bool invalid=false;try{a[0].epsilon_left={1.,-.1};(void)solve_graded_dielectric_log_stack(w,1,1,a,8);}catch(const std::invalid_argument&){invalid=true;}
  require(invalid,"active endpoint rejected");
  std::cout<<"8 graded dielectric test groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
