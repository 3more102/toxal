#include "semiconductor_sheet_charge_fixture.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace fixture;
void req(bool a,const char*m){if(!a)throw std::runtime_error(m);}
int main(){try{
 for(int kind:{0,1,2,3}){
  auto p=problem(65,kind,0,0);
  auto s=sheets(p,kind,2);auto r=solve_semiconductor_drift_diffusion_sheet_charge_1d(p,s,options());
  req(r.audit_passed&&r.transport.converged,"sheet target plus audit");
  req(r.equilibrium_requested&&r.transport.total_current_A_m2==0&&r.maximum_equilibrium_log_mass_action_defect<1e-12,"equilibrium mass action and current");
  for(auto a:r.interfaces){
   req(a.normalized_jump_defect<1e-8&&a.normalized_region_defect<1e-8&&a.normalized_current_jump<1e-8,"interface audits");
  }
  if(kind==3){
   for(double v:r.transport.potential_V)req(std::abs(v)<1e-10,"flat bulk-sheet cancellation");
   req(std::abs(r.total_bulk_charge_C_m2+r.total_sheet_charge_C_m2)<1e-15,"exact sheet-bulk balance");
  }
 }
 auto p=problem(65,1,0,.02);auto s=sheets(p,1,2);auto r=solve_semiconductor_drift_diffusion_sheet_charge_1d(p,s,options());
 req(r.audit_passed&&r.transport.converged&&!r.equilibrium_requested,"biased transport");
 auto shifted=p;shifted.left_bias_V+=.03;shifted.right_bias_V+=.03;
 auto a=solve_semiconductor_drift_diffusion_sheet_charge_1d(shifted,s,options());
 req(a.audit_passed&&std::abs(a.transport.total_current_A_m2-r.transport.total_current_A_m2)<1e-6,"gauge current");
 auto old=solve_semiconductor_drift_diffusion_1d(p,options());
 auto none=solve_semiconductor_drift_diffusion_sheet_charge_1d(p,{},options());
 req(none.audit_passed&&none.transport.potential_V==old.potential_V&&none.transport.electron_density_per_m3==old.electron_density_per_m3,"empty sheets exact original");
 auto bad=[&](auto v){try{(void)solve_semiconductor_drift_diffusion_sheet_charge_1d(p,v,options());return false;}catch(const std::invalid_argument&){return true;}};
 req(bad(std::vector<SemiconductorFixedSheetCharge1D>{{0,0}})&&bad(std::vector<SemiconductorFixedSheetCharge1D>{{64,0}}),"endpoint rejection");
 req(bad(std::vector<SemiconductorFixedSheetCharge1D>{{2,0},{2,0}}),"duplicate rejection");
 auto cap=options();cap.max_gummel_iterations=1;p.right_bias_V=-.3;
 auto fail=solve_semiconductor_drift_diffusion_sheet_charge_1d(p,s,cap);
 req(!fail.audit_passed&&!fail.transport.converged&&fail.transport.potential_V.empty(),"no failed target field");
 std::cout<<"Native sheet charge, neutrality, current, gauge, empty-source and reject controls passed\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
