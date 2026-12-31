#include "fixture.hpp"
#include <iostream>
#include <iomanip>
#include <chrono>
using namespace fixture;
int main(int argc,char**){
 std::cout<<std::setprecision(17);size_t id=0;
 auto run=[&](size_t n,int kind,double left,double right,double magnitude,bool short_budget=false){
  auto p=problem(n,kind,left,right);auto s=sheets(p,kind,magnitude);auto o=options();if(short_budget)o.max_gummel_iterations=1;
  auto start=std::chrono::steady_clock::now();auto r=solve_semiconductor_drift_diffusion_sheet_charge_1d(p,s,o);
  double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  auto& t=r.transport;
  if(argc>1){std::cout<<id++<<','<<n<<','<<kind<<','<<t.converged<<','<<sec<<','<<t.gummel_iterations<<'\n';return;}
  std::cout<<"R,"<<id<<','<<n<<','<<kind<<','<<left<<','<<right<<','<<magnitude<<','<<short_budget<<','<<t.converged<<','<<r.audit_passed<<','<<static_cast<int>(t.stop_reason)<<','<<t.total_current_A_m2<<','<<t.electron_current_A_m2<<','<<t.hole_current_A_m2<<','<<t.left_terminal_charge_C_m2<<','<<t.right_terminal_charge_C_m2<<','<<r.total_bulk_charge_C_m2<<','<<r.total_sheet_charge_C_m2<<','<<r.total_neutrality_defect_C_m2<<','<<r.normalized_neutrality_defect<<','<<r.maximum_contact_neutrality_defect<<','<<r.maximum_equilibrium_log_mass_action_defect<<'\n';
  for(size_t i=0;i<n;i++)std::cout<<"D,"<<id<<','<<i<<','<<p.net_doping_per_m3[i]<<'\n';
  for(auto a:s)std::cout<<"S,"<<id<<','<<a.node<<','<<a.charge_C_m2<<'\n';
  for(size_t i=0;i<t.coordinates_m.size();i++)std::cout<<"N,"<<id<<','<<i<<','<<t.coordinates_m[i]<<','<<t.potential_V[i]<<','<<t.electron_density_per_m3[i]<<','<<t.hole_density_per_m3[i]<<'\n';
  for(size_t i=0;i<t.face_electric_field_V_per_m.size();i++)std::cout<<"F,"<<id<<','<<i<<','<<t.face_electric_field_V_per_m[i]<<','<<t.face_electron_current_A_m2[i]<<','<<t.face_hole_current_A_m2[i]<<'\n';
  for(auto a:r.interfaces)std::cout<<"I,"<<id<<','<<a.node<<','<<a.coordinate_m<<','<<a.sheet_charge_C_m2<<','<<a.bulk_cell_charge_C_m2<<','<<a.left_displacement_C_m2<<','<<a.right_displacement_C_m2<<','<<a.charge_jump_defect_C_m2<<','<<a.normalized_jump_defect<<','<<a.left_region_bulk_charge_C_m2<<','<<a.left_region_sheet_charge_C_m2<<','<<a.right_region_bulk_charge_C_m2<<','<<a.right_region_sheet_charge_C_m2<<','<<a.left_region_defect_C_m2<<','<<a.right_region_defect_C_m2<<','<<a.normalized_region_defect<<','<<a.electron_current_jump_A_m2<<','<<a.hole_current_jump_A_m2<<','<<a.normalized_current_jump<<'\n';
  ++id;
 };
 for(size_t n:{17,33,65})for(int kind:{0,1,2})for(double bias:{0.,-.02,.02})run(n,kind,0,bias,2.);
 for(size_t n:{17,33,65,129,257})run(n,0,0,0,.001);
 for(size_t n:{17,65,129})run(n,3,0,0,0);
 run(65,1,.03,.05,2.);run(65,1,0,-.3,2.,true);
 if(argc>1)for(size_t n:{1001,10001,100001})run(n,2,0,.01,0);
}
