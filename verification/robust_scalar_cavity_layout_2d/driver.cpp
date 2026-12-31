#include "fixture.hpp"
#include <iostream>
#include <iomanip>
#include <chrono>
using namespace fixture;
int main(int argc,char**){
 std::cout<<std::setprecision(17);size_t id=0;
 for(size_t n:{6,9})for(int kind:{0,1,2}){
  auto m=mesh(n);auto o=options(m,kind);auto e=eigen();
  auto a=std::chrono::steady_clock::now();auto nominal=optimize_scalar_cavity_layout_2d(m,o.nominal,e);auto b=std::chrono::steady_clock::now();
  auto initial=evaluate_robust_scalar_cavity_layout_2d(m,std::vector<double>{.4,.4,.4},o,e);
  auto no=evaluate_robust_scalar_cavity_layout_2d(m,nominal.group_densities,o,e);
  auto r=optimize_robust_scalar_cavity_layout_2d(m,o,e);auto c=std::chrono::steady_clock::now();
  auto fine=mesh(2*n);auto fo=o;fo.nominal.cell_groups.clear();
  for(auto t:fine.elements){double x=0;for(auto j:t)x+=fine.nodes[j].x/3;fo.nominal.cell_groups.push_back(x<.4e-6?0:x<.8e-6?1:2);}
  auto fe=e;fe.max_subspace=180;fe.relative_tolerance=1e-8;
  auto fn=evaluate_robust_scalar_cavity_layout_2d(fine,nominal.group_densities,fo,fe);
  auto fr=evaluate_robust_scalar_cavity_layout_2d(fine,r.nominal_densities,fo,fe);
  auto sec=[](auto a,auto b){return std::chrono::duration<double>(b-a).count();};
  if(argc>1){std::cout<<id++<<','<<n<<','<<kind<<','<<sec(a,b)<<','<<sec(b,c)<<','<<nominal.evaluations<<','<<r.scenario_evaluations<<'\n';continue;}
  std::cout<<"R,"<<id<<','<<n<<','<<kind<<','<<o.nominal.target_scaled_eigenvalue<<','<<o.smoothing_temperature<<','<<r.accepted_steps<<','<<r.scenario_evaluations<<','<<static_cast<int>(r.stop_reason)<<','<<r.projected_residual<<'\n';
  for(size_t i=0;i<o.scenarios.size();i++){auto s=o.scenarios[i];std::cout<<"S,"<<id<<','<<i<<','<<s.low_permittivity<<','<<s.high_permittivity<<','<<s.realized_area_fraction<<'\n';}
  auto record=[&](int k,const auto& x,const auto& v){
   std::cout<<"D,"<<id<<','<<k<<','<<x[0]<<','<<x[1]<<','<<x[2]<<','<<v.smooth_max_objective<<','<<v.worst_objective;
   for(double d:v.gradient)std::cout<<','<<d;
   std::cout<<'\n';
   for(size_t i=0;i<v.scenarios.size();i++){auto t=v.scenarios[i];std::cout<<"V,"<<id<<','<<k<<','<<i<<','<<t.scaled_eigenvalue<<','<<t.objective<<','<<t.relative_gap<<','<<t.original_residual<<','<<t.realized_area_fraction<<','<<t.density_derivative<<'\n';}
  };
  record(0,std::vector<double>{.4,.4,.4},initial);record(1,nominal.group_densities,no);record(2,r.nominal_densities,r.evaluation);record(3,nominal.group_densities,fn);record(4,r.nominal_densities,fr);
  size_t j=0;for(const auto& t:r.trials){std::cout<<"T,"<<id<<','<<j++<<','<<t.iteration<<','<<t.backtrack<<','<<t.step<<','<<t.accepted<<','<<t.gap_rejected<<','<<t.smooth_max_objective<<','<<t.worst_objective<<','<<t.nominal_area_fraction;
   for(double x:t.nominal_densities)std::cout<<','<<x;
   for(double x:t.scenario_objectives)std::cout<<','<<x;
   std::cout<<'\n';}
  ++id;
 }
}
