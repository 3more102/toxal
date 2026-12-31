#include "../../tests/robust_scalar_cavity_layout_fixture.hpp"
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
using namespace fixture;
int main(int argc,char**){
 std::cout<<std::setprecision(17);
 if(argc==1)std::cout<<"schema,scalar-cavity-uncertainty-box,1\n";
 int id=0;
 for(size_t n:{6,9,12})for(int kind:{0,1,2,3}){
   auto m=mesh(n);auto o=options(m,kind%3);auto e=eigen();
   auto x=std::vector<double>{.3,.6,.3};
   if(kind==1){o.nominal.mode_index=1;}
   if(kind==2){o.nominal.max_iterations=8;o.scenarios={{.95,3.8,.38},{1.,4.,.4},{1.05,4.2,.42}};x=optimize_robust_scalar_cavity_layout_2d(m,o,e).nominal_densities;}
   if(kind==3){o.nominal.high_material_area_fraction=0;x.assign(3,0);}
   ScalarCavityUncertaintyBox2D b{{.8,3.2,0.18},{1.3,5.,.8},1,200,1e-6};
   if(kind==1)b.acceptable_max_scaled_eigenvalue=40;
   if(kind==3){b.minimum.realized_area_fraction=0;b.maximum.realized_area_fraction=1;}
   auto start=std::chrono::steady_clock::now();
   auto r=screen_scalar_cavity_uncertainty_box_2d(m,x,o.nominal,b,e);
   auto stop=std::chrono::steady_clock::now();
   auto sampled=o;sampled.scenarios.clear();
   for(double t:{.25,.5,.75})for(double u:{.25,.5,.75}){
     sampled.scenarios.push_back({std::lerp(b.minimum.low_permittivity,b.maximum.low_permittivity,t),std::lerp(b.minimum.high_permittivity,b.maximum.high_permittivity,u),std::lerp(b.minimum.realized_area_fraction,b.maximum.realized_area_fraction,.5)});
   }
   auto sample_start=std::chrono::steady_clock::now();
   auto sr=evaluate_robust_scalar_cavity_layout_2d(m,x,sampled,e);
   auto sample_stop=std::chrono::steady_clock::now();
   if(argc>1){std::cout<<id++<<','<<n<<','<<kind<<','<<std::chrono::duration<double>(stop-start).count()<<','<<std::chrono::duration<double>(sample_stop-sample_start).count()<<'\n';continue;}
   std::cout<<"C,"<<id<<','<<n<<','<<kind<<','<<o.nominal.mode_index<<','<<o.nominal.high_material_area_fraction<<','<<x[0]<<','<<x[1]<<','<<x[2]<<','<<b.minimum.low_permittivity<<','<<b.minimum.high_permittivity<<','<<b.minimum.realized_area_fraction<<','<<b.maximum.low_permittivity<<','<<b.maximum.high_permittivity<<','<<b.maximum.realized_area_fraction<<','<<b.acceptable_min_scaled_eigenvalue<<','<<b.acceptable_max_scaled_eigenvalue<<','<<b.numerical_relative_guard<<','<<static_cast<int>(r.status)<<','<<r.endpoint_solve_attempts<<','<<r.padded_min_scaled_eigenvalue.value_or(-1)<<','<<r.padded_max_scaled_eigenvalue.value_or(-1)<<'\n';
   auto ep=[&](int k,const auto& a){std::cout<<"E,"<<id<<','<<k<<','<<a.scenario.low_permittivity<<','<<a.scenario.high_permittivity<<','<<a.scenario.realized_area_fraction<<','<<a.scaled_eigenvalue<<','<<a.original_residual<<','<<a.relative_gap<<','<<a.realized_area_fraction<<','<<a.resolved<<','<<a.operator_applications<<','<<a.linear_iterations<<'\n';};
   ep(0,r.minimum_eigenvalue_corner);ep(1,r.maximum_eigenvalue_corner);
   for(size_t j=0;j<sr.scenarios.size();j++){
      auto a=sampled.scenarios[j];auto v=sr.scenarios[j];
      std::cout<<"S,"<<id<<','<<j<<','<<a.low_permittivity<<','<<a.high_permittivity<<','<<a.realized_area_fraction<<','<<v.scaled_eigenvalue<<','<<v.original_residual<<'\n';
   }
   ++id;
 }
}
