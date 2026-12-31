#include "../../../tests/electrothermal_reduced_fixture.hpp"
#include "toxal/physics/electrothermal_discrete_certificate_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <algorithm>
#include <iomanip>
#include <iostream>
using namespace electrothermal_reduced_fixture;
using Clock=std::chrono::steady_clock;
int main(int argc,char** argv){
 if(argc!=2)return 2;
 std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),f(dir/"fields.csv"),ns(dir/"nodes.csv"),cs(dir/"cells.csv"),co(dir/"coefficients.csv"),tim(dir/"timing.csv");
 for(auto* a:{&s,&f,&ns,&cs,&co,&tim})*a<<std::setprecision(17);
 s<<"case,mesh,variant,weight,dual,drive,tolerance,status,trial_lo,trial_hi,naive_lo,naive_hi,one_lo,one_hi,two_lo,two_hi,lo,hi,corrected,radius,rZ,rY,rem_t,rem_lin,rem_quad,alphaE,alphaT,voltage_bound,energy_bound,temperature_bound\n";
 f<<"case,node,V_trial,T_trial,V_full,T_full,w,zdual,ydual\n";ns<<"mesh,node,x,y,z,lift,ef,tf\n";cs<<"mesh,cell,a,b,c,d\n";
 co<<"case,cell,sigma,k,base\n";tim<<"case,dual_seconds,cert_seconds\n";
 unsigned id=0;
 for(unsigned n:{2,3,4,6}){
  auto p=coupon(n,n>=4);std::vector<bool>fixed(p.mesh.nodes.size());std::vector<double>lift(fixed.size());
  for(auto c:p.normalized_electrical_constraints){fixed[c.node]=true;lift[c.node]=c.value;}
  for(size_t i=0;i<fixed.size();++i){auto a=p.mesh.nodes[i];ns<<n<<','<<i<<','<<a.x<<','<<a.y<<','<<a.z<<','<<lift[i]<<','<<fixed[i]<<','<<fixed[i]<<'\n';}
  for(size_t i=0;i<p.mesh.elements.size();++i){auto a=p.mesh.elements[i];cs<<n<<','<<i<<','<<a[0]<<','<<a[1]<<','<<a[2]<<','<<a[3]<<'\n';}
  auto q=heldout_point(4);auto prob=make_affine_electrothermal_problem_3d(p,q);
  auto full=solve_one_way_electrothermal_3d(prob,options().electrical_solver,options().thermal_solver);
  auto low=train_electrothermal_reduced_basis_3d(p,training(8),options(2,3)).predict(q);
  auto high=train_electrothermal_reduced_basis_3d(p,training(),options()).predict(q);
  for(int v=0;v<4;++v){
   auto V=v==0?low.trial_voltage_V:v==1?high.trial_voltage_V:full.electrical_solution.values;
   auto T=v==0?low.trial_temperature_rise_K:v==1?high.trial_temperature_rise_K:full.thermal_solution.values;
   if(v==2)for(size_t i=0;i<T.size();++i)if(!fixed[i])T[i]+=.1*std::sin(i+.5);
   if(v==3){
    for(size_t i=0;i<V.size();++i)if(!fixed[i])V[i]+=.025*std::sin(i+.7);
    auto wrong=prob.thermal;
    for(size_t c=0;c<p.mesh.elements.size();++c){
      auto t=p.mesh.elements[c];auto g=fem::evaluate_tetrahedron_p1_physical_gradients_3d(p.mesh,c);
      double sq=0; for(size_t k=0;k<3;++k){double x=0;for(size_t j=1;j<4;++j)x+=(V[t[j]]-V[t[0]])*g.gradients[j][k];sq+=x*x;}
      wrong.cell_source[c]+=prob.electrical.cell_diffusivity[c]*sq;
    }
    T=fem::solve_scalar_diffusion_3d(wrong,options().thermal_solver).values;
   }
   for(int wkind=0;wkind<3;++wkind){
    std::vector<double>w(T.size());if(wkind==0)std::fill(w.begin(),w.end(),1./w.size());
    else{auto i=std::find(fixed.begin(),fixed.end(),false)-fixed.begin();w[i]=1.;if(wkind==2)w[i+1]=-1.;}
    auto start=Clock::now();auto dual=solve_electrothermal_functional_duals_3d(p,q,V,w,options().electrical_solver,options().thermal_solver);
    const double dualtime=std::chrono::duration<double>(Clock::now()-start).count();
    for(int dtype=0;dtype<(wkind==2&&v==3?3:1);++dtype){
     auto d=dual;if(dtype==1){std::fill(d.thermal_dual_K_per_W.begin(),d.thermal_dual_K_per_W.end(),0);std::fill(d.electrical_dual_K_per_A.begin(),d.electrical_dual_K_per_A.end(),0);}
     if(dtype==2)for(size_t i=0;i<w.size();++i)if(!fixed[i]){d.thermal_dual_K_per_W[i]*=-2.;d.electrical_dual_K_per_A[i]*=3.;}
     const double tol=1e-4;start=Clock::now();
     auto r=certify_electrothermal_functional_trial_3d(p,q,V,T,w,d,tol);
     if(!r.bounds)throw std::runtime_error(r.diagnostic);const auto&b=*r.bounds;const auto&sb=b.state_bounds;
     tim<<id<<','<<dualtime<<','<<std::chrono::duration<double>(Clock::now()-start).count()<<'\n';
     s<<id<<','<<n<<','<<v<<','<<wkind<<','<<dtype<<','<<q.drive_voltage_V<<','<<tol<<','<<int(r.status);
     for(auto a:{b.trial_functional,b.naive_state_interval,b.thermal_dual_interval,b.coupled_dual_interval,b.intersection})s<<','<<a.lower_K<<','<<a.upper_K;
     s<<','<<b.corrected_value_K<<','<<b.corrected_error_upper_K<<','<<b.thermal_dual_residual_upper<<','<<b.electrical_dual_residual_upper<<','<<b.thermal_dual_remainder_upper_K<<','<<b.linear_joule_remainder_upper_K<<','<<b.quadratic_joule_remainder_upper_K<<','<<sb.electrical_coercivity_lower_S<<','<<sb.thermal_coercivity_lower_W_per_K<<','<<sb.voltage_l2_error_upper_V<<','<<sb.electrical_energy_error_upper_sqrt_W<<','<<sb.temperature_l2_error_upper_K<<'\n';
     for(size_t i=0;i<w.size();++i)f<<id<<','<<i<<','<<V[i]<<','<<T[i]<<','<<full.electrical_solution.values[i]<<','<<full.thermal_solution.values[i]<<','<<w[i]<<','<<d.thermal_dual_K_per_W[i]<<','<<d.electrical_dual_K_per_A[i]<<'\n';
     for(size_t c=0;c<p.mesh.elements.size();++c)co<<id<<','<<c<<','<<prob.electrical.cell_diffusivity[c]<<','<<prob.thermal.cell_diffusivity[c]<<','<<prob.thermal.cell_source[c]<<'\n';
     ++id;
    }
   }
  }
 }
 std::cout<<id<<" native functional cases\n";
}
