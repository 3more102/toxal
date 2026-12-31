#include "../../../tests/electrothermal_reduced_fixture.hpp"
#include "toxal/physics/electrothermal_discrete_certificate_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace electrothermal_reduced_fixture;
using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 std::ofstream s(out/"summary.csv"),f(out/"fields.csv"),ns(out/"nodes.csv"),cs(out/"cells.csv"),coeff(out/"coefficients.csv"),time(out/"timing.csv");
 for(auto*a:{&s,&f,&ns,&cs,&coeff,&time})*a<<std::setprecision(17);
 s<<"case,mesh,variant,point,drive,rom_status,cert_status,Vtol,Ttol,lambdaE,lambdaT,rE,Vbound,Ebound,Pupper,joule_l1,joule_load,rT,coupled_rT,Tbound,Tenergy,graph_edges\n";
 f<<"case,node,V_trial,T_trial,V_full,T_full\n";ns<<"mesh,node,x,y,z,lift,ef,tf\n";cs<<"mesh,cell,a,b,c,d\n";
 coeff<<"case,cell,sigma,k,base\n";time<<"case,seconds\n";
 unsigned id=0;
 for(unsigned n:{2,3,4,6,8}){
  auto p=coupon(n,n>=4);std::vector<bool>ef(p.mesh.nodes.size()),tf(ef.size());std::vector<double>lift(ef.size());
  for(auto q:p.normalized_electrical_constraints){ef[q.node]=true;lift[q.node]=q.value;}for(auto q:p.thermal_fixed_nodes)tf[q]=true;
  for(size_t i=0;i<p.mesh.nodes.size();++i){auto q=p.mesh.nodes[i];ns<<n<<','<<i<<','<<q.x<<','<<q.y<<','<<q.z<<','<<lift[i]<<','<<ef[i]<<','<<tf[i]<<'\n';}
  for(size_t i=0;i<p.mesh.elements.size();++i){auto a=p.mesh.elements[i];cs<<n<<','<<i<<','<<a[0]<<','<<a[1]<<','<<a[2]<<','<<a[3]<<'\n';}
  auto low=train_electrothermal_reduced_basis_3d(p,training(8),options(2,3));auto high=train_electrothermal_reduced_basis_3d(p,training(),options());
  for(unsigned point=0;point<13;++point){
   auto q=heldout_point(point);if(point==12){q.drive_voltage_V=0.;q.base_heat_weights={0.,0.};}
   auto prob=make_affine_electrothermal_problem_3d(p,q);auto full=solve_one_way_electrothermal_3d(prob,options().electrical_solver,options().thermal_solver);
   auto record=[&](unsigned variant,int rom_status,const std::vector<double>&V,const std::vector<double>&T,double vtol,double ttol){
    ++id;auto start=Clock::now();auto a=certify_electrothermal_trial_3d(p,q,V,T,vtol,ttol);time<<id<<','<<elapsed(start)<<'\n';
    if(!a.bounds)throw std::runtime_error(a.diagnostic);const auto&b=*a.bounds;
    s<<id<<','<<n<<','<<variant<<','<<point<<','<<q.drive_voltage_V<<','<<rom_status<<','<<int(a.status)<<','<<vtol<<','<<ttol<<','<<b.electrical_coercivity_lower_S<<','<<b.thermal_coercivity_lower_W_per_K<<','<<b.electrical_residual_upper_A<<','<<b.voltage_l2_error_upper_V<<','<<b.electrical_energy_error_upper_sqrt_W<<','<<b.trial_joule_power_upper_W<<','<<b.coupled_joule_cell_l1_error_upper_W<<','<<b.coupled_joule_free_load_l2_error_upper_W<<','<<b.thermal_trial_residual_upper_W<<','<<b.coupled_thermal_residual_upper_W<<','<<b.temperature_l2_error_upper_K<<','<<b.thermal_energy_error_upper_sqrt_W_K<<','<<b.graph_edges<<'\n';
    for(size_t i=0;i<V.size();++i)f<<id<<','<<i<<','<<V[i]<<','<<T[i]<<','<<full.electrical_solution.values[i]<<','<<full.thermal_solution.values[i]<<'\n';
    for(size_t i=0;i<p.mesh.elements.size();++i)coeff<<id<<','<<i<<','<<prob.electrical.cell_diffusivity[i]<<','<<prob.thermal.cell_diffusivity[i]<<','<<prob.thermal.cell_source[i]<<'\n';
   };
   for(unsigned rank:{0,1}){auto r=(rank?high:low).predict(q);record(rank,int(r.status),r.trial_voltage_V,r.trial_temperature_rise_K,.001,.05);}
   if(point==4){
    for(unsigned j=0;j<3;++j){
     auto V=full.electrical_solution.values;double amp=j==0?.01:j==1?.05:.2;
     for(size_t i=0;i<V.size();++i)if(!ef[i])V[i]+=amp*std::sin(static_cast<double>(i));
     auto th=prob.thermal;
     for(size_t e=0;e<p.mesh.elements.size();++e){
      const auto g=fem::evaluate_tetrahedron_p1_physical_gradients_3d(p.mesh,e);const auto& a=p.mesh.elements[e];std::array<double,3>grad{};
      for(unsigned v=1;v<4;++v)for(unsigned k=0;k<3;++k)grad[k]+=(V[a[v]]-V[a[0]])*g.gradients[v][k];
      double sq=0.;for(auto x:grad)sq+=x*x;th.cell_source[e]+=prob.electrical.cell_diffusivity[e]*sq;
     }
     auto T=fem::solve_scalar_diffusion_3d(th,options().thermal_solver).values;
     record(j+2,-1,V,T,100.,.01);
    }
   }
  }
 }
 std::cout<<id<<" native coupled certificate cases\n";
}
