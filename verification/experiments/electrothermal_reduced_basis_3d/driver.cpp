#include "../../../tests/electrothermal_reduced_fixture.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace electrothermal_reduced_fixture;
namespace fs=std::filesystem;using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
int main(int argc,char**argv) {
 if(argc!=2)return 2;fs::path out=argv[1];fs::create_directories(out);
 std::ofstream summary(out/"summary.csv"),models(out/"models.csv"),nodes(out/"mesh_nodes.csv"),cells(out/"mesh_cells.csv"),fields(out/"fields.csv"),snap(out/"training_snapshots.csv"),train(out/"training.csv"),timing(out/"timing.csv");
 for(auto*f:{&summary,&models,&nodes,&cells,&fields,&snap,&train,&timing})*f<<std::setprecision(17);
 models<<"model,mesh,N,skew,rank_e,rank_t,training_samples,stored_doubles\n";
 nodes<<"mesh,node,x,y,z,lift,e_fixed,t_fixed\n";
 cells<<"mesh,cell,a,b,c,d,sigma0,sigma1,k0,k1,q0,q1\n";
 summary<<"model,mesh,point,e0,e1,k0,k1,q0,q1,drive,status,eres,erhs,elim,tres,trhs,tlim,joule,terminal_work,terminal_current,base_heat,total_heat,wall_heat,thermal_balance,projection_defect,V_max_error,T_max_error,full_joule\n";
 fields<<"model,mesh,point,node,V_rom,T_rise_rom,V_full,T_rise_full\n";
 snap<<"mesh,sample,node,V_unit,T_rise\n";train<<"mesh,sample,e0,e1,k0,k1,q0,q1,drive\n";
 timing<<"model,mesh,point,stage,seconds\n";
 unsigned model=0;
 for(unsigned n:{4u,6u,8u}){
  const unsigned mesh=n;const bool skew=n!=4;const auto p=coupon(n,skew);const auto opts=options();
  std::vector<bool> ef(p.mesh.nodes.size()),tf(ef.size());std::vector<double> lift(ef.size());
  for(auto q:p.normalized_electrical_constraints){ef[q.node]=true;lift[q.node]=q.value;}for(auto i:p.thermal_fixed_nodes)tf[i]=true;
  for(std::size_t i=0;i<p.mesh.nodes.size();++i){auto q=p.mesh.nodes[i];nodes<<mesh<<','<<i<<','<<q.x<<','<<q.y<<','<<q.z<<','<<lift[i]<<','<<ef[i]<<','<<tf[i]<<'\n';}
  for(std::size_t i=0;i<p.mesh.elements.size();++i){auto c=p.mesh.elements[i];cells<<mesh<<','<<i<<','<<c[0]<<','<<c[1]<<','<<c[2]<<','<<c[3]<<','<<p.electrical_modes_S_m[0][i]<<','<<p.electrical_modes_S_m[1][i]<<','<<p.thermal_modes_W_m_K[0][i]<<','<<p.thermal_modes_W_m_K[1][i]<<','<<p.base_heat_modes_W_m3[0][i]<<','<<p.base_heat_modes_W_m3[1][i]<<'\n';}
  if(n==4)for(unsigned i=0;i<24;++i){
   auto q=training_point(i);train<<mesh<<','<<i<<','<<q.electrical_conductivity_weights[0]<<','<<q.electrical_conductivity_weights[1]<<','<<q.thermal_conductivity_weights[0]<<','<<q.thermal_conductivity_weights[1]<<','<<q.base_heat_weights[0]<<','<<q.base_heat_weights[1]<<','<<q.drive_voltage_V<<'\n';
   auto unit=q;unit.drive_voltage_V=1.;
   auto p1=make_affine_electrothermal_problem_3d(p,unit);
   auto dc=solve_dc_joule_heating_3d(p1.electrical,opts.electrical_solver);
   for(std::size_t e=0;e<p1.thermal.cell_source.size();++e)p1.thermal.cell_source[e]+=q.drive_voltage_V*q.drive_voltage_V*dc.joule_density[e];
   auto t=fem::solve_scalar_diffusion_3d(p1.thermal,opts.thermal_solver);
   if(!t.linear_solver.converged)throw std::runtime_error("training export nonconverged");
   for(std::size_t j=0;j<p.mesh.nodes.size();++j)snap<<mesh<<','<<i<<','<<j<<','<<dc.electrical_solution.values[j]<<','<<t.values[j]<<'\n';
  }
  std::vector<ElectrothermalReducedParameters3D> points;std::vector<Electrothermal3DResult> full;std::vector<double> full_time;
  for(unsigned point=0;point<17;++point) {
   auto q=heldout_point(point);
   if(point==16){q.drive_voltage_V=0.;q.base_heat_weights={0.,0.};}
   points.push_back(q);auto t=Clock::now();
   full.push_back(solve_one_way_electrothermal_3d(make_affine_electrothermal_problem_3d(p,q),opts.electrical_solver,opts.thermal_solver));
   full_time.push_back(elapsed(t));
  }
  for(unsigned rank:{0u,1u}){
   ++model;const auto o=rank==0?options(2,3):options(8,16);
   auto t=Clock::now();const auto rb=train_electrothermal_reduced_basis_3d(p,training(rank?24:8),o);
   timing<<model<<','<<mesh<<",0,train,"<<elapsed(t)<<'\n';
   models<<model<<','<<mesh<<','<<n<<','<<skew<<','<<rb.electrical_rank()<<','<<rb.thermal_rank()<<','<<rb.training_samples()<<','<<rb.stored_double_count()<<'\n';
   for(unsigned point=0;point<18;++point){
    auto q=point<17?points[point]:heldout_point(19);
    if(point==17)q.drive_voltage_V=1.1;
    t=Clock::now();const auto a=rb.predict(q);const double predtime=elapsed(t);
    timing<<model<<','<<mesh<<','<<point<<",predict,"<<predtime<<'\n';
    double ve=0.,te=0.,fJ=0.;
    if(point<17){
     const auto& b=full[point];timing<<model<<','<<mesh<<','<<point<<",full,"<<full_time[point]<<'\n';fJ=b.total_joule_power_watts;
     if(a.trial_voltage_V.empty())throw std::runtime_error("in-box trial field missing");
     for(std::size_t j=0;j<p.mesh.nodes.size();++j){
      ve=std::max(ve,std::abs(a.trial_voltage_V[j]-b.electrical_solution.values[j]));te=std::max(te,std::abs(a.trial_temperature_rise_K[j]-b.thermal_solution.values[j]));
      fields<<model<<','<<mesh<<','<<point<<','<<j<<','<<a.trial_voltage_V[j]<<','<<a.trial_temperature_rise_K[j]<<','<<b.electrical_solution.values[j]<<','<<b.thermal_solution.values[j]<<'\n';
     }
    }else if(a.status!=ElectrothermalReducedStatus3D::OutOfDomain||!a.trial_voltage_V.empty())throw std::runtime_error("OOD trial escaped");
    summary<<model<<','<<mesh<<','<<point<<','<<q.electrical_conductivity_weights[0]<<','<<q.electrical_conductivity_weights[1]<<','<<q.thermal_conductivity_weights[0]<<','<<q.thermal_conductivity_weights[1]<<','<<q.base_heat_weights[0]<<','<<q.base_heat_weights[1]<<','<<q.drive_voltage_V<<','<<static_cast<int>(a.status)<<','<<a.electrical_residual_A<<','<<a.electrical_rhs_norm_A<<','<<a.electrical_limit_A<<','<<a.thermal_residual_W<<','<<a.thermal_rhs_norm_W<<','<<a.thermal_limit_W<<','<<a.joule_power_W<<','<<a.terminal_input_power_W<<','<<a.terminal_outward_current_A<<','<<a.base_heat_W<<','<<a.thermal_generated_W<<','<<a.thermal_constraint_outward_W<<','<<a.thermal_balance_defect_W<<','<<a.joule_projection_relative_defect<<','<<ve<<','<<te<<','<<fJ<<'\n';
   }
  }
 }
 std::cout<<model<<" reduced models, 96 heldout plus6 dark and6 out-of-domain predictions\n";
}
