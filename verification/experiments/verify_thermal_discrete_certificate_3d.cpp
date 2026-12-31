#include "toxal/physics/thermal_reduced_basis_3d.hpp"
#include "toxal/physics/thermal_discrete_certificate_3d.hpp"
#include <limits>
#include "toxal/fem/energy_balance_3d.hpp"
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
using namespace toxal::physics;
using Clock=std::chrono::steady_clock;
double ms(Clock::time_point a){return std::chrono::duration<double,std::milli>(Clock::now()-a).count();}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::string path=argv[1];std::ofstream meshes(path+"/meshes.csv"),nodes(path+"/nodes.csv"),cells(path+"/cells.csv"),train(path+"/training.csv"),held(path+"/heldout.csv"),fields(path+"/fields.csv"),timing(path+"/timing.csv"),cert(path+"/certificates.csv"),coeff(path+"/coefficients.csv");
 if(!meshes||!nodes||!cells||!train||!held||!fields||!timing||!cert||!coeff)return 3;
 for(auto* f:{&meshes,&nodes,&cells,&train,&held,&fields,&timing,&cert,&coeff})*f<<std::setprecision(17);
 meshes<<"mesh,n,nodes,cells,high_rank,low_rank,high_samples,low_samples,high_doubles,low_doubles\n";
 nodes<<"mesh,node,x,y,z,fixed\n";cells<<"mesh,cell,n0,n1,n2,n3,k0,k1,q0,q1,q2\n";
 train<<"mesh,model,sample,k0,k1,q0,q1,q2\n";
 held<<"mesh,query,k0,k1,q0,q1,q2,model,status,rank,residual,rhs,limit,generation,outward,balance,energy,full_iters,full_residual\n";
 fields<<"mesh,query,model,node,full_rise,trial_rise\n";
 timing<<"mesh,query,model,stage,elapsed_ms\n";
 cert<<"mesh,query,model,tolerance,status,lambda_lower,rho_upper,l2_upper,energy_upper,graph_edges\n";
 coeff<<"mesh,query,cell,k,q\n";
 std::size_t mid=0;
 for(int n:{8,16,24}){
  ThermalAffineCoupon3D c;c.mesh=toxal::fem::make_box_mesh_3d(0,.04,0,.02,0,.01,n,n/2,n/4).mesh;
  c.min_parameters={{.5,.5},{0,0,0}};c.max_parameters={{4,4},{2,2,2}};
  c.conductivity_modes_W_m_K.resize(2);c.source_modes_W_m3.resize(3);
  for(std::size_t i=0;i<c.mesh.nodes.size();++i){
   auto p=c.mesh.nodes[i];const bool fixed=p.x==0||p.x==.04;if(fixed)c.fixed_nodes.push_back(i);
   nodes<<mid<<','<<i<<','<<p.x<<','<<p.y<<','<<p.z<<','<<fixed<<'\n';
  }
  for(std::size_t i=0;i<c.mesh.elements.size();++i){
   auto e=c.mesh.elements[i];double x=0,y=0,z=0;
   for(auto j:e){x+=c.mesh.nodes[j].x/.04/4;y+=c.mesh.nodes[j].y/.02/4;z+=c.mesh.nodes[j].z/.01/4;}
   const double k0=x<.5?1.:0.,k1=1-k0,q0=1e5;
   const double q1=3e5*std::exp(-35*((x-.25)*(x-.25)+(y-.75)*(y-.75)+(z-.75)*(z-.75)));
   const double q2=3e5*std::exp(-35*((x-.75)*(x-.75)+(y-.25)*(y-.25)+(z-.75)*(z-.75)));
   c.conductivity_modes_W_m_K[0].push_back(k0);c.conductivity_modes_W_m_K[1].push_back(k1);
   c.source_modes_W_m3[0].push_back(q0);c.source_modes_W_m3[1].push_back(q1);c.source_modes_W_m3[2].push_back(q2);
   cells<<mid<<','<<i;for(auto j:e)cells<<','<<j;cells<<','<<k0<<','<<k1<<','<<q0<<','<<q1<<','<<q2<<'\n';
  }
  std::vector<ThermalAffineParameters3D> samples;
  for(auto k:std::vector<std::vector<double>>{{.5,4},{1,2},{2,2},{2,1},{4,.5}})for(int j=0;j<3;++j){
   std::vector<double> q(3);q[j]=1;
   samples.push_back({k,q});
  }
  std::vector<ThermalAffineParameters3D> small{samples[0],samples[1]};
  auto dump=[&](int model,const auto& v){for(std::size_t j=0;j<v.size();++j){train<<mid<<','<<model<<','<<j;for(double k:v[j].conductivity_weights)train<<','<<k;for(double q:v[j].source_weights)train<<','<<q;train<<'\n';}};
  dump(0,small);dump(1,samples);
  ThermalReducedTrainingOptions3D options;options.maximum_rank=15;options.full_solver.relative_tolerance=1e-11;options.full_solver.absolute_tolerance=0;options.full_solver.max_iterations=20000;options.full_solver.preconditioner=toxal::linalg::PreconditionerType::Jacobi;
  auto start=Clock::now();const auto high=train_thermal_reduced_basis_3d(c,samples,options);const double high_time=ms(start);
  options.maximum_rank=2;start=Clock::now();const auto low=train_thermal_reduced_basis_3d(c,small,options);const double low_time=ms(start);
  timing<<mid<<",-1,1,train,"<<high_time<<'\n'<<mid<<",-1,0,train,"<<low_time<<'\n';
  meshes<<mid<<','<<n<<','<<c.mesh.nodes.size()<<','<<c.mesh.elements.size()<<','<<high.rank()<<','<<low.rank()<<','<<high.training_samples()<<','<<low.training_samples()<<','<<high.stored_double_count()<<','<<low.stored_double_count()<<'\n';
  std::vector<ThermalAffineParameters3D> queries{
    {{2,2},{1.1,0,0}},{{.75,3.3},{.4,1.2,.8}},{{1.4,3.1},{.7,.8,1.2}},{{3.6,.8},{.8,.2,1.5}},
    {{1.1,1.7},{1.2,1.,.6}},{{3.8,2.1},{.4,1.8,.5}},{{.55,.6},{1.5,.9,.2}},{{3.7,3.4},{.6,.5,1.8}},
    {{.5,4},{.7,.6,.9}},{{4,.5},{1.1,.2,1.4}},{{1,1},{0,0,0}},{{2.8,1.6},{1.7,.4,1.3}},
    {{4.1,1.},{1,1,1}}
  };
  ThermalReducedPredictionOptions3D po;po.relative_residual_tolerance=5e-3;po.absolute_residual_tolerance_W=1e-12;
  for(std::size_t j=0;j<queries.size();++j){
   const auto& par=queries[j];bool inside=j+1<queries.size();toxal::fem::ScalarDiffusion3DResult full;
   if(inside){
    auto full_problem=make_affine_thermal_rise_problem_3d(c,par);
    for(std::size_t e=0;e<full_problem.cell_diffusivity.size();++e)
        coeff<<mid<<','<<j<<','<<e<<','<<full_problem.cell_diffusivity[e]<<','<<full_problem.cell_source[e]<<'\n';
    start=Clock::now();full=toxal::fem::solve_scalar_diffusion_3d(full_problem,options.full_solver);
    timing<<mid<<','<<j<<",-1,full,"<<ms(start)<<'\n';
    if(!full.linear_solver.converged)throw std::runtime_error("Full holdout solve failed.");
   }
   for(int model:{0,1}){
    const auto& M=model?high:low;start=Clock::now();auto r=M.predict(par,po);
    timing<<mid<<','<<j<<','<<model<<",predict,"<<ms(start)<<'\n';
    held<<mid<<','<<j;for(double k:par.conductivity_weights)held<<','<<k;for(double q:par.source_weights)held<<','<<q;
    held<<','<<model<<','<<static_cast<int>(r.status)<<','<<M.rank()<<','<<r.residual_norm_W<<','<<r.rhs_norm_W<<','<<r.residual_limit_W<<','<<r.generated_heat_W<<','<<r.constraint_outward_heat_W<<','<<r.signed_balance_defect_W<<','<<r.galerkin_energy_defect_W_K<<','<<full.linear_solver.iterations<<','<<full.linear_solver.residual_norm<<'\n';
    if(inside){
      const double tolerance=.1;
      start=Clock::now();auto proof=certify_thermal_trial_3d(c,par,r.trial_temperature_rise_K,tolerance);
      timing<<mid<<','<<j<<','<<model<<",certificate,"<<ms(start)<<'\n';
      cert<<mid<<','<<j<<','<<model<<','<<tolerance<<','<<static_cast<int>(proof.status);
      if(proof.bounds){
        const auto& b=*proof.bounds;
        cert<<','<<b.coercivity_lower_W_per_K<<','<<b.residual_upper_W<<','<<b.l2_temperature_error_upper_K<<','<<b.energy_error_upper_sqrt_W_K<<','<<b.graph_edges;
      }else cert<<",nan,nan,nan,nan,0";
      cert<<'\n';
    }
    if(inside)for(std::size_t i=0;i<full.values.size();++i)fields<<mid<<','<<j<<','<<model<<','<<i<<','<<full.values[i]<<','<<r.trial_temperature_rise_K[i]<<'\n';
   }
  }
  ++mid;
 }
 std::cout<<"native thermal meshes "<<mid<<"; 13 heldout parameter queries/model/mesh\n";
}
