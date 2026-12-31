#include "fixture.hpp"
#include "alloc_tracker.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>
using namespace toxal;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string dir=argv[1];
 auto csv=[&](auto name,auto header){std::ofstream f(dir+"/"+name);f<<std::setprecision(17)<<header<<"\n";return f;};
 auto sum=csv("summary.csv","id,n,opt,loss,flux,hetero,scenario,status,R,T,A,incident,reflected,transmitted,absorbed,integrated_deposition,optical_closure,transfer_closure,power_limit,attempts");
 auto at=csv("attempts.csv","id,attempt,matrix_free,status,iterations,actions,residual,generated,constraint,defect,free_residual,cert_status,coercivity,residual_upper,l2_upper,energy_upper");
 auto nodes=csv("nodes.csv","id,node,x,y,z,fixed,rise");
 auto cells=csv("cells.csv","id,cell,i,j,k,l,conductivity,q");
 auto opt=csv("optical.csv","id,j,left,right,eps_re,eps_im,E_left_re,E_left_im,E_right_re,E_right_im,absorption");
 auto cost=csv("cost.csv","id,us,peak,requests");
 unsigned id=0;
 for(unsigned n:{2u,4u,6u})for(unsigned cfg=0;cfg<3;++cfg){
  unsigned no=12*n;double loss=cfg==1?.5:.18;double flux=cfg==2?0.:5e8;
  auto p=fixtures::coupon(n,no,loss,flux,cfg==1);
  physics::CertifiedPlanarHeatOptions3D o;
  const auto run=[&](unsigned scenario){
   alloc::start();auto t=std::chrono::steady_clock::now();
   auto r=physics::solve_certified_planar_heat_3d(p,o);
   double us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-t).count();auto measure=alloc::stop();
   cost<<id<<','<<us<<','<<measure.peak<<','<<measure.requests<<"\n";
   sum<<id<<','<<n<<','<<no<<','<<loss<<','<<flux<<','<<(cfg==1)<<','<<scenario<<','<<int(r.status)<<','<<r.optical.reflectance<<','<<r.optical.transmittance<<','<<r.optical.absorptance<<','<<r.incident_W<<','<<r.reflected_W<<','<<r.transmitted_W<<','<<r.deposition.absorbed_W<<','<<r.integrated_deposition_W<<','<<r.optical_closure_W<<','<<r.transfer_closure_W<<','<<r.power_limit_W<<','<<r.attempts.size()<<"\n";
   for(std::size_t i=0;i<r.attempts.size();++i){auto& a=r.attempts[i];at<<id<<','<<i<<','<<a.matrix_free<<','<<int(a.status)<<','<<a.iterations<<','<<a.operator_applications<<','<<a.solver_residual_W;
    if(a.energy){auto e=*a.energy;at<<','<<e.generated_heat<<','<<e.constraint_outward_heat<<','<<e.signed_balance_defect<<','<<e.max_free_equation_residual;}
    else at<<",nan,nan,nan,nan";
    if(a.certificate){at<<','<<int(a.certificate->status);if(a.certificate->bounds){auto b=*a.certificate->bounds;at<<','<<b.coercivity_lower_W_per_K<<','<<b.residual_upper_W<<','<<b.l2_temperature_error_upper_K<<','<<b.energy_error_upper_sqrt_W_K;}else at<<",nan,nan,nan,nan";}else at<<",nan,nan,nan,nan,nan";
    at<<"\n";
   }
   std::vector<bool> fixed(p.mesh.nodes.size());for(auto i:p.fixed_nodes)fixed[i]=true;
   for(std::size_t i=0;i<p.mesh.nodes.size();++i){auto x=p.mesh.nodes[i];nodes<<id<<','<<i<<','<<x.x<<','<<x.y<<','<<x.z<<','<<fixed[i]<<','<<(r.qualified_temperature_rise_K.empty()?NAN:r.qualified_temperature_rise_K[i])<<"\n";}
   for(std::size_t i=0;i<p.mesh.elements.size();++i){auto e=p.mesh.elements[i];cells<<id<<','<<i<<','<<e[0]<<','<<e[1]<<','<<e[2]<<','<<e[3]<<','<<p.conductivity_W_m_K[i]<<','<<(r.deposition.cell_density_W_m3.empty()?NAN:r.deposition.cell_density_W_m3[i])<<"\n";}
   for(std::size_t i=0;i<p.relative_permittivity.size();++i){auto e=p.relative_permittivity[i];auto a=r.optical.electric_field[i],b=r.optical.electric_field[i+1];opt<<id<<','<<i<<','<<p.optical_planes_m[i]<<','<<p.optical_planes_m[i+1]<<','<<e.real()<<','<<e.imag()<<','<<a.real()<<','<<a.imag()<<','<<b.real()<<','<<b.imag()<<','<<r.optical.cell_absorptance[i]<<"\n";}
   ++id;
  };
  run(0);
  if(n==2&&cfg==0){o.matrix_free.max_iterations=1;run(1);o.allow_assembled_fallback=false;run(2);o=physics::CertifiedPlanarHeatOptions3D{};o.maximum_discrete_l2_error_K=1e-40;run(3);o=physics::CertifiedPlanarHeatOptions3D{};o.optical_fraction_tolerance=1e-30;run(4);o=physics::CertifiedPlanarHeatOptions3D{};o.matrix_free.relative_tolerance=.99;o.matrix_free.absolute_tolerance=1.;o.allow_assembled_fallback=false;run(5);}
 }
 std::cout<<id<<" pipeline cases with native optics, conservative deposition, heat solver and gate traces\n";
}
