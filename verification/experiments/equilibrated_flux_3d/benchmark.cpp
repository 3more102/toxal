#include "fixture.hpp"
#include "alloc_tracker.hpp"
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace toxal;using namespace toxal::fem;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string dir=argv[1];
 auto csv=[&](auto n,auto h){std::ofstream f(dir+"/"+n);f<<std::setprecision(17)<<h<<"\n";return f;};
 auto su=csv("summary.csv","id,n,contrast,source_scale,nodes,cells,faces,thermal_converged,thermal_iterations,graph_converged,graph_iterations,balance_pass,pre_balance,final_balance,raw_jump,interface_jump,gap,tree_repair");
 auto nd=csv("nodes.csv","id,node,x,y,z,T");auto ce=csv("cells.csv","id,cell,a,b,c,d,k,f,cx,cy,cz,qx,qy,qz,slope,source,balance,gap2");
 auto fa=csv("faces.csv","id,face,a,b,c,first,second,nx,ny,nz,area,raw_first,raw_second,preliminary,flux,dirichlet");
 auto co=csv("cost.csv","id,thermal_us,reconstruct_us,reconstruct_peak,requests");
 unsigned id=0;
 for(unsigned n:{2u,3u,4u})for(double contrast:{1.,10.,1000.})for(double source:{0.,2e5}){
  auto c=fixtures::coupon(n,contrast,source);
  auto begin=std::chrono::steady_clock::now();auto u=solve_scalar_diffusion_3d(c.p,{4000,1e-13,1e-18,linalg::PreconditionerType::IncompleteCholesky0});
  auto st=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-begin).count();
  alloc::start();begin=std::chrono::steady_clock::now();
  auto r=reconstruct_equilibrated_flux_3d(c.p.mesh,c.p.cell_diffusivity,c.p.cell_source,u.values,c.dirichlet);
  auto t=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-begin).count();auto mem=alloc::stop();
  co<<id<<','<<st<<','<<t<<','<<mem.peak<<','<<mem.requests<<"\n";
  su<<id<<','<<n<<','<<contrast<<','<<source<<','<<c.p.mesh.nodes.size()<<','<<c.p.mesh.elements.size()<<','<<r.faces.size()<<','<<u.linear_solver.converged<<','<<u.linear_solver.iterations<<','<<r.graph_solver.converged<<','<<r.graph_solver.iterations<<','<<r.balance_pass<<','<<r.maximum_preliminary_balance_W<<','<<r.maximum_final_balance_W<<','<<r.maximum_raw_interior_jump_W_m2<<','<<r.maximum_raw_material_jump_W_m2<<','<<r.constitutive_gap_sqrt_W_K<<','<<r.maximum_tree_repair_W<<"\n";
  for(std::size_t i=0;i<c.p.mesh.nodes.size();++i){auto p=c.p.mesh.nodes[i];nd<<id<<','<<i<<','<<p.x<<','<<p.y<<','<<p.z<<','<<u.values[i]<<"\n";}
  for(std::size_t i=0;i<c.p.mesh.elements.size();++i){auto e=c.p.mesh.elements[i];auto q=r.cells[i];ce<<id<<','<<i<<','<<e[0]<<','<<e[1]<<','<<e[2]<<','<<e[3]<<','<<c.p.cell_diffusivity[i]<<','<<c.p.cell_source[i]<<','<<q.centroid_m.x<<','<<q.centroid_m.y<<','<<q.centroid_m.z<<','<<q.flux_at_centroid_W_m2.x<<','<<q.flux_at_centroid_W_m2.y<<','<<q.flux_at_centroid_W_m2.z<<','<<q.slope_W_m3<<','<<q.source_W<<','<<q.balance_defect_W<<','<<q.constitutive_gap_squared_W_K<<"\n";}
  for(std::size_t i=0;i<r.faces.size();++i){auto f=r.faces[i];fa<<id<<','<<i<<','<<f.nodes[0]<<','<<f.nodes[1]<<','<<f.nodes[2]<<','<<f.first_cell<<',';if(f.second_cell)fa<<*f.second_cell;else fa<<-1;fa<<','<<f.normal_from_first.x<<','<<f.normal_from_first.y<<','<<f.normal_from_first.z<<','<<f.area_m2<<','<<f.raw_first_outward_W<<','<<f.raw_second_along_first_W<<','<<f.preliminary_flux_W<<','<<f.equilibrated_flux_W<<','<<f.dirichlet<<"\n";}
  ++id;
 }
 std::cout<<id<<" native layered P1 conduction and equilibrated face-graph solves\n";
}
