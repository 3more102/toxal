#include "toxal/physics/maxwell_cavity_sparse_3d.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using namespace toxal::physics;
struct Fixture{std::string name;int n;double a,b,c,eps;bool graded;};
int main(int argc,char**argv){
 if(argc!=2)throw std::invalid_argument("benchmark output_directory");
 const std::filesystem::path dir(argv[1]);std::filesystem::create_directories(dir);
 std::ofstream status(dir/"status.csv"),modes(dir/"modes.csv"),matrix(dir/"matrix.csv"),edges(dir/"edges.csv"),nodes(dir/"nodes.csv"),cells(dir/"cells.csv"),cost(dir/"timing.csv");
 for(auto*p:{&status,&modes,&matrix,&edges,&nodes,&cells,&cost})*p<<std::setprecision(17);
 status<<"fixture,n,shift_scale,subspace_limit,status,mode_count,subspace,operator_applications,shift_iterations,projection_iterations,nullspace,extra_zero_modes,shift,cutoff\n";
 modes<<"fixture,n,shift_scale,subspace_limit,mode,lambda,frequency_hz,relative_residual,edge_id,value\n";
 matrix<<"fixture,kind,row,column,value\n";edges<<"fixture,id,n0,n1,reduced\n";nodes<<"fixture,id,x,y,z\n";cells<<"fixture,id,n0,n1,n2,n3,eps,mu\n";cost<<"fixture,n,shift_scale,subspace_limit,seconds\n";
 std::vector<Fixture> fixtures{{"rect_n2",2,1.,.8,.6,2.,false},{"cube_n2",2,1.,1.,1.,1.,false},{"hetero_n2",2,1.,.8,.6,2.,true},{"rect_n3",3,1.,.8,.6,2.,false}};
 for(const auto&f:fixtures){
  auto mesh=toxal::fem::make_box_mesh_3d(0,f.a,0,f.b,0,f.c,f.n,f.n,f.n).mesh;
  std::vector<MaxwellCellMaterial3D> materials;for(std::size_t j=0;j<mesh.elements.size();++j){double eps=f.graded?1.5+double(j%3)*.5:f.eps;double mu=f.graded?1+.1*(j%2):1.;materials.push_back({{eps,0.},mu});auto t=mesh.elements[j];cells<<f.name<<','<<j<<','<<t[0]<<','<<t[1]<<','<<t[2]<<','<<t[3]<<','<<eps<<','<<mu<<'\n';}
  for(std::size_t j=0;j<mesh.nodes.size();++j){auto p=mesh.nodes[j];nodes<<f.name<<','<<j<<','<<p.x<<','<<p.y<<','<<p.z<<'\n';}
  auto sys=assemble_maxwell_cavity_3d(mesh,materials);
  std::vector<long> red(sys.edges.size(),-1);for(std::size_t j=0;j<sys.free_edges.size();++j)red[sys.free_edges[j]]=long(j);
  for(std::size_t j=0;j<sys.edges.size();++j)edges<<f.name<<','<<j<<','<<sys.edges[j][0]<<','<<sys.edges[j][1]<<','<<red[j]<<'\n';
  sys.stiffness.for_each_nonzero([&](auto i,auto j,double v){matrix<<f.name<<",K,"<<i<<','<<j<<','<<v<<'\n';});
  sys.mass.for_each_nonzero([&](auto i,auto j,double v){matrix<<f.name<<",M,"<<i<<','<<j<<','<<v<<'\n';});
  std::vector<std::pair<double,std::size_t>> configs;
  for(double shift:{.05,100.,1e4,1e6,1e8}){
   if(f.n==3&&(shift==1e4||shift==1e8))continue;
   configs.emplace_back(shift,f.n==2?64:160);
  }
  if(f.name=="rect_n2")configs.emplace_back(1e8,5);
  for(auto[shift,subspace]:configs){
   MaxwellCavitySparseOptions3D opt;opt.max_modes=3;opt.max_subspace=subspace;opt.shift_scale=shift;opt.relative_tolerance=1e-9;opt.shift_solve_relative_tolerance=1e-13;opt.projection_relative_tolerance=1e-13;
   auto start=std::chrono::steady_clock::now();
   try {
    auto r=solve_maxwell_cavity_shift_invert_3d(mesh,sys,opt);
    double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    status<<f.name<<','<<f.n<<','<<shift<<','<<subspace<<','<<(r.converged?"converged":"not_converged")<<','<<r.modes.size()<<','<<r.subspace_dimension<<','<<r.operator_applications<<','<<r.shift_solve_iterations<<','<<r.projection_solve_iterations<<','<<r.gradient_nullspace_dimension<<','<<r.additional_zero_modes_detected<<','<<r.shift<<','<<r.nullspace_cutoff<<'\n';
    for(std::size_t j=0;j<r.modes.size();++j)for(std::size_t e=0;e<r.modes[j].edge_field.size();++e){const auto&m=r.modes[j];modes<<f.name<<','<<f.n<<','<<shift<<','<<subspace<<','<<j<<','<<m.vacuum_wavenumber_squared<<','<<m.frequency_hz<<','<<m.relative_residual<<','<<e<<','<<m.edge_field[e]<<'\n';}
    cost<<f.name<<','<<f.n<<','<<shift<<','<<subspace<<','<<elapsed<<'\n';
    std::cout<<f.name<<" shift "<<shift<<" "<<(r.converged?"converged":"not_converged")<<'\n'<<std::flush;
   }catch(const std::exception&e){
    double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::string msg=e.what();std::replace(msg.begin(),msg.end(),',',';');
    status<<f.name<<','<<f.n<<','<<shift<<','<<subspace<<",exception:"<<msg<<",0,0,0,0,0,0,0,0,0\n";
    cost<<f.name<<','<<f.n<<','<<shift<<','<<subspace<<','<<elapsed<<'\n';
    std::cout<<f.name<<" shift "<<shift<<" exception "<<msg<<'\n'<<std::flush;
   }
  }
 }
}
