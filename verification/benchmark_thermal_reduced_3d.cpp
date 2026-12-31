#include "toxal/fem/diffusion_3d.hpp"
#include "thermal_reduced_alloc_tracker.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace toxal::fem;
using toxal::linalg::SolverOptions;
constexpr double L=.04,W=.02,H=.004;
struct Case{std::string name;int kind;double kx,ky,kz,Q;bool ic;};
double expected(const Case&c,Point3D p){
 if(c.kind==4)return 250*(p.z-H/2);
 if(c.kind==5)return 300+10*p.x/L;
 if(c.kind==3)return 300+13/(1/100.+H/c.kz)*p.z/c.kz;
 return 300+10*p.z/H+c.Q*p.z*(H-p.z)/(2*c.kz);
}
int main(int argc,char**argv){
 if(argc<2||argc>3)throw std::invalid_argument("benchmark output_directory [--require-bound]");
 const bool require=argc==3&&std::string(argv[2])=="--require-bound";
 std::filesystem::path dir(argv[1]);std::filesystem::create_directories(dir);
 std::ofstream perf(dir/"performance.csv"),summary(dir/"summary.csv"),nodes(dir/"nodes.csv"),cells(dir/"cells.csv"),faces(dir/"faces.csv");
 for(auto*p:{&perf,&summary,&nodes,&cells,&faces})*p<<std::setprecision(17);
 perf<<"case,n,repetition,nodes,cells,fixed_nodes,peak_new_bytes,largest_new_bytes,allocations,seconds\n";
 summary<<"case,n,nz,nodes,cells,fixed_nodes,kx,ky,kz,Q,converged,iterations,residual,initial_residual,max_analytic_nodal_error,source_callback_count\n";
 nodes<<"case,n,id,x,y,z,prescribed,T,raw_solver_value,analytic_T\n";
 cells<<"case,n,id,n0,n1,n2,n3\n";
 faces<<"case,n,n0,n1,n2,bc,value1,value2\n";
 std::array<Case,6> cases{{{"thin_dirichlet",1,2,2,2,2e6,false},{"thin_anisotropic",1,40,4,2,2e6,true},{"all_fixed",2,2,2,2,2e6,false},{"mixed_robin",3,2,2,2,0,false},{"floating_neumann",4,2,2,2,0,false},{"x_dirichlet",5,2,2,2,0,false}}};
 bool bound_ok=true;
 for(auto c:cases)for(int n:{4,8,16}){
   int nz=c.kind==2?1:2;
   auto box=make_box_mesh_3d(0,L,0,W,0,H,n,n,nz);
   ScalarDiffusion3DProblem p;p.mesh=std::move(box.mesh);
   if(c.kx!=c.kz||c.ky!=c.kz)p.cell_diffusivity_tensors.assign(p.mesh.elements.size(),{c.kx,c.ky,c.kz,0,0,0});
   else p.cell_diffusivity.assign(p.mesh.elements.size(),c.kz);
   std::size_t callbacks=0;
   p.source=[&](double,double,double){++callbacks;return c.Q;};
   std::vector<double> prescribed(p.mesh.nodes.size(),std::numeric_limits<double>::quiet_NaN());
   for(std::size_t j=0;j<p.mesh.nodes.size();++j){
    auto v=p.mesh.nodes[j];bool fixed=false;double value=0;
    if(c.kind==5){if(v.x==0||v.x==L){fixed=true;value=v.x==0?300:310;}}
    else if(c.kind!=4){if(v.z==0){fixed=true;value=300;}else if(c.kind!=3&&v.z==H){fixed=true;value=310;}}
    if(fixed){prescribed[j]=value;p.dirichlet_constraints.push_back({j,value});}
   }
   for(auto face:box.boundary_faces){
    auto allz=[&](double h){return std::all_of(face.begin(),face.end(),[&](auto i){return p.mesh.nodes[i].z==h;});};
    if(c.kind==3&&allz(H)){
      p.robin_faces.push_back({face,[](double,double,double){return 100.;},[](double,double,double){return 313.;}});
      faces<<c.name<<','<<n<<','<<face[0]<<','<<face[1]<<','<<face[2]<<",Robin,100,313\n";
    }
    if(c.kind==4&&(allz(0)||allz(H))){
      double flux=allz(0)?c.kz*250:-c.kz*250;
      p.neumann_faces.push_back({face,[flux](double,double,double){return flux;}});
      faces<<c.name<<','<<n<<','<<face[0]<<','<<face[1]<<','<<face[2]<<",Neumann,"<<flux<<",0\n";
    }
   }
   for(std::size_t j=0;j<p.mesh.elements.size();++j){auto t=p.mesh.elements[j];cells<<c.name<<','<<n<<','<<j<<','<<t[0]<<','<<t[1]<<','<<t[2]<<','<<t[3]<<'\n';}
   SolverOptions opts;opts.max_iterations=20000;opts.relative_tolerance=1e-10;opts.absolute_tolerance=1e-12;opts.preconditioner=c.ic?toxal::linalg::PreconditionerType::IncompleteCholesky0:toxal::linalg::PreconditionerType::Jacobi;
   for(int repetition=0;repetition<3;++repetition){
     callbacks=0;auto start=std::chrono::steady_clock::now();alloc::start();
     auto r=solve_scalar_diffusion_3d(p,opts);
     auto stats=alloc::stop();auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
     if(!r.linear_solver.converged||callbacks!=4*p.mesh.elements.size())throw std::runtime_error(c.name+" failed convergence/callback completion");
     if(n==16&&(c.kind==1||c.kind==2)&&stats.largest>p.mesh.elements.size()*16*sizeof(toxal::linalg::Triplet)/2)bound_ok=false;
     perf<<c.name<<','<<n<<','<<repetition<<','<<p.mesh.nodes.size()<<','<<p.mesh.elements.size()<<','<<p.dirichlet_constraints.size()<<','<<stats.peak<<','<<stats.largest<<','<<stats.requests<<','<<seconds<<'\n';
     if(repetition==0){
       double err=0;
       for(std::size_t j=0;j<p.mesh.nodes.size();++j){auto v=p.mesh.nodes[j];double ref=expected(c,v);err=std::max(err,std::abs(r.values[j]-ref));
        nodes<<c.name<<','<<n<<','<<j<<','<<v.x<<','<<v.y<<','<<v.z<<','<<prescribed[j]<<','<<r.values[j]<<','<<r.linear_solver.solution[j]<<','<<ref<<'\n';}
       summary<<c.name<<','<<n<<','<<nz<<','<<p.mesh.nodes.size()<<','<<p.mesh.elements.size()<<','<<p.dirichlet_constraints.size()<<','<<c.kx<<','<<c.ky<<','<<c.kz<<','<<c.Q<<','<<r.linear_solver.converged<<','<<r.linear_solver.iterations<<','<<r.linear_solver.residual_norm<<','<<r.linear_solver.initial_residual_norm<<','<<err<<','<<callbacks<<'\n';
     }
   }
   std::cout<<c.name<<" n="<<n<<" done\n"<<std::flush;
 }
 std::cout<<"boundary-dense allocation bound "<<(bound_ok?"PASS":"FAIL")<<'\n';
 return require&&!bound_ok?1:0;
}
