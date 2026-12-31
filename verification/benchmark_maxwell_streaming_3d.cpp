#include "toxal/physics/maxwell_3d.hpp"
#include "toxal/physics/maxwell_cavity_3d.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <new>
#include <stdexcept>
#include <string>

// Single-threaded allocation-request accounting for default C++ new/new[].
// Excludes allocator metadata, RSS, and explicit malloc/overaligned requests.
namespace alloc {
struct alignas(std::max_align_t) Header { std::size_t n; bool tracked; };
struct Stats{std::size_t peak{},largest{},requests{};};
bool enabled=false;std::size_t live=0;Stats stats{};
void start(){if(live!=0)throw std::logic_error("tracked allocation leaked into next measurement");stats={};enabled=true;}
Stats stop(){enabled=false;return stats;}
void* get(std::size_t n){
 if(n>std::numeric_limits<std::size_t>::max()-sizeof(Header))throw std::bad_alloc();
 auto*h=static_cast<Header*>(std::malloc(sizeof(Header)+std::max(n,std::size_t(1))));
 if(!h)throw std::bad_alloc();
 h->n=n;h->tracked=enabled;
 if(enabled){live+=n;stats.peak=std::max(stats.peak,live);stats.largest=std::max(stats.largest,n);++stats.requests;}
 return h+1;
}
void put(void*p)noexcept{if(!p)return;auto*h=static_cast<Header*>(p)-1;if(h->tracked)live-=h->n;std::free(h);}
}
void* operator new(std::size_t n){return alloc::get(n);}
void* operator new[](std::size_t n){return alloc::get(n);}
void operator delete(void*p)noexcept{alloc::put(p);}
void operator delete[](void*p)noexcept{alloc::put(p);}
void operator delete(void*p,std::size_t)noexcept{alloc::put(p);}
void operator delete[](void*p,std::size_t)noexcept{alloc::put(p);}

using namespace toxal::fem;using namespace toxal::physics;
using C=std::complex<double>;
const double k0=2.3;
struct Scenario{std::string name;int bc;bool loss;bool cavity;};
int main(int argc,char**argv){
 if(argc<2||argc>3)throw std::invalid_argument("benchmark output_directory [--require-resource-bound]");
 const bool require=argc==3&&std::string(argv[2])=="--require-resource-bound";
 const std::filesystem::path dir(argv[1]);std::filesystem::create_directories(dir);
 std::ofstream perf(dir/"performance.csv"),summary(dir/"summary.csv"),matrix(dir/"matrix.csv"),nodes(dir/"nodes.csv"),cells(dir/"cells.csv"),edges(dir/"edges.csv"),solutions(dir/"solutions.csv");
 for(auto*p:{&perf,&summary,&matrix,&nodes,&cells,&edges,&solutions})*p<<std::setprecision(17);
 perf<<"case,n,repetition,cells,edges,free_edges,nnz,peak_new_bytes,largest_new_bytes,allocation_requests,assemble_seconds\n";
 summary<<"case,n,cells,edges,free_edges,nnz,solve_iterations,solve_residual,max_real_block_value\n";
 matrix<<"case,n,kind,row,column,value\n";
 nodes<<"n,id,x,y,z\n";cells<<"case,n,id,n0,n1,n2,n3,eps_re,eps_im,mu_re,Fx_re,Fx_im,Fy_re,Fy_im,Fz_re,Fz_im\n";
 edges<<"case,n,id,n0,n1,reduced\n";solutions<<"case,n,id,field_re,field_im,load_re,load_im\n";
 bool limit_ok=true;
 for(int n:{2,4,8}){
  auto mesh=make_box_mesh_3d(0,1.,0,.8,0,.6,n,n,n);
  if(n<=4)for(size_t j=0;j<mesh.mesh.nodes.size();++j){auto p=mesh.mesh.nodes[j];nodes<<n<<','<<j<<','<<p.x<<','<<p.y<<','<<p.z<<'\n';}
  std::array<Scenario,5> scenarios{{{"natural_lossy",0,true,false},{"full_pec_lossy",1,true,false},{"selective_lossy",2,true,false},{"natural_lossless",0,false,false},{"cavity",1,false,true}}};
  for(const auto&s:scenarios){
   std::vector<MaxwellCellMaterial3D> materials;std::vector<ComplexVector3D> sources;
   for(size_t j=0;j<mesh.mesh.elements.size();++j){
    auto eps=C(1.3+.2*(j%3),s.loss?.12+.07*(j%4):0.);
    double mu=1.+.1*(j%2);materials.push_back({eps,mu});
    ComplexVector3D f{{C(.2+.01*(j%5),.1),C(-.3,.02*(j%7)),C(.1,-.2)}};
    sources.push_back(f);
    if(n<=4){auto t=mesh.mesh.elements[j];cells<<s.name<<','<<n<<','<<j<<','<<t[0]<<','<<t[1]<<','<<t[2]<<','<<t[3]<<','<<eps.real()<<','<<eps.imag()<<','<<mu;for(auto z:f)cells<<','<<z.real()<<','<<z.imag();cells<<'\n';}
   }
   std::vector<BoundaryFace3D> selective;
   if(s.bc==2)for(auto f:mesh.boundary_faces){
    if(std::all_of(f.begin(),f.end(),[&](auto i){return mesh.mesh.nodes[i].x==0;}))selective.push_back(f);
   }
   for(int repetition=0;repetition<3;++repetition){
    if(s.cavity){
     auto begin=std::chrono::steady_clock::now();alloc::start();
     const auto sys=assemble_maxwell_cavity_3d(mesh.mesh,materials);
     auto stats=alloc::stop();double secs=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
     size_t nnz=sys.stiffness.non_zeros()+sys.mass.non_zeros();
     perf<<s.name<<','<<n<<','<<repetition<<','<<mesh.mesh.elements.size()<<','<<sys.edges.size()<<','<<sys.free_edges.size()<<','<<nnz<<','<<stats.peak<<','<<stats.largest<<','<<stats.requests<<','<<secs<<'\n';
     if(n==8&&stats.largest>std::max(std::size_t(1<<20),nnz*12))limit_ok=false;
     if(repetition==0&&n<=4){
      std::vector<long> map(sys.edges.size(),-1);for(size_t j=0;j<sys.free_edges.size();++j)map[sys.free_edges[j]]=long(j);
      for(size_t j=0;j<sys.edges.size();++j)edges<<s.name<<','<<n<<','<<j<<','<<sys.edges[j][0]<<','<<sys.edges[j][1]<<','<<map[j]<<'\n';
      double mx=0.;sys.stiffness.for_each_nonzero([&](auto i,auto j,double v){matrix<<s.name<<','<<n<<",K,"<<i<<','<<j<<','<<v<<'\n';mx=std::max(mx,std::abs(v));});
      sys.mass.for_each_nonzero([&](auto i,auto j,double v){matrix<<s.name<<','<<n<<",M,"<<i<<','<<j<<','<<v<<'\n';mx=std::max(mx,std::abs(v));});
      summary<<s.name<<','<<n<<','<<mesh.mesh.elements.size()<<','<<sys.edges.size()<<','<<sys.free_edges.size()<<','<<nnz<<",0,0,"<<mx<<'\n';
     }
    }else{
     auto begin=std::chrono::steady_clock::now();alloc::start();
     const auto sys=s.bc==2?assemble_maxwell_3d_selective_pec(mesh.mesh,materials,k0,selective):assemble_maxwell_3d(mesh.mesh,materials,k0,s.bc==1);
     auto stats=alloc::stop();double secs=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
     auto nnz=sys.real_block.non_zeros();
     perf<<s.name<<','<<n<<','<<repetition<<','<<mesh.mesh.elements.size()<<','<<sys.edges.size()<<','<<sys.free_edges.size()<<','<<nnz<<','<<stats.peak<<','<<stats.largest<<','<<stats.requests<<','<<secs<<'\n';
     if(n==8&&stats.largest>std::max(std::size_t(1<<20),nnz*12))limit_ok=false;
     if(repetition==0&&n<=4){
      std::vector<long> map(sys.edges.size(),-1);for(size_t j=0;j<sys.free_edges.size();++j)map[sys.free_edges[j]]=long(j);
      for(size_t j=0;j<sys.edges.size();++j)edges<<s.name<<','<<n<<','<<j<<','<<sys.edges[j][0]<<','<<sys.edges[j][1]<<','<<map[j]<<'\n';
      double mx=0.;sys.real_block.for_each_nonzero([&](auto i,auto j,double v){matrix<<s.name<<','<<n<<",A,"<<i<<','<<j<<','<<v<<'\n';mx=std::max(mx,std::abs(v));});
      // Solve bounded small matrices only; larger mesh runs benchmark assembly.
      auto load=assemble_maxwell_cell_load_3d(mesh.mesh,sources,sys);
      toxal::linalg::GmresOptions opt;opt.restart=std::min(sys.real_block.rows(),size_t(250));
      opt.solver.max_iterations=6000;opt.solver.relative_tolerance=1e-10;opt.solver.absolute_tolerance=1e-12;
      auto result=solve_maxwell_3d(sys,load,opt);
      if(!result.diagnostics.converged)throw std::runtime_error("GMRES did not converge for "+s.name);
      for(size_t j=0;j<sys.edges.size();++j){auto v=result.edge_field[j],f=load[j];solutions<<s.name<<','<<n<<','<<j<<','<<v.real()<<','<<v.imag()<<','<<f.real()<<','<<f.imag()<<'\n';}
      summary<<s.name<<','<<n<<','<<mesh.mesh.elements.size()<<','<<sys.edges.size()<<','<<sys.free_edges.size()<<','<<nnz<<','<<result.diagnostics.iterations<<','<<result.diagnostics.residual_norm<<','<<mx<<'\n';
     }
    }
   }
   std::cout<<s.name<<" n="<<n<<" complete\n"<<std::flush;
  }
 }
 std::cout<<"large-assembly allocation regression bound "<<(limit_ok?"PASS":"FAIL")<<'\n';
 return require&&!limit_ok?1:0;
}
