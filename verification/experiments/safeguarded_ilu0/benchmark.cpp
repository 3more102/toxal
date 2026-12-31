#include "toxal/linalg/incomplete_lu.hpp"
#include "toxal/linalg/gmres.hpp"
#include "toxal/linalg/bicgstab.hpp"
#include "alloc_tracker.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>
#include <array>
#include <cmath>
#include <numbers>
using namespace toxal::linalg;
template<class T>auto stream(const std::filesystem::path&p,T h){std::ofstream f(p);f<<h<<"\n"<<std::setprecision(17);return f;}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 auto summary=stream(dir/"summary.csv","id,n,mode,solver,preconditioner,nodes,nnz,iterations,residual,converged,pivots,factor_nnz,minpivot,maxmult");
 auto matrix=stream(dir/"matrix.csv","id,row,col,value");
 auto nodes=stream(dir/"nodes.csv","id,node,x,y,b,exact,gm_jacobi,gm_ilu,bi_jacobi,bi_ilu,ilu_action");
 auto costs=stream(dir/"cost.csv","id,solver,preconditioner,us,peak,requests");
 for(unsigned n:{16,32,64})for(int mode:{0,1,2}){
  auto id=std::to_string(n)+"_"+std::to_string(mode);std::size_t N=std::size_t(n)*n;
  std::vector<Triplet>a;std::vector<double>diag(N),x(N),xx(N),yy(N),apply_rhs(N);
  auto beta=mode==0?.5:(mode==1?4.:12.);
  // Nonsymmetric first-order upwind convection-diffusion graph with
  // zero boundary values, synthetic unit grid and positive diffusion.
  for(unsigned i=0;i<n;++i)for(unsigned j=0;j<n;++j){
   auto k=std::size_t(i)*n+j;xx[k]=double(j+1)/(n+1);yy[k]=double(i+1)/(n+1);
   x[k]=std::sin(std::numbers::pi*xx[k])*std::sin(std::numbers::pi*yy[k])+
        .1*std::sin(7*xx[k]+3*yy[k]);apply_rhs[k]=std::cos(double(k)*.07);
   auto d=[&](unsigned u,unsigned v,bool vertical){return mode!=2?1.:double(1+(u/4+v/4+(vertical?3:0))%12);};
   double west=d(i,j?j-1:j,false),east=d(i,j,false),south=d(i?i-1:i,j,true),north=d(i,j,true);
   diag[k]=west+east+south+north+beta+beta*.3;
   if(j)a.push_back({k,k-1,-(west+beta)});
   if(j+1<n)a.push_back({k,k+1,-east});
   if(i)a.push_back({k,k-n,-(south+beta*.3)});
   if(i+1<n)a.push_back({k,k+n,-north});
   a.push_back({k,k,diag[k]});
  }
  auto A=CsrMatrix::from_triplets(N,N,a);
  auto b=A.multiply(x);IncompleteLu0 f(A);auto z=f.solve(apply_rhs);
  A.for_each_nonzero([&](auto i,auto j,auto v){matrix<<id<<","<<i<<","<<j<<","<<v<<"\n";});
  std::array<std::vector<double>,4> results;
  for(int method=0;method<4;++method){
   bool gm=method<2,ilu=method%2;
   SolverOptions o{3000,1e-10,1e-13,ilu?PreconditionerType::IncompleteLu0:PreconditionerType::Jacobi};
   alloc::start();auto start=std::chrono::steady_clock::now();
   auto r=gm?solve_gmres(A,b,{o,30}):solve_bicgstab(A,b,o);
   auto us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto mem=alloc::stop();
   summary<<id<<","<<n<<","<<mode<<","<<(gm?"gmres":"bicgstab")<<","<<(ilu?"ilu0":"jacobi")<<","<<N<<","<<A.non_zeros()<<","<<r.iterations<<","<<r.residual_norm<<","<<r.converged<<","<<r.ilu0_modified_pivots<<","<<r.ilu0_stored_nonzeros<<","<<r.ilu0_minimum_relative_pivot<<","<<r.ilu0_maximum_multiplier<<"\n";
   costs<<id<<","<<(gm?"gmres":"bicgstab")<<","<<(ilu?"ilu0":"jacobi")<<","<<us<<","<<mem.peak<<","<<mem.requests<<"\n";
   results[method]=r.solution;
  }
  for(std::size_t i=0;i<N;++i){nodes<<id<<","<<i<<","<<xx[i]<<","<<yy[i]<<","<<b[i]<<","<<x[i];for(auto& r:results)nodes<<","<<r[i];nodes<<","<<z[i]<<"\n";}
 }
 // Deliberately difficult nonsymmetric two-by-two zero/tiny pivot cases.
 auto guards=stream(dir/"guards.csv","id,a00,method,iterations,residual,converged,modified,minpivot,maxmult,x0,x1");
 for(int caseid=0;caseid<3;++caseid){
  double z=caseid==0?0.:(caseid==1?1e-12:-1e-12);
  auto A=CsrMatrix::from_triplets(2,2,{{0,0,z},{0,1,1},{1,0,1},{1,1,2}});
  auto b=A.multiply(std::vector<double>{2,3});
  for(bool gm:{true,false}){
   SolverOptions o{200,1e-9,1e-12,PreconditionerType::SafeguardedIncompleteLu0};
   auto r=gm?solve_gmres(A,b,{o,2}):solve_bicgstab(A,b,o);
   guards<<caseid<<","<<z<<","<<(gm?"gmres":"bicgstab")<<","<<r.iterations<<","<<r.residual_norm<<","<<r.converged<<","<<r.ilu0_modified_pivots<<","<<r.ilu0_minimum_relative_pivot<<","<<r.ilu0_maximum_multiplier<<","<<r.solution[0]<<","<<r.solution[1]<<"\n";
  }
 }
 std::cout<<"36 native nonsymmetric Krylov solves +6 guarded pivot solves\n";
}
