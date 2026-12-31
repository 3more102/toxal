#include "toxal/linalg/algebraic_multigrid.hpp"
#include "alloc_tracker.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>
#include <cmath>
#include <numbers>
#include <random>
#include <algorithm>
#include <numeric>
using namespace toxal::linalg;
template<class T>auto stream(const std::filesystem::path&p,T h){std::ofstream f(p);f<<h<<"\n"<<std::setprecision(17);return f;}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 auto summary=stream(dir/"summary.csv","id,n,mode,method,nodes,nnz,iterations,residual,converged,levels,coarse,operator_nnz,applications");
 auto nodes=stream(dir/"nodes.csv","id,node,x,y,b,exact,none,ic0,amg");
 auto edges=stream(dir/"matrix.csv","id,row,col,value");
 auto levels=stream(dir/"levels.csv","id,level,n,nnz");
 auto cost=stream(dir/"cost.csv","id,method,us,peak,requests");
 const auto pi=std::numbers::pi;
 for(std::size_t n:{16,32,64,128})for(int mode:{0,1}){
  std::size_t N=n*n;
  auto id=std::to_string(n)+"_"+std::to_string(mode);
  std::vector<std::size_t> p(N);std::iota(p.begin(),p.end(),0);
  if(mode){std::mt19937 rng(20261231);std::shuffle(p.begin(),p.end(),rng);}
  std::vector<Triplet> a;
  std::vector<double> diag(N,0),exact(N),xx(N),yy(N),rhs(N);
  const auto link=[&](std::size_t a0,std::size_t b0,double w){
    auto i=p[a0],j=p[b0];a.push_back({i,j,-w});a.push_back({j,i,-w});diag[i]+=w;diag[j]+=w;
  };
  const double h=1.0/(double(n)+1);
  for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j){
    auto k=i*n+j,q=p[k];
    xx[q]=(double(j)+1)*h;yy[q]=(double(i)+1)*h;
    exact[q]=std::sin(pi*xx[q])*std::sin(pi*yy[q]);
    if(j+1<n)link(k,k+1,mode?double(1+(i/4+j/4)%8):1.);
    if(i+1<n)link(k,k+n,mode?double(1+(i/4+j/4+3)%8):1.);
    // Exterior ground is represented by additional diagonal conductance.
    diag[q]+=double((i==0)+(i+1==n)+(j==0)+(j+1==n));
  }
  for(std::size_t q=0;q<N;++q)a.push_back({q,q,diag[q]});
  auto A=CsrMatrix::from_triplets(N,N,a);
  if(mode)rhs=A.multiply(exact);
  else for(std::size_t q=0;q<N;++q)rhs[q]=2*pi*pi*h*h*exact[q];
  auto write=[&](const char* m,const SolverResult& r,std::size_t nl,std::size_t coarse,std::size_t nnz,std::size_t apps,double us,alloc::Stats allocs){
    summary<<id<<","<<n<<","<<mode<<","<<m<<","<<N<<","<<A.non_zeros()<<","<<r.iterations<<","<<r.residual_norm<<","<<r.converged<<","<<nl<<","<<coarse<<","<<nnz<<","<<apps<<"\n";
    cost<<id<<","<<m<<","<<us<<","<<allocs.peak<<","<<allocs.requests<<"\n";
    if(!r.converged)throw std::runtime_error(std::string(m)+" nonconverged "+r.message);
  };
  SolverOptions o{6000,1e-10,1e-13,PreconditionerType::None};
  std::vector<double> none,ic0,amg;
  {
   alloc::start();auto start=std::chrono::steady_clock::now();
   auto r=solve_conjugate_gradient(A,rhs,o);
   auto us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto s=alloc::stop();write("cg",r,0,0,0,0,us,s);none=r.solution;
  }
  {
   o.preconditioner=PreconditionerType::IncompleteCholesky0;
   alloc::start();auto start=std::chrono::steady_clock::now();
   auto r=solve_conjugate_gradient(A,rhs,o);
   auto us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto s=alloc::stop();write("ic0",r,0,0,0,0,us,s);ic0=r.solution;
  }
  {
   o.preconditioner=PreconditionerType::None;
   alloc::start();auto start=std::chrono::steady_clock::now();
   auto r=solve_algebraic_multigrid_cg(A,rhs,o);
   auto us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto s=alloc::stop();write("amg",r.solver,r.level_sizes.size(),r.level_sizes.back(),std::accumulate(r.level_nonzeros.begin(),r.level_nonzeros.end(),std::size_t(0)),r.inverse_applications,us,s);amg=r.solver.solution;
   for(std::size_t l=0;l<r.level_sizes.size();++l)levels<<id<<","<<l<<","<<r.level_sizes[l]<<","<<r.level_nonzeros[l]<<"\n";
  }
  for(std::size_t q=0;q<N;++q)nodes<<id<<","<<q<<","<<xx[q]<<","<<yy[q]<<","<<rhs[q]<<","<<exact[q]<<","<<none[q]<<","<<ic0[q]<<","<<amg[q]<<"\n";
  A.for_each_nonzero([&](auto i,auto j,auto v){edges<<id<<","<<i<<","<<j<<","<<v<<"\n";});
 }
 // Full inverse matrix for independent small-size SPD and symmetry check.
 auto inverse=stream(dir/"inverse.csv","i,j,value");
 std::vector<Triplet> edges0;
 for(std::size_t i=0;i<25;++i){edges0.push_back({i,i,4});if(i%5)edges0.push_back({i,i-1,-1});if(i%5<4)edges0.push_back({i,i+1,-1});if(i>=5)edges0.push_back({i,i-5,-1});if(i<20)edges0.push_back({i,i+5,-1});}
 auto A=CsrMatrix::from_triplets(25,25,edges0);
 for(std::size_t j=0;j<25;++j){std::vector<double>b(25);b[j]=1;auto x=apply_algebraic_multigrid(A,b);for(std::size_t i=0;i<25;++i)inverse<<i<<","<<j<<","<<x[i]<<"\n";}
 std::cout<<"24 native CG-family solves; 25 inverse action columns\n";
}
