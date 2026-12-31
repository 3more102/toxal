#include "toxal/linalg/additive_schwarz.hpp"
#include "alloc_tracker.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>
#include <cmath>
#include <numbers>
#include <array>
#include <numeric>
using namespace toxal::linalg;
template<class T>auto stream(const std::filesystem::path&p,T h){std::ofstream f(p);f<<h<<"\n"<<std::setprecision(17);return f;}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 auto summary=stream(dir/"summary.csv","id,n,mode,method,nodes,nnz,iterations,residual,converged,overlap,workers,blocks,factor_entries,applications");
 auto nodes=stream(dir/"nodes.csv","id,node,x,y,label,b,exact,cg,ic0,s0w1,s1w1,s1w4,s1w8,s2w4");
 auto matrix=stream(dir/"matrix.csv","id,row,col,value");
 auto costs=stream(dir/"cost.csv","id,method,us,peak,requests");
 auto blocks=stream(dir/"blocks.csv","id,method,block,core,expanded");
 const auto pi=std::numbers::pi;
 for(std::size_t n:{16,32,64})for(int mode:{0,1}){
  std::size_t N=n*n;auto id=std::to_string(n)+"_"+std::to_string(mode);
  std::vector<double>diag(N),exact(N),xx(N),yy(N),rhs(N);
  std::vector<std::size_t> labels(N);std::vector<Triplet>a;
  const auto link=[&](std::size_t i,std::size_t j,double w){a.push_back({i,j,-w});a.push_back({j,i,-w});diag[i]+=w;diag[j]+=w;};
  const double h=1./(n+1);
  for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j){
   auto k=i*n+j;xx[k]=(j+1)*h;yy[k]=(i+1)*h;labels[k]=(i/8)*(n/8)+j/8;
   double m0=std::sin(pi*xx[k])*std::sin(pi*yy[k]),m1=.1*std::sin(3*pi*xx[k])*std::sin(2*pi*yy[k]);
   exact[k]=m0+m1;rhs[k]=pi*pi*h*h*(2*m0+13*m1);
   if(j+1<n)link(k,k+1,mode?1.+(i/4+j/4)%8:1.);
   if(i+1<n)link(k,k+n,mode?1.+(i/4+j/4+3)%8:1.);
   diag[k]+=double((i==0)+(i+1==n)+(j==0)+(j+1==n));
  }
  for(std::size_t k=0;k<N;++k)a.push_back({k,k,diag[k]});
  auto A=CsrMatrix::from_triplets(N,N,a);if(mode)rhs=A.multiply(exact);
  A.for_each_nonzero([&](auto i,auto j,auto v){matrix<<id<<","<<i<<","<<j<<","<<v<<"\n";});
  SolverOptions opts{6000,1e-10,1e-13,PreconditionerType::None};
  const std::array<const char*,7> names{"cg","ic0","s0w1","s1w1","s1w4","s1w8","s2w4"};
  std::array<std::vector<double>,7> values;
  for(int method=0;method<7;++method){
   std::size_t overlap=method==2?0:method==6?2:1;
   std::size_t workers=method<=3?1:method==5?8:4;
   opts.preconditioner=method==1?PreconditionerType::IncompleteCholesky0:PreconditionerType::None;
   alloc::start();auto begin=std::chrono::steady_clock::now();
   SolverResult r;AdditiveSchwarzDiagnostics d;
   if(method<2)r=solve_conjugate_gradient(A,rhs,opts);
   else{auto s=solve_additive_schwarz_cg(A,rhs,labels,opts,{overlap,256,workers});r=std::move(s.solver);d=std::move(s.diagnostics);}
   auto us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-begin).count();auto m=alloc::stop();
   summary<<id<<","<<n<<","<<mode<<","<<names[method]<<","<<N<<","<<A.non_zeros()<<","<<r.iterations<<","<<r.residual_norm<<","<<r.converged<<","<<(method<2?0:overlap)<<","<<d.workers_used<<","<<d.core_sizes.size()<<","<<d.local_factor_entries<<","<<d.inverse_applications<<"\n";
   costs<<id<<","<<names[method]<<","<<us<<","<<m.peak<<","<<m.requests<<"\n";
   if(!r.converged)throw std::runtime_error(std::string(names[method])+" failed: "+r.message);
   for(std::size_t k=0;k<d.core_sizes.size();++k)blocks<<id<<","<<names[method]<<","<<k<<","<<d.core_sizes[k]<<","<<d.expanded_sizes[k]<<"\n";
   values[method]=r.solution;
  }
  if(values[3]!=values[4]||values[3]!=values[5])throw std::runtime_error("serial parallel mismatch");
  for(std::size_t k=0;k<N;++k){nodes<<id<<","<<k<<","<<xx[k]<<","<<yy[k]<<","<<labels[k]<<","<<rhs[k]<<","<<exact[k];for(auto& r:values)nodes<<","<<r[k];nodes<<"\n";}
 }
 // All 36 independent unit-vector columns of a small overlapping inverse.
 auto inv=stream(dir/"inverse.csv","i,j,one,four");
 auto labels=std::vector<std::size_t>(36);std::vector<Triplet>a;
 for(std::size_t i=0;i<6;++i)for(std::size_t j=0;j<6;++j){auto k=i*6+j;labels[k]=(i/3)*2+j/3;a.push_back({k,k,4});if(i)a.push_back({k,k-6,-1});if(i<5)a.push_back({k,k+6,-1});if(j)a.push_back({k,k-1,-1});if(j<5)a.push_back({k,k+1,-1});}
 const auto A=CsrMatrix::from_triplets(36,36,a);
 for(std::size_t j=0;j<36;++j){std::vector<double>b(36);b[j]=1;auto x=apply_additive_schwarz(A,b,labels,{1,64,1});auto y=apply_additive_schwarz(A,b,labels,{1,64,4});if(x!=y)throw std::runtime_error("inverse action differs");for(std::size_t i=0;i<36;++i)inv<<i<<","<<j<<","<<x[i]<<","<<y[i]<<"\n";}
 std::cout<<"42 native CG-family solves; 72 standalone inverse actions\n";
}
