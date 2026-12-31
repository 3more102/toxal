#include "toxal/fem/coupled_scalar_diffusion_1d.hpp"
#include "alloc_tracker.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <iostream>
using namespace toxal;using namespace toxal::fem;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string dir=argv[1];
 auto csv=[&](auto n,auto h){std::ofstream f(dir+"/"+n);f<<std::setprecision(17)<<h<<"\n";return f;};
 auto ed=csv("edges.csv","n,case,i,u,v");
 auto rh=csv("rhs.csv","n,case,i,g,u,v");
 auto mat=csv("matrix.csv","n,case,i,j,a");
 auto sol=csv("solutions.csv","n,case,method,i,x");
 auto inv=csv("inverse.csv","n,case,method,i,z");
 auto su=csv("summary.csv","n,case,method,converged,iterations,initial_residual,original_residual,reported_residual,coefficients,applications");
 auto co=csv("cost.csv","n,case,method,us,peak");
 for(std::size_t n:{16u,64u,256u})for(int c=0;c<6;++c){
  CoupledScalarDiffusion1D p;
  p.u_edge.resize(n+1);p.v_edge.resize(n+1);p.exchange.resize(n);
  for(std::size_t i=0;i<=n;++i){
   double u=1+(i%7)/7.0,v=u;
   if(c==3)v*=100;
   if(c==4){u*=i<n/2?1:1000;v*=i<n/2?1000:1;}
   if(c==5)v*=1+(i%11)*.5;
   p.u_edge[i]=u;p.v_edge[i]=v;ed<<n<<','<<c<<','<<i<<','<<u<<','<<v<<"\n";
  }
  std::vector<double>b(2*n);
  for(std::size_t i=0;i<n;++i){
   double g=c==0?0:c==1?1:c==2?10000:c==3?100:c==4?1000:10000;
   p.exchange[i]=g*(1+(i%5)/5.0);
   b[2*i]=std::sin(.13*(i+1))+0.5;b[2*i+1]=std::cos(.21*(i+1))+0.2;
   rh<<n<<','<<c<<','<<i<<','<<p.exchange[i]<<','<<b[2*i]<<','<<b[2*i+1]<<"\n";
  }
  auto a=assemble_coupled_scalar_diffusion_1d(p);
  a.for_each_nonzero([&](auto i,auto j,double x){mat<<n<<','<<c<<','<<i<<','<<j<<','<<x<<"\n";});
  linalg::SolverOptions o;o.max_iterations=4000;o.relative_tolerance=1e-7;o.absolute_tolerance=1e-12;
  for(int method=0;method<4;++method){
   linalg::SolverResult r;std::size_t coeff=0,apps=0;double true_res=0;
   auto start=std::chrono::steady_clock::now();alloc::start();
   if(method<2){
    o.preconditioner=method==0?linalg::PreconditionerType::Jacobi:linalg::PreconditionerType::IncompleteCholesky0;
    r=linalg::solve_conjugate_gradient(a,b,o);auto ax=a.multiply(r.solution);
    for(std::size_t i=0;i<b.size();++i)true_res=std::hypot(true_res,b[i]-ax[i]);
   }else{
    o.preconditioner=linalg::PreconditionerType::None;
    auto result=solve_coupled_scalar_block_cg_1d(p,b,method==2?CoupledScalarBlockBasis::Fields:CoupledScalarBlockBasis::SumDifference,o);
    true_res=result.original_residual_norm;coeff=result.factor_coefficients;apps=result.inverse_applications;r=std::move(result.solver);
   }
   auto elapsed=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto mem=alloc::stop();
   co<<n<<','<<c<<','<<method<<','<<elapsed<<','<<mem.peak<<"\n";
   su<<n<<','<<c<<','<<method<<','<<r.converged<<','<<r.iterations<<','<<r.initial_residual_norm<<','<<true_res<<','<<r.residual_norm<<','<<coeff<<','<<apps<<"\n";
   for(std::size_t i=0;i<b.size();++i)sol<<n<<','<<c<<','<<method<<','<<i<<','<<r.solution[i]<<"\n";
   if(method>=2){
    auto z=apply_coupled_scalar_block_inverse_1d(p,b,method==2?CoupledScalarBlockBasis::Fields:CoupledScalarBlockBasis::SumDifference);
    for(std::size_t i=0;i<z.size();++i)inv<<n<<','<<c<<','<<method<<','<<i<<','<<z[i]<<"\n";
   }
   // Result r and tracked allocations destroyed at loop boundary.
  }
 }
 std::cout<<"18 assembled operators, 72 actual native CG solves, 36 block inverse actions\n";
}
