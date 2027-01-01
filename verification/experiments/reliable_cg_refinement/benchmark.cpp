#include "toxal/linalg/reliable_cg_refinement.hpp"
#include "alloc_tracker.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <cmath>
using namespace toxal::linalg;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string dir=argv[1];
 auto csv=[&](auto n,auto h){std::ofstream f(dir+"/"+n);f<<std::setprecision(17)<<h<<"\n";return f;};
 auto ma=csv("matrix.csv","id,i,j,a");auto in=csv("inputs.csv","id,i,b,x0");
 auto so=csv("solutions.csv","id,method,i,x,exact_residual");
 auto su=csv("summary.csv","id,n,kind,method,converged,status,iterations,target,reported_initial,reported_final,exact_final,exact_evaluations,outer_steps");
 auto st=csv("steps.csv","id,step,inner_iterations,inner_converged,accepted,previous,after,alpha,trials");
 auto co=csv("cost.csv","id,method,us,peak");
 std::size_t id=0;
 auto run=[&](const CsrMatrix&A,std::vector<double>b,std::vector<double>x0,int kind,RefinedCgOptions opt){
  std::size_t n=A.rows();A.for_each_nonzero([&](auto i,auto j,double v){ma<<id<<','<<i<<','<<j<<','<<v<<"\n";});
  for(std::size_t i=0;i<n;++i)in<<id<<','<<i<<','<<b[i]<<','<<x0[i]<<"\n";
  SolverOptions o{opt.maximum_inner_iterations*opt.maximum_outer_iterations,opt.relative_tolerance,opt.absolute_tolerance,opt.preconditioner};
  for(int method=0;method<2;++method){
   std::vector<double>x;std::vector<RefinedCgStep> step_records;bool converged=false;int status=-1;std::size_t it=0,outer=0,eval=0;double initial=0,fin=0,target=0;
   alloc::start();auto start=std::chrono::steady_clock::now();
   if(method==0){
    auto r=solve_conjugate_gradient(A,b,o,x0);converged=r.converged;it=r.iterations;initial=r.initial_residual_norm;fin=r.residual_norm;
    target=std::max(o.absolute_tolerance,o.relative_tolerance*initial);x=std::move(r.solution);
   }else{
    auto r=solve_refined_conjugate_gradient(A,b,opt,x0);converged=r.converged;status=int(r.status);it=r.total_inner_iterations;initial=r.initial_exact_residual;fin=r.final_exact_residual;target=r.target;eval=r.residual_evaluations;outer=r.steps.size();
    step_records=std::move(r.steps);
    x=std::move(r.solution);
   }
   auto elapsed=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto memory=alloc::stop();
   for(std::size_t k=0;k<step_records.size();++k){auto s=step_records[k];st<<id<<','<<k<<','<<s.inner_iterations<<','<<s.inner_converged<<','<<s.accepted<<','<<s.previous_exact_residual<<','<<s.accepted_exact_residual<<','<<s.accepted_scale<<','<<s.trial_evaluations<<"\n";}
   auto e=exact_csr_residual(A,b,x);double norm=0;
   for(std::size_t i=0;i<n;++i){norm=std::hypot(norm,e[i]);so<<id<<','<<method<<','<<i<<','<<x[i]<<','<<e[i]<<"\n";}
   su<<id<<','<<n<<','<<kind<<','<<method<<','<<converged<<','<<status<<','<<it<<','<<target<<','<<initial<<','<<fin<<','<<norm<<','<<eval<<','<<outer<<"\n";
   co<<id<<','<<method<<','<<elapsed<<','<<memory.peak<<"\n";
  }
  ++id;
 };
 RefinedCgOptions o;o.relative_tolerance=0;o.absolute_tolerance=1e-20;o.preconditioner=PreconditionerType::None;
 run(CsrMatrix::from_triplets(1,1,{{0,0,3}}),{1},{1./3},0,o);
 const double d=0x1p52,q=d-1;o.absolute_tolerance=1e-15;
 run(CsrMatrix::from_triplets(2,2,{{0,0,d},{0,1,q},{1,0,q},{1,1,d}}),{d,q},{1.25,-.25},1,o);
 for(std::size_t n:{16u,64u,256u})for(int kind=0;kind<3;++kind){
  std::vector<double> edge(n+1),b(n),x(n);
  for(std::size_t i=0;i<=n;++i)edge[i]=kind==0?1.:kind==1?std::pow(10.,i%2?2:-2):std::pow(10.,(i%3==0?4:i%3==1?0:-4));
  std::vector<Triplet> t;
  for(std::size_t i=0;i<n;++i){
   t.push_back({i,i,edge[i]+edge[i+1]});if(i+1<n){t.push_back({i,i+1,-edge[i+1]});t.push_back({i+1,i,-edge[i+1]});}
   b[i]=.1+std::sin(.2*(i+1));
  }
  o=RefinedCgOptions{};o.maximum_inner_iterations=300;o.maximum_outer_iterations=6;o.relative_tolerance=1e-12;o.absolute_tolerance=1e-14;
  run(CsrMatrix::from_triplets(n,n,t),b,x,2+kind,o);
 }
 for(std::size_t n:{6u,10u,12u}){
  std::vector<Triplet> t;std::vector<double>b(n),x(n);
  for(std::size_t i=0;i<n;++i){for(std::size_t j=0;j<n;++j)t.push_back({i,j,1./(i+j+1)});b[i]=std::sin(.5*(i+1));}
  o=RefinedCgOptions{};o.maximum_inner_iterations=300;o.maximum_outer_iterations=5;o.relative_tolerance=1e-13;o.absolute_tolerance=1e-15;
  run(CsrMatrix::from_triplets(n,n,t),b,x,5,o);
 }
 // Extreme-scale positive diagonal, actual binary64 values. Each row's
 // exact defect can be checked independently without solving a huge system.
 for(double scale:{1e-200,1e200}){
  std::vector<Triplet> t{{0,0,3*scale},{1,1,7*scale},{2,2,11*scale}};
  std::vector<double>b{scale,2*scale,3*scale},x{1./3,2./7,3./11};
  o=RefinedCgOptions{};o.relative_tolerance=0;o.absolute_tolerance=std::abs(scale)*1e-20;
  o.preconditioner=PreconditionerType::None;
  run(CsrMatrix::from_triplets(3,3,t),b,x,6,o);
 }
 std::cout<<id<<" SPD problems, "<<id*2<<" native direct/refined outer solves\n";
}
