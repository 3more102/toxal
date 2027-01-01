#include "toxal/linalg/csr_goal_adaptive.hpp"
#include "toxal/linalg/conjugate_gradient.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
using namespace toxal::linalg;
namespace {
void describe(std::ofstream& f,int id,const char* mode,std::size_t iter,const GoalCertificate& g){
 f<<id<<','<<mode<<','<<iter<<','<<int(g.status)<<','<<g.lower<<','<<g.upper<<'\n';
}
}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path d=argv[1];std::filesystem::create_directories(d);
 std::ofstream mf(d/"matrix.csv"),vf(d/"vectors.csv"),sf(d/"summary.csv"),tf(d/"steps.csv"),cf(d/"controls.csv");
 mf<<std::setprecision(17)<<"case,i,j,value\n";
 vf<<std::setprecision(17)<<"case,i,b,c,w,x_final,z_final\n";
 sf<<std::setprecision(17)<<"case,n,kind,budget,inner_cap,round_cap,backtracks,tolerance,status,available,lower,upper,width,iterations,cert_evals,initial_lo,initial_hi,last_lo,last_hi\n";
 tf<<std::setprecision(17)<<"case,round,primal_attempted,dual_attempted,primal_usable,dual_usable,primal_iterations,dual_iterations,evals,choice,scale,previous_width,width,lower,upper\n";
 cf<<std::setprecision(17)<<"case,mode,iterations,status,lower,upper\n";
 std::mt19937 rng(64004);int id=0;
 for(int n:{4,8,16,32})for(int kind=0;kind<4;++kind){
  std::vector<double>w(n,1),diag(n,0),p(n),q(n),b(n),c(n),zero(n,0);
  if(kind==1||kind==2)for(int i=0;i<n;++i)w[i]=std::ldexp(1.,(i%7)-3);
  std::vector<Triplet>e;
  for(int i=0;i+1<n;++i){
    double v=1.+double(rng()%8);if(kind==3&&i%2)v=-v;
    diag[i]+=std::abs(v);diag[i+1]+=std::abs(v);
    double f=v/(w[i]*w[i+1]);e.push_back({std::size_t(i),std::size_t(i+1),f});e.push_back({std::size_t(i+1),std::size_t(i),f});
  }
  for(int i=0;i<n;++i){e.push_back({std::size_t(i),std::size_t(i),(diag[i]+(kind==2?.03125:1.))/(w[i]*w[i])});p[i]=(int(rng()%17)-8)/8.;q[i]=(int(rng()%17)-8)/8.;}
  auto A=CsrMatrix::from_triplets(n,n,e);b=A.multiply(p);c=A.multiply(q);
  if(kind==2){std::fill(c.begin(),c.end(),0);c[n/2]=1;}
  for(int budget:{2,6,20,80}){
    AdaptiveGoalOptions opt;opt.maximum_inner_iterations=budget==80?8:2;opt.total_iteration_budget=budget;
    opt.maximum_rounds=12;opt.maximum_backtracks=2;opt.absolute_width_tolerance=1e-7;
    auto r=solve_adaptive_csr_goal(A,b,c,opt,w);
    auto initial=certify_csr_goal(A,b,c,zero,zero,w);
    A.for_each_nonzero([&](std::size_t i,std::size_t j,double v){mf<<id<<','<<i<<','<<j<<','<<v<<'\n';});
    for(int i=0;i<n;++i)vf<<id<<','<<i<<','<<b[i]<<','<<c[i]<<','<<w[i]<<','<<r.primal[i]<<','<<r.dual[i]<<'\n';
    sf<<id<<','<<n<<','<<kind<<','<<budget<<','<<opt.maximum_inner_iterations<<','<<opt.maximum_rounds<<','<<opt.maximum_backtracks<<','<<opt.absolute_width_tolerance<<','<<int(r.status)<<','<<r.enclosure_available<<','<<r.lower<<','<<r.upper<<','<<r.width_upper<<','<<r.inner_iterations<<','<<r.certificate_evaluations<<','<<initial.lower<<','<<initial.upper<<','<<r.last_certificate.lower<<','<<r.last_certificate.upper<<'\n';
    for(std::size_t i=0;i<r.steps.size();++i){const auto&s=r.steps[i];tf<<id<<','<<i<<','<<s.primal_attempted<<','<<s.dual_attempted<<','<<s.primal_usable<<','<<s.dual_usable<<','<<s.primal_iterations<<','<<s.dual_iterations<<','<<s.candidate_evaluations<<','<<int(s.accepted)<<','<<s.accepted_scale<<','<<s.previous_width_upper<<','<<s.width_upper<<','<<s.lower<<','<<s.upper<<'\n';}
    // Actual same-budget CG controls; they may converge earlier. Do not
    // count these separately executed baseline solves as adaptive work.
    SolverOptions p_opt{std::max(std::size_t(1),r.inner_iterations),1e-6,0,PreconditionerType::Jacobi};
    auto px=solve_conjugate_gradient(A,b,p_opt);
    describe(cf,id,"primal_only",px.iterations,certify_csr_goal(A,b,c,px.solution,zero,w));
    std::size_t half=std::max(std::size_t(1),r.inner_iterations/2);
    SolverOptions two{half,1e-6,0,PreconditionerType::Jacobi};
    auto pp=solve_conjugate_gradient(A,b,two),dd=solve_conjugate_gradient(A,c,two);
    describe(cf,id,"balanced",pp.iterations+dd.iterations,certify_csr_goal(A,b,c,pp.solution,dd.solution,w));
    ++id;
  }
 }
 std::cout<<id<<" native adaptive goal cases\n";
}
