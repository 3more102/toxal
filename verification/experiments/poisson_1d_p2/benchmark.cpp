#include "alloc_tracker.hpp"
#include "toxal/fem/poisson_1d.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <cmath>
using namespace toxal::fem;
using Clock=std::chrono::steady_clock;
template<class T>auto stream(const std::filesystem::path&p,T h){std::ofstream f(p);f<<h<<"\n"<<std::setprecision(17);return f;}
int main(int argc,char**argv){
 if(argc<2)return 2;const std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 auto summary=stream(dir/"summary.csv","id,case,elements,method,dofs,solved_dofs,iterations,converged,native_residual,full_residual");
 auto fields=stream(dir/"nodes.csv","id,node,x,u");
 auto costs=stream(dir/"cost.csv","id,repeat,us,peak,largest,requests");
 constexpr double L=.8,k=2.5;const double pi=std::acos(-1.);
 unsigned accepted=0,attempts=0;
 for(unsigned c=0;c<3;++c)for(unsigned n:{1,4,8,16,32,64})for(unsigned mode=0;mode<3;++mode){
 #ifdef P1_ONLY
 if(mode>0)continue;
 #endif
   Poisson1DProblem p;p.length=L;p.elements=n;p.conductivity=k;
   if(c==0){p.left_value=2;p.right_value=2.5;p.source=[](double){return 2*k/(L*L);};}
   else if(c==1){p.left_value=1;p.right_value=3;p.source=[](double x){double t=x/L;return -k/(L*L)*(2-12*t+12*t*t);};}
   else{p.left_value=.3;p.right_value=1;p.source=[pi](double x){return k*pi*pi/(L*L)*std::sin(pi*x/L);};}
   const std::string id=std::to_string(c)+"_"+std::to_string(n)+"_"+std::to_string(mode);
   toxal::linalg::SolverOptions o;o.max_iterations=20000;o.relative_tolerance=1e-12;o.absolute_tolerance=1e-12;o.preconditioner=toxal::linalg::PreconditionerType::Jacobi;
   for(unsigned t=0;t<3;++t){
     ++attempts;alloc::start();auto start=Clock::now();
     std::vector<double> coords,vals;toxal::linalg::SolverResult linear;bool good;double full;
     if(mode==0){auto r=solve_poisson_1d(p,o);coords=std::move(r.coordinates);vals=std::move(r.values);linear=std::move(r.linear_solver);good=linear.converged;full=linear.residual_norm;}
#ifndef P1_ONLY
     else{auto r=solve_poisson_1d_p2(p,mode==1?Poisson1DQuadraticSolve::Full:Poisson1DQuadraticSolve::Condensed,o);coords=std::move(r.coordinates);vals=std::move(r.values);linear=std::move(r.linear_solver);good=r.full_system_converged;full=r.full_residual_norm;}
#endif
     auto us=std::chrono::duration<double,std::micro>(Clock::now()-start).count();auto a=alloc::stop();
     costs<<id<<","<<t<<","<<us<<","<<a.peak<<","<<a.largest<<","<<a.requests<<"\n";
     accepted+=good;
     if(t)continue;
     summary<<id<<","<<c<<","<<n<<","<<mode<<","<<vals.size()<<","<<linear.solution.size()<<","<<linear.iterations<<","<<good<<","<<linear.residual_norm<<","<<full<<"\n";
     for(std::size_t i=0;i<vals.size();++i)fields<<id<<","<<i<<","<<coords[i]<<","<<vals[i]<<"\n";
   }
 }
 std::cout<<accepted<<"/"<<attempts<<" native solves passed\n";
 return accepted==attempts?0:1;
}
