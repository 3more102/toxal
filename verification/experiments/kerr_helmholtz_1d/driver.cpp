#include "toxal/physics/optical_kerr_helmholtz_1d.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
using namespace toxal::optics;
namespace fs=std::filesystem;constexpr double wave=600e-9;
struct Coupon {
 double ni,nt,L;
 std::vector<double> x;
 std::vector<KerrHelmholtz1DCell> c;
};
Coupon coupon(unsigned family,unsigned n,double scale) {
 Coupon p;
 p.ni=family==0?1.5:family==3?.9:1.;p.nt=family==0?1.5:family==3?1.3:1.;
 p.L=family==0?.7:family==1?.8:family==2?1.2:.9;
 p.x.resize(n+1);p.c.resize(n);
 for(unsigned i=0;i<=n;++i){
  double t=static_cast<double>(i)/n;if(family==3)t+=.15*std::sin(2*std::numbers::pi*t)/(2*std::numbers::pi);
  p.x[i]=wave*p.L*t;
 }
 for(unsigned i=0;i<n;++i) {
  if(family==0)p.c[i]={2.25-.25*scale,.25*scale};
  if(family==1)p.c[i]={2.,.8*scale};
  if(family==2)p.c[i]=i<n/2?KerrHelmholtz1DCell{1.6,.15*scale}:KerrHelmholtz1DCell{2.2,.45*scale};
  if(family==3)p.c[i]={1.4,.2*scale};
 }
 return p;
}
int main(int argc,char**argv) {
 if(argc!=2)return 2;fs::path out=argv[1];fs::create_directories(out);
 std::ofstream summary(out/"summary.csv"),fields(out/"fields.csv"),cells(out/"cells.csv"),stages(out/"stages.csv"),bench(out/"benchmark.csv");
 for(auto*f:{&summary,&fields,&cells,&stages,&bench})*f<<std::setprecision(17);
 summary<<"case,family,n,scale,ni,nt,L,variant,status,fraction,R,T,balance,residual,maxE,max_shift,attempts,iterations,lines,rejected\n";
 fields<<"case,node,x_m,real,imag\n";cells<<"case,cell,eps,kerr\n";
 stages<<"case,attempt,fraction,initial_residual,final_residual,newton_iterations,line_evals,status\n";
 bench<<"n,repeat,seconds,iterations,status,residual\n";
 unsigned id=0;
 auto run=[&](unsigned family,unsigned n,double scale,unsigned variant,const KerrHelmholtz1DOptions& opt) {
  ++id;auto p=coupon(family,n,scale);
  const auto r=solve_kerr_helmholtz_1d(wave,p.ni,p.nt,p.x,p.c,opt);
  if(variant==0&&!r.converged())throw std::runtime_error("regular native Kerr solve not converged");
  if(variant==4&&!r.converged())throw std::runtime_error("adaptive retry native solve not converged");
  if(variant>0&&variant<4&&r.converged())throw std::runtime_error("expected bounded failure unexpectedly converged");
  unsigned it=0,lines=0,reject=0;
  for(unsigned j=0;j<r.attempts.size();++j){const auto a=r.attempts[j];it+=a.newton_iterations;lines+=a.line_search_evaluations;reject+=a.status!=KerrHelmholtz1DStageStatus::Converged;
   stages<<id<<','<<j<<','<<a.attempted_fraction<<','<<a.initial_residual<<','<<a.final_residual<<','<<a.newton_iterations<<','<<a.line_search_evaluations<<','<<static_cast<int>(a.status)<<'\n';}
  summary<<id<<','<<family<<','<<n<<','<<scale<<','<<p.ni<<','<<p.nt<<','<<p.L<<','<<variant<<','<<static_cast<int>(r.status)<<','<<r.accepted_fraction<<','<<r.reflectance<<','<<r.transmittance<<','<<r.power_balance_residual<<','<<r.scaled_residual<<','<<r.maximum_field_amplitude<<','<<r.maximum_relative_constitutive_shift<<','<<r.attempts.size()<<','<<it<<','<<lines<<','<<reject<<'\n';
  for(unsigned i=0;i<=n;++i)fields<<id<<','<<i<<','<<p.x[i]<<','<<r.electric_field[i].real()<<','<<r.electric_field[i].imag()<<'\n';
  for(unsigned i=0;i<n;++i)cells<<id<<','<<i<<','<<p.c[i].linear_relative_permittivity<<','<<p.c[i].effective_kerr<<'\n';
 };
 for(unsigned family:{0u,1u,2u,3u})for(double scale:{0.,.5,1.})for(unsigned n:{16u,32u,64u,128u})run(family,n,scale,0,{});
 KerrHelmholtz1DOptions opt;opt.max_continuation_attempts=1;run(1,64,1,1,opt);
 opt={};opt.max_relative_constitutive_shift=.05;run(1,64,1,2,opt);
 opt={};opt.max_newton_iterations=1;opt.minimum_increment=.1;run(1,64,1,3,opt);
 opt={};opt.initial_increment=.9;opt.max_newton_iterations=3;opt.max_continuation_attempts=128;run(1,64,1,4,opt);
 for(unsigned n:{128u,512u,2048u,8192u}) {
  auto p=coupon(1,n,1);
  KerrHelmholtz1DOptions o;o.scaled_residual_tolerance=1e-7;
  for(unsigned i=0;i<5;++i){
   const auto start=std::chrono::steady_clock::now();const auto r=solve_kerr_helmholtz_1d(wave,p.ni,p.nt,p.x,p.c,o);
   const auto time=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
   unsigned it=0;for(const auto& a:r.attempts)it+=a.newton_iterations;
   if(!r.converged())throw std::runtime_error("benchmark native Kerr solve not converged");
   bench<<n<<','<<i<<','<<time<<','<<it<<','<<static_cast<int>(r.status)<<','<<r.scaled_residual<<'\n';
  }
 }
 std::cout<<id<<" native cases and 20 benchmark solves\n";
}
