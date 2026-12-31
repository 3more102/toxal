#include "toxal/physics/optical_kerr_helmholtz_1d.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>
using namespace toxal::optics;using Clock=std::chrono::steady_clock;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string d=argv[1];
 std::ofstream s(d+"/summary.csv"),p(d+"/points.csv"),f(d+"/fields.csv"),c(d+"/cells.csv"),a(d+"/attempts.csv"),t(d+"/timing.csv");
 for(auto* z:{&s,&p,&f,&c,&a,&t})*z<<std::setprecision(17);
 s<<"case,family,N,length,ni,nt,limit,cond,points,attempts,status,reversals\n";
 p<<"case,point,fraction,tangent_fraction,residual,tangent_defect,arc_defect,correction,step,pivot,condition,field_max,shift,newton,line_search\n";
 f<<"case,point,i,x,re,im,tr,ti\n";c<<"case,i,eps,chi\n";a<<"case,attempt,step,predicted_fraction,status\n";t<<"case,seconds\n";
 unsigned id=0;
 auto run=[&](unsigned family,unsigned N,double L,double eps,double chi,double ni,double nt,bool cond,double limit,unsigned maxpoints,unsigned maxattempts){
  ++id;std::vector<double>x(N+1);for(unsigned i=0;i<=N;++i)x[i]=600e-9*L*i/N;
  std::vector<KerrHelmholtz1DCell> cell(N,{eps,chi});
  if(family==2)for(unsigned i=N/2;i<N;++i)cell[i]={1.6,.15};
  KerrHelmholtzBranchOptions1D o;o.bounds.max_relative_constitutive_shift=limit;o.initial_arclength=.04;o.maximum_arclength=.06;
  o.maximum_points=maxpoints;o.maximum_attempts=maxattempts;o.compute_condition_estimate=cond;
  auto start=Clock::now();auto r=trace_kerr_helmholtz_branch_1d(600e-9,ni,nt,x,cell,o);auto elapsed=std::chrono::duration<double>(Clock::now()-start).count();
  s<<id<<','<<family<<','<<N<<','<<L<<','<<ni<<','<<nt<<','<<limit<<','<<cond<<','<<r.points.size()<<','<<r.attempts.size()<<','<<int(r.status)<<','<<r.parameter_tangent_sign_changes<<'\n';
  for(unsigned i=0;i<N;++i)c<<id<<','<<i<<','<<cell[i].linear_relative_permittivity<<','<<cell[i].effective_kerr<<'\n';
  for(size_t j=0;j<r.points.size();++j){const auto&q=r.points[j];
   p<<id<<','<<j<<','<<q.fraction<<','<<q.arclength_parameter_tangent<<','<<q.scaled_residual<<','<<q.tangent_defect<<','<<q.arc_constraint_defect<<','<<q.predictor_correction_rms<<','<<q.accepted_arclength<<','<<q.augmented_min_scaled_pivot<<','<<q.augmented_condition_inf_estimate<<','<<q.maximum_field_amplitude<<','<<q.maximum_relative_constitutive_shift<<','<<q.newton_iterations<<','<<q.line_search_evaluations<<'\n';
   for(unsigned i=0;i<=N;++i)f<<id<<','<<j<<','<<i<<','<<x[i]<<','<<q.electric_field[i].real()<<','<<q.electric_field[i].imag()<<','<<q.arclength_field_tangent[i].real()<<','<<q.arclength_field_tangent[i].imag()<<'\n';
  }
  for(size_t j=0;j<r.attempts.size();++j)a<<id<<','<<j<<','<<r.attempts[j].step<<','<<r.attempts[j].predicted_fraction<<','<<int(r.attempts[j].status)<<'\n';
  t<<id<<','<<elapsed<<'\n';
 };
 for(unsigned n:{16,24,32,64,96})run(0,n,.031272354384102106,193.93892600056267,154.20695407353352,1,1,n<=64,.8,100,200);
 for(unsigned n:{16,32})run(1,n,.4,2,.4,1,1,true,.5,100,200);
 run(2,24,.5,2.2,.3,1.1,1.2,true,.5,100,200);
 run(3,16,.4,2,0,1,1,true,.5,100,200);
 run(4,16,.031272354384102106,193.93892600056267,154.20695407353352,1,1,true,.02,100,200);
 run(5,16,.031272354384102106,193.93892600056267,154.20695407353352,1,1,true,.8,100,1);
 run(6,16,.031272354384102106,193.93892600056267,154.20695407353352,1,1,true,.8,1,200);
 std::cout<<id<<" native local Kerr branch traces\n";
}
