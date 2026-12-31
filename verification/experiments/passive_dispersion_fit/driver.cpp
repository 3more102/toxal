#include "toxal/physics/passive_dispersion_fit.hpp"
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace toxal::optics;using Clock=std::chrono::steady_clock;
std::vector<double> params(const PassiveDispersionModel&m){
 std::vector<double>v{m.epsilon_infinity};for(auto p:m.lorentz){v.push_back(p.strength);v.push_back(p.resonance_rad_s);v.push_back(p.damping_rad_s);}
 for(auto p:m.debye){v.push_back(p.strength);v.push_back(p.relaxation_rate_rad_s);}return v;
}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path d=argv[1];std::filesystem::create_directories(d);
 std::ofstream s(d/"summary.csv"),p(d/"params.csv"),data(d/"samples.csv"),trace(d/"trace.csv"),tp(d/"trace_params.csv"),sv(d/"singular.csv"),der(d/"derivatives.csv"),time(d/"timing.csv");
 for(auto*f:{&s,&p,&data,&trace,&tp,&sv,&der,&time})*f<<std::setprecision(17);
 s<<"case,scale,variant,L,D,status,opt,rank,rank_ok,nparam,active,initial_obj,objective,grad,train_rms,heldout_rms,accepted,evaluations,maxiter,gradient_tol,rank_tol,train_tol,heldout_tol\n";
 p<<"case,index,truth,initial,lower,upper,fitted\n";data<<"case,split,i,omega,weight,real,imag,fit_real,fit_imag\n";
 trace<<"case,trial,iteration,objective,grad,damping,accepted\n";tp<<"case,trial,index,value\n";
 sv<<"case,index,singular_value\n";der<<"case,i,omega,index,eps_real,eps_imag,d_real,d_imag\n";time<<"case,seconds\n";unsigned id=0;
 auto run=[&](double scale,unsigned v,PassiveDispersionModel truth,PassiveDispersionModel initial,PassiveDispersionModel lo,PassiveDispersionModel hi){
  ++id;PassiveDispersionFitOptions o;o.maximum_iterations=v==5?1:v==4?1000:200;o.projected_gradient_tolerance=v==4?1e-7:1e-10;
  std::vector<LorentzPermittivitySample> train,held;
  const auto sample=[&](bool hold,unsigned i,unsigned n){
   double w=(v==1&&!hold?.01+.03*i/(n-1.):hold?.115+2.8*i/(n-1.):.1+2.9*i/(n-1.))*scale;
   if(v>=6)w=(hold?.045+7.755*i/(n-1.):.03+7.97*i/(n-1.))*scale;
   auto m=truth;if(hold&&v==2)m.lorentz[0].strength*=1.2;
   auto e=evaluate_passive_dispersion(w,m).permittivity;
   if(v==3&&!hold)e+=std::complex<double>(1e-4*std::sin(i),1e-4*std::sin(.7*i));
   return LorentzPermittivitySample{w,e,v==3?.2+.3*(i%7):1.};
  };
  for(unsigned i=0;i<(v>=6?120u:100u);++i)train.push_back(sample(false,i,v>=6?120u:100u));
  for(unsigned i=0;i<(v>=6?60u:40u);++i)held.push_back(sample(true,i,v>=6?60u:40u));
  auto start=Clock::now();auto r=fit_passive_dispersion(train,held,initial,lo,hi,o);time<<id<<','<<std::chrono::duration<double>(Clock::now()-start).count()<<'\n';
  s<<id<<','<<scale<<','<<v<<','<<truth.lorentz.size()<<','<<truth.debye.size()<<','<<int(r.status)<<','<<int(r.optimizer_status)<<','<<r.numerical_rank<<','<<r.rank_audit_converged<<','<<r.parameter_count<<','<<r.active_bounds<<','<<r.initial_objective<<','<<r.objective<<','<<r.projected_gradient_inf<<','<<r.training_rms<<','<<r.heldout_rms<<','<<r.accepted_iterations<<','<<r.evaluation_count<<','<<o.maximum_iterations<<','<<o.projected_gradient_tolerance<<','<<o.relative_singular_rank_tolerance<<','<<o.maximum_training_rms<<','<<o.maximum_heldout_rms<<'\n';
  auto a=params(truth),b=params(initial),c=params(lo),e=params(hi),f=params(r.model);
  for(size_t j=0;j<a.size();++j)p<<id<<','<<j<<','<<a[j]<<','<<b[j]<<','<<c[j]<<','<<e[j]<<','<<f[j]<<'\n';
  for(unsigned split=0;split<2;++split){const auto& rows=split?held:train;for(size_t i=0;i<rows.size();++i){auto q=rows[i];auto z=evaluate_passive_dispersion(q.omega_rad_s,r.model).permittivity;data<<id<<','<<split<<','<<i<<','<<q.omega_rad_s<<','<<q.weight<<','<<q.relative_permittivity.real()<<','<<q.relative_permittivity.imag()<<','<<z.real()<<','<<z.imag()<<'\n';}}
  for(size_t k=0;k<r.trace.size();++k){const auto&q=r.trace[k];trace<<id<<','<<k<<','<<q.iteration<<','<<q.objective<<','<<q.projected_gradient_inf<<','<<q.damping<<','<<q.accepted<<'\n';auto par=params(q.trial_model);for(size_t j=0;j<par.size();++j)tp<<id<<','<<k<<','<<j<<','<<par[j]<<'\n';}
  for(size_t j=0;j<r.singular_values.size();++j)sv<<id<<','<<j<<','<<r.singular_values[j]<<'\n';
  unsigned k=0;for(double omega:{0.,.01,.4,.8,1.7,3.,1e6}){auto z=evaluate_passive_dispersion(omega*scale,r.model);
   for(size_t j=0;j<z.log_derivative.size();++j)der<<id<<','<<k<<','<<omega*scale<<','<<j<<','<<z.permittivity.real()<<','<<z.permittivity.imag()<<','<<z.log_derivative[j].real()<<','<<z.log_derivative[j].imag()<<'\n';++k;}
 };
 for(double scale:{1e-100,1.,1e100})for(unsigned v=0;v<6;++v){
  PassiveDispersionModel t{1.7,{{.6,.8*scale,.08*scale},{.35,1.7*scale,.15*scale}},{{.2,.4*scale}}};
  PassiveDispersionModel i{1.5,{{.5,.72*scale,.12*scale},{.4,1.85*scale,.2*scale}},{{.3,.5*scale}}};
  PassiveDispersionModel l{.7,{{.05,.5*scale,.02*scale},{.05,1.3*scale,.03*scale}},{{.05,.15*scale}}};
  PassiveDispersionModel h{3.,{{v==4?.55:1.2,1.1*scale,.3*scale},{1.2,2.2*scale,.4*scale}},{{.8,.7*scale}}};
  run(scale,v,t,i,l,h);
 }
 for(double scale:{1.,1e100}){
  run(scale,6,{1.5,{},{{.3,.2*scale},{.6,2.*scale}}},{1.4,{},{{.4,.25*scale},{.5,1.6*scale}}},
      {.5,{},{{.05,.1*scale},{.05,1.*scale}}},{3.,{},{{1.,.4*scale},{1.2,4.*scale}}});
  run(scale,7,{1.5,{},{{.3,.9999*scale},{.6,1.0001*scale}}},{1.5,{},{{.31,.99988*scale},{.59,1.00012*scale}}},
      {.5,{},{{.05,.9997*scale},{.05,1.00005*scale}}},{3.,{},{{1.,.99995*scale},{1.2,1.0003*scale}}});
 }
 std::cout<<id<<" native passive multipole fits\n";
}
