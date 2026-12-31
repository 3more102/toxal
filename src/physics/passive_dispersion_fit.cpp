#include "toxal/physics/passive_dispersion_fit.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
namespace toxal::optics {
namespace {
using W=long double;using C=std::complex<W>;using D=std::vector<double>;using WV=std::vector<W>;
bool positive(double x){return std::isfinite(x)&&x>0;}
double cast(W x){double y=static_cast<double>(x);if(!std::isfinite(y))throw std::overflow_error("Passive dispersion numerical range exceeded.");return y;}
std::complex<double> cast(C z){return {cast(z.real()),cast(z.imag())};}
void validate_model(const PassiveDispersionModel&m){
 if(!positive(m.epsilon_infinity)||m.lorentz.size()+m.debye.size()==0||m.lorentz.size()+m.debye.size()>4||m.lorentz.size()>3||m.debye.size()>3)throw std::invalid_argument("Invalid passive dispersion model shape.");
 double previous=0.;
 for(auto p:m.lorentz){if(!positive(p.strength)||!positive(p.resonance_rad_s)||!positive(p.damping_rad_s)||p.resonance_rad_s<=previous)throw std::invalid_argument("Invalid/unsorted passive Lorentz poles.");previous=p.resonance_rad_s;}
 previous=0.;
 for(auto p:m.debye){if(!positive(p.strength)||!positive(p.relaxation_rate_rad_s)||p.relaxation_rate_rad_s<=previous)throw std::invalid_argument("Invalid/unsorted passive Debye poles.");previous=p.relaxation_rate_rad_s;}
}
D values(const PassiveDispersionModel&m){
 D d{m.epsilon_infinity};for(auto p:m.lorentz){d.push_back(p.strength);d.push_back(p.resonance_rad_s);d.push_back(p.damping_rad_s);}
 for(auto p:m.debye){d.push_back(p.strength);d.push_back(p.relaxation_rate_rad_s);}return d;
}
PassiveDispersionModel model(const D&v,std::size_t l,std::size_t d){
 PassiveDispersionModel m;m.epsilon_infinity=v[0];std::size_t i=1;
 for(std::size_t k=0;k<l;++k){m.lorentz.push_back({v[i],v[i+1],v[i+2]});i+=3;}
 for(std::size_t k=0;k<d;++k){m.debye.push_back({v[i],v[i+1]});i+=2;}return m;
}
std::vector<bool> dimensional(std::size_t l,std::size_t d){
 std::vector<bool> b{false};for(std::size_t i=0;i<l;++i){b.push_back(false);b.push_back(true);b.push_back(true);}
 for(std::size_t i=0;i<d;++i){b.push_back(false);b.push_back(true);}return b;
}
D coordinates(const D&v,const std::vector<bool>&f,double scale){
 D z(v.size());for(std::size_t i=0;i<v.size();++i)z[i]=cast(std::log(static_cast<W>(v[i])/(f[i]?scale:1.)));return z;
}
struct Eval {double obj{},rms{};D grad;WV normal;};
Eval compute(std::span<const LorentzPermittivitySample>s,const PassiveDispersionModel&m,bool jac,double wm){
 const auto n=values(m).size();W obj=0.,ws=0.;WV g(n),H(n*n);
 for(auto q:s){
  auto a=evaluate_passive_dispersion(q.omega_rad_s,m);const C r=C(a.permittivity)-C(q.relative_permittivity);
  const W w=static_cast<W>(q.weight)/wm;obj+=w*std::norm(r)/2;ws+=w;
  if(jac)for(std::size_t i=0;i<n;++i){C j=a.log_derivative[i];g[i]+=w*std::real(std::conj(j)*r);
   for(std::size_t k=0;k<=i;++k)H[i*n+k]+=w*std::real(std::conj(j)*C(a.log_derivative[k]));}
 }
 Eval e;e.obj=cast(obj/ws);e.rms=cast(std::sqrt(2*obj/ws));e.grad.resize(n);e.normal.resize(n*n);
 if(jac)for(std::size_t i=0;i<n;++i){e.grad[i]=cast(g[i]/ws);for(std::size_t j=0;j<=i;++j)e.normal[i*n+j]=e.normal[j*n+i]=H[i*n+j]/ws;}
 return e;
}
double projected_gradient(const D&z,const D&g,const D&lo,const D&hi){
 double n=0.;for(std::size_t i=0;i<z.size();++i)n=std::max(n,std::abs(z[i]-std::clamp(z[i]-g[i],lo[i],hi[i])));return n;
}
bool damped_step(const Eval&e,const D&z,const D&lo,const D&hi,double damping,D&delta){
 const auto n=z.size();WV a(n*n),b(n);W mx=0.;for(std::size_t i=0;i<n;++i)mx=std::max(mx,e.normal[i*n+i]);if(!(mx>0.))return false;
 std::vector<bool> fixed(n);
 for(std::size_t i=0;i<n;++i)fixed[i]=(z[i]<=lo[i]&&e.grad[i]>0.)||(z[i]>=hi[i]&&e.grad[i]<0.);
 for(std::size_t i=0;i<n;++i){
  if(fixed[i]){a[i*n+i]=1.;continue;}
  b[i]=-static_cast<W>(e.grad[i])/mx;
  for(std::size_t j=0;j<=i;++j)if(!fixed[j])a[i*n+j]=e.normal[i*n+j]/mx;
  a[i*n+i]+=static_cast<W>(damping)*std::max(e.normal[i*n+i]/mx,1e-12L);
 }
 for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<=i;++j){
  W v=a[i*n+j];for(std::size_t k=0;k<j;++k)v-=a[i*n+k]*a[j*n+k];
  if(i==j){if(!(v>0.)||!std::isfinite(v))return false;a[i*n+j]=std::sqrt(v);}
  else a[i*n+j]=v/a[j*n+j];
 }
 for(std::size_t i=0;i<n;++i){for(std::size_t k=0;k<i;++k)b[i]-=a[i*n+k]*b[k];b[i]/=a[i*n+i];}
 for(std::size_t i=n;i-->0;){for(std::size_t k=i+1;k<n;++k)b[i]-=a[k*n+i]*b[k];b[i]/=a[i*n+i];delta[i]=cast(b[i]);}
 return true;
}
// One-sided Jacobi singular-value audit of actual weighted real Jacobian,
// rather than squaring its condition number in J^T J. Fixed sweep bound.
std::pair<D,bool> singular_values(std::span<const LorentzPermittivitySample>s,const PassiveDispersionModel&m,double wm){
 const auto n=values(m).size(),rows=2*s.size();std::vector<WV> v(n,WV(rows));W maxval=0.,ws=0.;
 for(auto a:s)ws+=static_cast<W>(a.weight)/wm;
 for(std::size_t r=0;r<s.size();++r){
  auto a=evaluate_passive_dispersion(s[r].omega_rad_s,m);const W w=std::sqrt(static_cast<W>(s[r].weight)/wm/ws);
  for(std::size_t j=0;j<n;++j){v[j][2*r]=w*a.log_derivative[j].real();v[j][2*r+1]=w*a.log_derivative[j].imag();maxval=std::max({maxval,std::abs(v[j][2*r]),std::abs(v[j][2*r+1])});}
 }
 D singular(n);if(maxval==0.)return {singular,true};
 for(auto&a:v)for(auto&x:a)x/=maxval;
 bool converged=false;
 for(unsigned sweep=0;sweep<100;++sweep){
  bool changed=false;
  for(std::size_t i=0;i<n;++i)for(std::size_t j=i+1;j<n;++j){
   W aa=0.,bb=0.,ab=0.;for(std::size_t k=0;k<rows;++k){aa+=v[i][k]*v[i][k];bb+=v[j][k]*v[j][k];ab+=v[i][k]*v[j][k];}
   if(!(aa>0.)||!(bb>0.)||std::abs(ab)<=64*std::numeric_limits<W>::epsilon()*std::sqrt(aa)*std::sqrt(bb))continue;
   const W tau=(bb-aa)/(2*ab),t=std::copysign(1.L,tau)/(std::abs(tau)+std::hypot(1.L,tau)),c=1/std::hypot(1.L,t),s0=t*c;
   for(std::size_t k=0;k<rows;++k){const W a=v[i][k],b=v[j][k];v[i][k]=c*a-s0*b;v[j][k]=s0*a+c*b;}changed=true;
  }
  if(!changed){converged=true;break;}
 }
 for(std::size_t i=0;i<n;++i){W q=0.;for(auto x:v[i])q=std::hypot(q,x);singular[i]=cast(q*maxval);}
 std::sort(singular.begin(),singular.end(),std::greater<>());return {singular,converged};
}
}
PassiveDispersionEvaluation evaluate_passive_dispersion(double w,const PassiveDispersionModel&m){
 validate_model(m);if(!std::isfinite(w)||w<0)throw std::invalid_argument("Invalid passive dispersion frequency");
 C sum(m.epsilon_infinity,0.);PassiveDispersionEvaluation e;e.log_derivative.push_back(m.epsilon_infinity);
 for(auto p:m.lorentz){
  const W scale=std::max({w,p.resonance_rad_s,p.damping_rad_s}),t=static_cast<W>(w)/scale,r=static_cast<W>(p.resonance_rad_s)/scale,g=static_cast<W>(p.damping_rad_s)/scale;
  const W r2=r*r;const C den((r-t)*(r+t),-g*t);if(den==C{})throw std::overflow_error("Unrepresentable passive Lorentz denominator");
  const C v=static_cast<W>(p.strength)*r2/den;sum+=v;
  e.log_derivative.push_back(cast(v));e.log_derivative.push_back(cast(2.L*v*(1.L-r2/den)));e.log_derivative.push_back(cast(C(0.,g*t)*v/den));
 }
 for(auto p:m.debye){
  const W scale=std::max(w,p.relaxation_rate_rad_s),a=static_cast<W>(p.relaxation_rate_rad_s)/scale,b=static_cast<W>(w)/scale;
  const C ratio=a/C(a,-b),v=static_cast<W>(p.strength)*ratio;sum+=v;
  e.log_derivative.push_back(cast(v));e.log_derivative.push_back(cast(v*(1.L-ratio)));
 }
 e.permittivity=cast(sum);return e;
}
PassiveDispersionFitResult fit_passive_dispersion(
 std::span<const LorentzPermittivitySample> training,std::span<const LorentzPermittivitySample> heldout,
 const PassiveDispersionModel&initial,const PassiveDispersionModel&lower,const PassiveDispersionModel&upper,const PassiveDispersionFitOptions&o){
 validate_model(initial);validate_model(lower);validate_model(upper);
 const auto l=initial.lorentz.size(),d=initial.debye.size();
 if(l!=lower.lorentz.size()||l!=upper.lorentz.size()||d!=lower.debye.size()||d!=upper.debye.size()||
    training.size()<2||heldout.empty()||training.size()>4096||heldout.size()>4096||
    o.maximum_iterations==0||o.maximum_iterations>10000||o.maximum_trials_per_iteration==0||o.maximum_trials_per_iteration>100||
    o.maximum_iterations>100000/o.maximum_trials_per_iteration||
    !positive(o.projected_gradient_tolerance)||!positive(o.initial_damping)||!positive(o.relative_singular_rank_tolerance)||o.relative_singular_rank_tolerance>.1||
    !positive(o.maximum_training_rms)||!positive(o.maximum_heldout_rms))
  throw std::invalid_argument("Invalid passive dispersion fit shape/options");
 // Disjoint boxes eliminate ambiguous within-family label swapping.
 for(std::size_t i=1;i<l;++i)if(!(upper.lorentz[i-1].resonance_rad_s<lower.lorentz[i].resonance_rad_s))throw std::invalid_argument("Lorentz resonance boxes overlap");
 for(std::size_t i=1;i<d;++i)if(!(upper.debye[i-1].relaxation_rate_rad_s<lower.debye[i].relaxation_rate_rad_s))throw std::invalid_argument("Debye rate boxes overlap");
 const D lo_phys=values(lower),hi_phys=values(upper),initial_phys=values(initial);const auto n=lo_phys.size();const auto dims=dimensional(l,d);
 for(std::size_t i=0;i<n;++i)if(!(lo_phys[i]<hi_phys[i])||initial_phys[i]<lo_phys[i]||initial_phys[i]>hi_phys[i])throw std::invalid_argument("Invalid positive parameter box");
 double scale=0.,wm=0.,wh=0.;std::set<double> freqs;
 auto check=[&](const LorentzPermittivitySample&s){if(!positive(s.omega_rad_s)||!positive(s.weight)||!std::isfinite(s.relative_permittivity.real())||!std::isfinite(s.relative_permittivity.imag())||s.relative_permittivity.imag()<0.)throw std::invalid_argument("Invalid/passivity-violating finite sample");};
 for(auto s:training){check(s);scale=std::max(scale,s.omega_rad_s);wm=std::max(wm,s.weight);freqs.insert(s.omega_rad_s);}
 if(freqs.size()<2)throw std::invalid_argument("Fit needs distinct training frequencies");
 for(auto s:heldout){check(s);if(freqs.contains(s.omega_rad_s))throw std::invalid_argument("Training/heldout frequency overlap");wh=std::max(wh,s.weight);}
 auto lo=coordinates(lo_phys,dims,scale),hi=coordinates(hi_phys,dims,scale),z=coordinates(initial_phys,dims,scale);
 for(std::size_t i=0;i<n;++i)if(!(lo[i]<hi[i]))throw std::invalid_argument("Unresolved positive log box");
 const auto physical=[&](const D&v){D a(n);for(std::size_t i=0;i<n;++i){const W q=std::exp(static_cast<W>(v[i]))*(dims[i]?scale:1.);a[i]=cast(std::clamp(q,static_cast<W>(lo_phys[i]),static_cast<W>(hi_phys[i])));}return model(a,l,d);};
 PassiveDispersionFitResult out;out.model=initial;out.parameter_count=n;auto e=compute(training,initial,true,wm);out.initial_objective=e.obj;out.evaluation_count=1;double damping=o.initial_damping;
 for(std::size_t k=0;k<o.maximum_iterations;++k){
  if(projected_gradient(z,e.grad,lo,hi)<=o.projected_gradient_tolerance){out.optimizer_status=PassiveDispersionOptimizerStatus::ProjectedStationary;break;}
  bool accepted=false;
  for(std::size_t trial=0;trial<o.maximum_trials_per_iteration;++trial){
   D delta(n);if(!damped_step(e,z,lo,hi,damping,delta)){damping=std::min(1e20,damping*10);continue;}
   D next=z;W directional=0.;
   for(std::size_t i=0;i<n;++i){next[i]=std::clamp(z[i]+std::clamp(delta[i],-2.,2.),lo[i],hi[i]);directional+=static_cast<W>(e.grad[i])*(next[i]-z[i]);}
   if(!(directional<0.)){
    double g=0.;for(auto v:e.grad)g=std::max(g,std::abs(v));const double step=std::min(1.,1./damping)/std::max(1.,g);
    for(std::size_t i=0;i<n;++i)next[i]=std::clamp(z[i]-step*e.grad[i],lo[i],hi[i]);
   }
   const auto m=physical(next);const auto q=compute(training,m,true,wm);++out.evaluation_count;accepted=q.obj<e.obj;
   out.trace.push_back({k,q.obj,projected_gradient(next,q.grad,lo,hi),damping,accepted,m});
   if(accepted){z=next;e=q;out.model=m;++out.accepted_iterations;damping=std::max(1e-15,damping*.3);break;}
   damping=std::min(1e20,damping*10);
  }
  if(!accepted){out.optimizer_status=PassiveDispersionOptimizerStatus::LineSearchFailed;break;}
 }
 out.objective=e.obj;out.training_rms=e.rms;out.projected_gradient_inf=projected_gradient(z,e.grad,lo,hi);
 if(out.projected_gradient_inf<=o.projected_gradient_tolerance)out.optimizer_status=PassiveDispersionOptimizerStatus::ProjectedStationary;
 out.heldout_rms=compute(heldout,out.model,false,wh).rms;++out.evaluation_count;
 auto sv=singular_values(training,out.model,wm);out.singular_values=std::move(sv.first);out.rank_audit_converged=sv.second;
 if(!out.singular_values.empty()&&out.singular_values.front()>0.)for(auto v:out.singular_values)if(v>out.singular_values.front()*o.relative_singular_rank_tolerance)++out.numerical_rank;
 for(std::size_t i=0;i<n;++i)if(z[i]==lo[i]||z[i]==hi[i])++out.active_bounds;
 if(!out.rank_audit_converged)out.status=PassiveDispersionFitStatus::RankAuditUnavailable;
 else if(out.numerical_rank<n)out.status=PassiveDispersionFitStatus::RankDeficient;
 else if(out.optimizer_status!=PassiveDispersionOptimizerStatus::ProjectedStationary)out.status=PassiveDispersionFitStatus::OptimizationIncomplete;
 else if(out.training_rms>o.maximum_training_rms)out.status=PassiveDispersionFitStatus::TrainingMismatch;
 else if(out.heldout_rms>o.maximum_heldout_rms)out.status=PassiveDispersionFitStatus::HeldoutMismatch;
 else out.status=PassiveDispersionFitStatus::LocallyQualified;
 return out;
}
}
