#include "toxal/physics/lorentz_dielectric_fit.hpp"
#include "toxal/linalg/symmetric_eigen.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::optics {
namespace {
using C=std::complex<long double>;using V=std::array<double,4>;using M=std::array<V,4>;
bool pos(double v){return std::isfinite(v)&&v>0.;}
bool nn(double v){return std::isfinite(v)&&v>=0.;}
double narrow(long double x){const auto y=static_cast<double>(x);if(!std::isfinite(y))throw std::overflow_error("Lorentz numerical range exceeded.");return y;}
std::complex<double> narrow(C x){return {narrow(x.real()),narrow(x.imag())};}
V parameters(const LorentzDielectric1D&m){return {m.epsilon_infinity,m.strength,m.resonance_rad_s,m.damping_rad_s};}
LorentzDielectric1D material(const V& z,double scale){
 return {std::exp(z[0]),std::exp(z[1]),narrow(static_cast<long double>(scale)*std::exp(z[2])),narrow(static_cast<long double>(scale)*std::exp(z[3]))};
}
V coordinates(const LorentzDielectric1D&m,double scale){
 auto v=parameters(m);for(auto x:v)if(!pos(x))throw std::invalid_argument("Strict positive Lorentz fit parameter required.");
 return {std::log(v[0]),std::log(v[1]),narrow(std::log(static_cast<long double>(v[2])/scale)),narrow(std::log(static_cast<long double>(v[3])/scale))};
}
struct Evaluation{double objective{};V gradient{};M normal{};};
Evaluation compute(std::span<const LorentzPermittivitySample> samples,const LorentzDielectric1D&m,double wm){
 long double obj=0.,ws=0.;std::array<long double,4> g{};std::array<std::array<long double,4>,4> h{};
 for(const auto& s:samples){
  const auto e=evaluate_lorentz_dielectric(s.omega_rad_s,m);
  const C residual=C(e.permittivity)-C(s.relative_permittivity);
  const long double w=static_cast<long double>(s.weight)/wm;ws+=w;obj+=w*std::norm(residual)/2;
  for(std::size_t i=0;i<4;++i){C ji=e.log_derivative[i];g[i]+=w*std::real(std::conj(ji)*residual);
   for(std::size_t j=0;j<=i;++j)h[i][j]+=w*std::real(std::conj(ji)*C(e.log_derivative[j]));}
 }
 Evaluation out;out.objective=narrow(obj/ws);
 for(std::size_t i=0;i<4;++i){out.gradient[i]=narrow(g[i]/ws);for(std::size_t j=0;j<=i;++j)out.normal[i][j]=out.normal[j][i]=narrow(h[i][j]/ws);}
 return out;
}
V project(V x,const V&lo,const V&hi){for(std::size_t i=0;i<4;++i)x[i]=std::clamp(x[i],lo[i],hi[i]);return x;}
double pg(const V& z,const V&g,const V&lo,const V&hi){
 double n=0.;for(std::size_t i=0;i<4;++i)n=std::max(n,std::abs(z[i]-std::clamp(z[i]-g[i],lo[i],hi[i])));return n;
}
// Tiny dense SPD damped normal solve. Long double keeps weak columns from
// avoidable binary64 cancellation. Positive diagonal regularizer is explicit.
bool direction(const Evaluation&e,const V&z,const V&lo,const V&hi,double damping,V&d){
 std::array<std::array<long double,4>,4>A{};std::array<long double,4>b{};
 double mx=0.;for(std::size_t i=0;i<4;++i)mx=std::max(mx,e.normal[i][i]);if(!(mx>0.))return false;
 std::array<bool,4> fixed{};
 for(std::size_t i=0;i<4;++i)fixed[i]=(z[i]<=lo[i]&&e.gradient[i]>0.)||(z[i]>=hi[i]&&e.gradient[i]<0.);
 for(std::size_t i=0;i<4;++i){
  if(fixed[i]){A[i][i]=1.;continue;}
  b[i]=-static_cast<long double>(e.gradient[i])/mx;
  for(std::size_t j=0;j<=i;++j)if(!fixed[j])A[i][j]=static_cast<long double>(e.normal[i][j])/mx;
  A[i][i]+=static_cast<long double>(damping)*std::max(e.normal[i][i]/mx,1e-12);
 }
 for(std::size_t i=0;i<4;++i)for(std::size_t j=0;j<=i;++j){
  auto x=A[i][j];for(std::size_t k=0;k<j;++k)x-=A[i][k]*A[j][k];
  if(i==j){if(!(x>0.)||!std::isfinite(x))return false;A[i][j]=std::sqrt(x);}
  else A[i][j]=x/A[j][j];
 }
 for(std::size_t i=0;i<4;++i){for(std::size_t j=0;j<i;++j)b[i]-=A[i][j]*b[j];b[i]/=A[i][i];}
 for(std::size_t i=4;i-->0;){for(std::size_t j=i+1;j<4;++j)b[i]-=A[j][i]*b[j];b[i]/=A[i][i];d[i]=narrow(b[i]);}
 return true;
}
}
LorentzDielectricEvaluation evaluate_lorentz_dielectric(double w,const LorentzDielectric1D&m){
 if(!nn(w)||!pos(m.epsilon_infinity)||!nn(m.strength)||!nn(m.resonance_rad_s)||!nn(m.damping_rad_s)||
    (m.strength>0.&&!pos(m.resonance_rad_s)))throw std::invalid_argument("Invalid passive Lorentz dielectric.");
 LorentzDielectricEvaluation out{};
 out.permittivity=m.epsilon_infinity;out.log_derivative[0]=m.epsilon_infinity;
 if(m.strength==0.)return out;
 const long double scale=std::max({w,m.resonance_rad_s,m.damping_rad_s});
 const long double t=static_cast<long double>(w)/scale,r=static_cast<long double>(m.resonance_rad_s)/scale,
     g=static_cast<long double>(m.damping_rad_s)/scale;
 const C D{(r-t)*(r+t),-g*t};
 if(D==C{})throw std::domain_error("Undamped Lorentz pole at exact resonance.");
 const auto a=(static_cast<long double>(m.strength)*r*r)/D;
 out.permittivity=narrow(C(m.epsilon_infinity)+a);
 out.log_derivative[1]=narrow(a);
 out.log_derivative[2]=narrow(-2.L*a*C(t*t,g*t)/D);
 out.log_derivative[3]=narrow(a*C(0.,g*t)/D);
 return out;
}
LorentzFitResult fit_lorentz_dielectric(std::span<const LorentzPermittivitySample> samples,
 const LorentzDielectric1D& initial,const LorentzDielectric1D& lower,const LorentzDielectric1D& upper,
 const LorentzFitOptions&o){
 if(samples.size()<3||samples.size()>100000||o.maximum_iterations==0||o.maximum_iterations>10000||
    o.maximum_trials_per_iteration==0||o.maximum_trials_per_iteration>128||
    !pos(o.projected_gradient_tolerance)||!pos(o.initial_damping)||
    !pos(o.relative_rank_tolerance)||o.relative_rank_tolerance>=1.)
    throw std::invalid_argument("Invalid Lorentz fit controls.");
 double wm=0.,scale=0.;double first=samples.front().omega_rad_s;
 bool different=false;
 for(auto s:samples){if(!pos(s.omega_rad_s)||!pos(s.weight)||!std::isfinite(s.relative_permittivity.real())||
      !nn(s.relative_permittivity.imag()))throw std::invalid_argument("Invalid or nonpassive Lorentz fit sample.");
  wm=std::max(wm,s.weight);scale=std::max(scale,s.omega_rad_s);different=different||s.omega_rad_s!=first;}
 if(!different)throw std::invalid_argument("Lorentz fit needs distinct frequencies.");
 const auto li=parameters(lower),ui=parameters(upper),ii=parameters(initial);
 for(std::size_t i=0;i<4;++i)if(!(li[i]<ui[i])||ii[i]<li[i]||ii[i]>ui[i])throw std::invalid_argument("Invalid Lorentz fit box.");
 const auto lo=coordinates(lower,scale),hi=coordinates(upper,scale);
 auto z=coordinates(initial,scale);
 for(std::size_t i=0;i<4;++i)if(!(lo[i]<hi[i]))throw std::invalid_argument("Unresolved Lorentz fit log bounds.");
 const auto physical=[&](const V&v){auto m=material(v,scale);auto p=parameters(m);for(std::size_t i=0;i<4;++i)p[i]=std::clamp(p[i],li[i],ui[i]);
  return LorentzDielectric1D{p[0],p[1],p[2],p[3]};};
 LorentzFitResult out;out.material=initial;
 auto e=compute(samples,out.material,wm);out.evaluation_count=1;out.initial_objective=e.objective;
 double damping=o.initial_damping;
 for(std::size_t it=0;it<o.maximum_iterations;++it){
  const auto grad=pg(z,e.gradient,lo,hi);
  if(grad<=o.projected_gradient_tolerance){out.status=LorentzFitStatus::ProjectedStationary;break;}
  bool accepted=false;
  for(std::size_t trial=0;trial<o.maximum_trials_per_iteration;++trial){
   V d{};if(!direction(e,z,lo,hi,damping,d)){damping=std::min(1e20,damping*10);continue;}
   V candidate=z;
   for(std::size_t i=0;i<4;++i)candidate[i]+=std::clamp(d[i],-2.,2.);
   candidate=project(candidate,lo,hi);
   long double descent=0.;
   for(std::size_t i=0;i<4;++i)descent+=static_cast<long double>(e.gradient[i])*(candidate[i]-z[i]);
   if(!(descent<0.)){
    const auto maxg=*std::max_element(e.gradient.begin(),e.gradient.end(),[](double a,double b){return std::abs(a)<std::abs(b);});
    const auto step=1./std::max(1.,std::abs(maxg))*std::min(1.,1./damping);
    for(std::size_t i=0;i<4;++i)candidate[i]=z[i]-step*e.gradient[i];
    candidate=project(candidate,lo,hi);
   }
   const auto m=physical(candidate);
   const auto next=compute(samples,m,wm);++out.evaluation_count;
   accepted=next.objective<e.objective;
   out.trace.push_back({it,m,next.objective,pg(candidate,next.gradient,lo,hi),damping,accepted});
   if(accepted){z=candidate;e=next;out.material=m;++out.accepted_iterations;damping=std::max(1e-15,damping*.3);break;}
   damping=std::min(1e20,damping*10);
  }
  if(!accepted){out.status=LorentzFitStatus::LineSearchFailed;break;}
 }
 out.objective=e.objective;out.projected_gradient_inf=pg(z,e.gradient,lo,hi);
 if(out.projected_gradient_inf<=o.projected_gradient_tolerance)out.status=LorentzFitStatus::ProjectedStationary;
 double normal_scale=0.;for(std::size_t i=0;i<4;++i)normal_scale=std::max(normal_scale,e.normal[i][i]);
 if(normal_scale>0.){
  std::vector<linalg::Triplet> h,m;
  for(std::size_t i=0;i<4;++i){m.push_back({i,i,1.});for(std::size_t j=0;j<4;++j)h.push_back({i,j,e.normal[i][j]/normal_scale});}
  auto eig=linalg::solve_symmetric_generalized_eigen(linalg::CsrMatrix::from_triplets(4,4,h),linalg::CsrMatrix::from_triplets(4,4,m));
  if(!eig.converged)throw std::runtime_error("Lorentz fit rank diagnostic failed.");
  const auto largest=eig.eigenpairs.back().eigenvalue;
  for(std::size_t i=0;i<4;++i){const auto q=eig.eigenpairs[i].eigenvalue;out.normal_eigenvalues[i]=narrow(static_cast<long double>(q)*normal_scale);if(q>largest*o.relative_rank_tolerance)++out.numerical_rank;}
 }
 return out;
}
}
