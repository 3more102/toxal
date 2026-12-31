#include "toxal/physics/maxwell_closed_response_3d.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal::physics;
using C=std::complex<double>;
void req(bool b,const char*m){if(!b)throw std::runtime_error(m);}
double norm(const std::vector<C>& x){double s=0.;for(auto v:x)s+=std::norm(v);return std::sqrt(s);}
double quad(const toxal::linalg::CsrMatrix& A,const std::vector<C>&x){
 double s=0.;A.for_each_nonzero([&](size_t i,size_t j,double a){s+=a*std::real(std::conj(x[i])*x[j]);});return s;
}
int main(){try{
 for(unsigned n:{1u,2u,3u}){
 auto mesh=toxal::fem::make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
 ClosedMaxwellResponse3D m(mesh,std::vector<MaxwellCellMaterial3D>(mesh.elements.size(),{{2.,0.},1.}));
 const auto& a=m.matrices();const size_t N=a.free_edges.size();
 std::vector<C> exact(N),err(N),field(a.edges.size()),load(a.edges.size()),b(N),ef(a.edges.size());
 for(size_t i=0;i<N;++i){exact[i]={std::sin(.3*(i+1)),std::cos(.5*(i+1))};err[i]=.01*C(std::cos(.2*(i+1)),std::sin(.42*(i+1)));field[a.free_edges[i]]=exact[i]+err[i];}
 const double k=3.7;
 for(double tau:{.001,.1,5.}){
 b.assign(N,C{});a.stiffness.for_each_nonzero([&](size_t i,size_t j,double x){b[i]+=x*exact[j];});
 a.mass.for_each_nonzero([&](size_t i,size_t j,double x){b[i]-=C(k*k,tau*k*k)*x*exact[j];});
 for(size_t i=0;i<N;++i){load[a.free_edges[i]]=b[i];ef[a.free_edges[i]]=exact[i];}
 auto lo=m.audit_error_bound({k,tau},load,field),r=m.audit_error_bound({k,tau},load,field,{1}),f=m.audit_error_bound({k,tau},load,field,{200});
 req(f.residual_mass_dual_lower<=f.residual_mass_dual_upper&&f.residual_mass_dual_upper<=lo.residual_mass_dual_upper,"ordered mass-dual enclosure");
 req(r.residual_mass_dual_upper<=lo.residual_mass_dual_upper,"finite budget mass enclosure");
 req(norm(err)<=f.coefficient_error_upper*(1+1e-9),"coefficient error bound");
 const double em=quad(a.mass,err),ek=quad(a.stiffness,err);
 req(std::sqrt(em)<=f.weighted_electric_l2_error_upper*(1+1e-9),"weighted L2 bound");
 req(std::sqrt(ek+k*k*em)<=f.weighted_curl_plus_mass_error_upper*(1+1e-9),"weighted energy bound");
 }
 if(n==1){
  // Scalar cancellation regression. Independent scalar FMA high/low
  // expression uses the actual stored one-by-one K and M; the external
  // 80-digit reference additionally tests this at tau from 1e-12 to .01.
  const double K=a.stiffness.at(0,0),M=a.mass.at(0,0),k0=std::sqrt(K/M),tau=1e-12;
  const C u(.7,.3),x=u+C(.02,.01);
  const C bb=C(K-k0*k0*M,-tau*k0*k0*M)*u;
  std::vector<C> b0(a.edges.size()),x0(a.edges.size());b0[a.free_edges[0]]=bb;x0[a.free_edges[0]]=x;
  const auto q=m.audit_error_bound({k0,tau},b0,x0,{10});
  const double k2h=k0*k0,k2l=std::fma(k0,k0,-k2h);
  const long double re=std::fma(-static_cast<long double>(k2l),static_cast<long double>(M),
        std::fma(-static_cast<long double>(k2h),static_cast<long double>(M),static_cast<long double>(K)));
  const long double im=-static_cast<long double>(tau)*M*(static_cast<long double>(k2h)+k2l);
  const auto scalar=std::complex<long double>(bb.real(),bb.imag())-std::complex<long double>(re,im)*std::complex<long double>(x.real(),x.imag());
  req(std::abs(static_cast<long double>(q.residual_euclidean)-std::abs(scalar))<=1e-9L*std::abs(scalar),"small-loss scalar cancellation regression");
 }
 if(n==2){
  // Actual one-iteration native response (not a manufactured trial).
  // The known discrete load uses the independently declared exact field.
  const double tau=5.;toxal::linalg::GmresOptions g;g.restart=1;g.solver.max_iterations=1;
  auto partial=m.solve({k,tau},load,g);
  req(!partial.converged_original,"native iteration hold");
  auto cb=m.audit_error_bound({k,tau},load,partial.field.edge_field,{5});
  std::vector<C> pe(N);for(size_t i=0;i<N;++i)pe[i]=partial.field.edge_field[a.free_edges[i]]-exact[i];
  req(std::sqrt(quad(a.mass,pe))<=cb.weighted_electric_l2_error_upper*(1+1e-9),"native partial response bound");
 }
 std::fill(load.begin(),load.end(),C{});std::fill(field.begin(),field.end(),C{});
 auto z=m.audit_error_bound({k,.1},load,field,{20});req(z.coefficient_error_upper==0&&z.residual_mass_dual_upper==0,"zero load/field");
 bool bad=false;try{(void)m.audit_error_bound({k,0.},load,field);}catch(const std::invalid_argument&){bad=true;}req(bad,"lossless rejected");
 bad=false;field[0]={1.,0.};try{(void)m.audit_error_bound({k,.1},load,field);}catch(const std::invalid_argument&){bad=true;}req(bad,"PEC violation refused");
 bad=false;try{(void)m.audit_error_bound({k,.1},load,std::span<const C>(field.data(),field.size()-1));}catch(const std::invalid_argument&){bad=true;}req(bad,"length");
 }
 std::cout<<"Nine near-resonant/ordinary/large-loss bounds with three dimensions, zero/invalid PEC/domain controls passed\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
