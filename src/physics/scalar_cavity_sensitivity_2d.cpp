#include "toxal/physics/scalar_cavity_sensitivity_2d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
namespace toxal::optics {
namespace {
using W=long double;using V=std::vector<double>;
W dot(const V&a,const V&b){W r=0;for(std::size_t i=0;i<a.size();++i)r+=static_cast<W>(a[i])*b[i];return r;}
W norm(const V&a){return std::sqrt(dot(a,a));}
double cast(W x){const auto y=static_cast<double>(x);if(!std::isfinite(y))throw std::overflow_error("Scalar sensitivity nonfinite result");return y;}
linalg::CsrMatrix derivative_mass(const ScalarCavityProblem2D&p,const ScalarCavityMatrices2D&a,std::span<const double>d){
 const auto n=a.free_nodes.size();std::vector<std::size_t> map(p.mesh.nodes.size(),n);
 for(std::size_t i=0;i<n;++i)map[a.free_nodes[i]]=i;
 std::vector<linalg::Triplet> entries;
 for(std::size_t e=0;e<p.mesh.elements.size();++e){
  const auto t=p.mesh.elements[e];const auto x=p.mesh.nodes[t[0]],y=p.mesh.nodes[t[1]],z=p.mesh.nodes[t[2]];
  const W ax=(static_cast<W>(y.x)-x.x)/a.length_scale_m,ay=(static_cast<W>(y.y)-x.y)/a.length_scale_m;
  const W bx=(static_cast<W>(z.x)-x.x)/a.length_scale_m,by=(static_cast<W>(z.y)-x.y)/a.length_scale_m;
  const W area=std::abs(ax*by-ay*bx)/2;
  for(unsigned i=0;i<3;++i)if(map[t[i]]<n)for(unsigned j=0;j<3;++j)if(map[t[j]]<n)
   entries.push_back({map[t[i]],map[t[j]],cast(area*d[e]*(i==j?1.L/6:1.L/12))});
 }
 return linalg::CsrMatrix::from_triplets(n,n,entries);
}
}
ScalarCavitySensitivity2D scalar_optical_cavity_sensitivity_2d(
 const ScalarCavityProblem2D&p,std::span<const double>d,std::size_t selected,const ScalarCavitySensitivityOptions2D&o){
 if(p.mesh.nodes.size()>8192||p.mesh.elements.size()>16384||d.size()!=p.mesh.elements.size()||!std::isfinite(o.relative_cluster_gap)||o.relative_cluster_gap<1e-10||o.relative_cluster_gap>.5||
    !(o.maximum_original_residual>0&&o.maximum_original_residual<=1e-5)||
    !(o.maximum_mass_orthogonality_error>0&&o.maximum_mass_orthogonality_error<=1e-5))
  throw std::invalid_argument("Invalid scalar cavity sensitivity options");
 for(auto x:d)if(!std::isfinite(x))throw std::invalid_argument("Nonfinite permittivity derivative");
 auto a=assemble_scalar_optical_cavity_2d(p);const auto n=a.free_nodes.size();
 if(n>256||selected>=n)throw std::invalid_argument("Scalar sensitivity dense dimension or selected ordinal outside limits");
 auto D=derivative_mass(p,a,d);
 auto eig=linalg::solve_symmetric_generalized_eigen(a.stiffness,a.mass,o.eigen);ScalarCavitySensitivity2D out;out.free_nodes=a.free_nodes;
 if(!eig.converged||eig.eigenpairs.size()!=n)return out;
 std::vector<V> U,MU,DU;V lam;std::vector<W> S(n*n);
 for(auto&e:eig.eigenpairs){
  if(!(e.eigenvalue>0.)||!std::isfinite(e.eigenvalue))return out;
  auto u=std::move(e.eigenvector);auto m=a.mass.multiply(u),k=a.stiffness.multiply(u);const W mass=dot(u,m);
  if(!(mass>0.))return out;
  const double scale=cast(1/std::sqrt(mass));for(double& x:u)x*=scale;
  m=a.mass.multiply(u);k=a.stiffness.multiply(u);const W l=dot(u,k)/dot(u,m);if(!(l>0))return out;
  W r=0;for(std::size_t i=0;i<n;++i)r=std::hypot(r,static_cast<W>(k[i])-l*m[i]);
  const double relative=cast(r/(norm(k)+l*norm(m)));out.maximum_original_residual=std::max(out.maximum_original_residual,relative);
  out.mass_orthogonality_error=std::max(out.mass_orthogonality_error,cast(std::abs(dot(u,m)-1)));
  for(const auto&v:U)out.mass_orthogonality_error=std::max(out.mass_orthogonality_error,cast(std::abs(dot(v,m))));
  lam.push_back(cast(l));DU.push_back(D.multiply(u));MU.push_back(std::move(m));U.push_back(std::move(u));
 }
 // Sort Rayleigh re-evaluated values (minor swaps can occur in a repeated eigenspace).
 std::vector<std::size_t> order(n);for(std::size_t i=0;i<n;++i)order[i]=i;
 std::stable_sort(order.begin(),order.end(),[&](auto i,auto j){return lam[i]<lam[j];});
 auto oldU=std::move(U),oldM=std::move(MU),oldD=std::move(DU);auto oldL=std::move(lam);
 U.clear();MU.clear();DU.clear();lam.clear();
 for(auto i:order){U.push_back(std::move(oldU[i]));MU.push_back(std::move(oldM[i]));DU.push_back(std::move(oldD[i]));lam.push_back(oldL[i]);}
 out.scaled_eigenvalues=lam;
 if(out.maximum_original_residual>o.maximum_original_residual||out.mass_orthogonality_error>o.maximum_mass_orthogonality_error)return out;
 for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<=i;++j)S[i*n+j]=S[j*n+i]=(dot(U[i],DU[j])+dot(U[j],DU[i]))/2;
 // Widen numerical clustering by measured residual margin. This is an
 // abstention rule, not a proven eigenvalue interval or inertia count.
 const W threshold=std::max(static_cast<W>(o.relative_cluster_gap),64.L*out.maximum_original_residual);
 const auto gap=[&](std::size_t i,std::size_t j){return std::abs(static_cast<W>(lam[j])-lam[i])/std::max(lam[i],lam[j]);};
 std::size_t first=selected,last=selected;
 while(first&&gap(first-1,first)<=threshold)--first;
 while(last+1<n&&gap(last,last+1)<=threshold)++last;
 W external=1;bool has_external=false;
 if(first){external=std::min(external,gap(first-1,first));has_external=true;}
 if(last+1<n){external=std::min(external,gap(last,last+1));has_external=true;}
 if(has_external&&!(external>threshold))return out;
 out.minimum_external_relative_gap=has_external?cast(external):0.;
 std::vector<W>P(n*n),dP(n*n);
 W centroid=0.,derivative=0.;
 for(std::size_t i=first;i<=last;++i){
  out.cluster_mode_indices.push_back(i);centroid+=lam[i];const W lp=-static_cast<W>(lam[i])*S[i*n+i];derivative+=lp;
  std::vector<W> v(n),r(n);
  for(std::size_t j=0;j<n;++j)if(j<first||j>last){
   // c_ji = lambda_i u_j^T D u_i / (lambda_j-lambda_i).
   // Cross-cluster projector derivative includes the varying mass term:
   // B_ji=c_ji and B_ij=c_ji+S_ij.
   const W c=static_cast<W>(lam[i])*S[j*n+i]/(static_cast<W>(lam[j])-lam[i]);
   for(std::size_t z=0;z<n;++z){v[z]+=c*U[j][z];r[z]+=(c+S[i*n+j])*MU[j][z];}
  }
  for(std::size_t q=0;q<n;++q)for(std::size_t z=0;z<n;++z){
   P[q*n+z]+=static_cast<W>(U[i][q])*MU[i][z];
   dP[q*n+z]+=v[q]*MU[i][z]+static_cast<W>(U[i][q])*r[z];
  }
  if(first==last){
   out.separated_scaled_eigenvalue_derivative=cast(lp);
   out.separated_frequency_derivative_hz=cast(299792458.L/(4*std::numbers::pi_v<W>*a.length_scale_m)*lp/std::sqrt(static_cast<W>(lam[i])));
   V du(n);out.separated_field.assign(p.mesh.nodes.size(),0.);out.separated_field_derivative=out.separated_field;
   for(std::size_t z=0;z<n;++z){du[z]=cast(v[z]-.5L*S[i*n+i]*U[i][z]);out.separated_field[a.free_nodes[z]]=U[i][z];out.separated_field_derivative[a.free_nodes[z]]=du[z];}
   auto kdu=a.stiffness.multiply(du),mdu=a.mass.multiply(du);W rr=0,den=0;
   for(std::size_t z=0;z<n;++z){
    const W rhs=lp*MU[i][z]+static_cast<W>(lam[i])*DU[i][z];
    const W l=static_cast<W>(kdu[z])-static_cast<W>(lam[i])*mdu[z];
    rr=std::hypot(rr,l-rhs);den=std::hypot(den,std::abs(static_cast<W>(kdu[z]))+std::abs(static_cast<W>(lam[i])*mdu[z])+std::abs(lp*MU[i][z])+std::abs(static_cast<W>(lam[i])*DU[i][z]));
   }
   out.separated_derivative_residual=cast(rr/std::max(den,1e-300L));
   out.normalization_derivative_defect=cast(std::abs(2*dot(U[i],mdu)+S[i*n+i]));
  }
 }
 const W count=last-first+1;out.centroid_scaled_eigenvalue=cast(centroid/count);out.centroid_derivative=cast(derivative/count);
 out.projector.reserve(n*n);out.projector_derivative.reserve(n*n);
 for(auto v:P)out.projector.push_back(cast(v));
 for(auto v:dP)out.projector_derivative.push_back(cast(v));
 W err=0,mag=0;
 // P^2=P implies P P'+P'P=P'. Independent dense identity audit.
 for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j){
  W z=-dP[i*n+j];for(std::size_t k=0;k<n;++k)z+=P[i*n+k]*dP[k*n+j]+dP[i*n+k]*P[k*n+j];
  err+=z*z;mag+=dP[i*n+j]*dP[i*n+j];
 }
 out.projector_derivative_identity_defect=cast(std::sqrt(err)/std::max(1.L,std::sqrt(mag)));
 out.status=first==last?ScalarCavitySensitivityStatus2D::SeparatedMode:ScalarCavitySensitivityStatus2D::ClusterOnly;
 return out;
}
}
