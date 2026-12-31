#include "toxal/linalg/recycled_coarse_cg.hpp"
#include "cg_preconditioner.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {
namespace {
using V=std::vector<double>;using B=std::vector<V>;using W=long double;
double checked(W v){auto d=static_cast<double>(v);if(!std::isfinite(d))throw std::overflow_error("Recycled coarse numerical range.");return d;}
bool finite(std::span<const double> x){return std::all_of(x.begin(),x.end(),[](double v){return std::isfinite(v);});}
W dot(std::span<const double>a,std::span<const double>b){W s=0.;for(std::size_t i=0;i<a.size();++i)s+=static_cast<W>(a[i])*b[i];return s;}
W norm(std::span<const double>x){W s=0.;for(double v:x)s=std::hypot(s,static_cast<W>(v));return s;}
std::size_t packed(std::size_t i,std::size_t j){return i*(i+1)/2+j;}
}
struct RecycledCoarseCg::Impl {
 CsrMatrix A;RecycledCoarseCgOptions o;
 B Z,AZ;std::vector<W> L;
 V diagonal;std::optional<IncompleteCholesky0> ic0;
 std::size_t builds{};
 Impl(const CsrMatrix&a,const RecycledCoarseCgOptions& opt):A(a),o(opt){
  if(A.rows()==0||A.rows()!=A.columns()||o.maximum_dimension==0||o.maximum_dimension>64||
     !std::isfinite(o.relative_independence_tolerance)||o.relative_independence_tolerance<=0.||o.relative_independence_tolerance>=1.||
     (o.base_preconditioner!=PreconditionerType::None&&o.base_preconditioner!=PreconditionerType::Jacobi&&o.base_preconditioner!=PreconditionerType::IncompleteCholesky0))
   throw std::invalid_argument("Invalid recycled CG matrix/options.");
  A.for_each_nonzero([&](auto i,auto j,double x){if(!std::isfinite(x)||x!=A.at(j,i))throw std::invalid_argument("Recycled CG requires exact symmetric finite coefficients.");});
  diagonal=A.diagonal();for(auto d:diagonal)if(!std::isfinite(d)||!(d>0.))throw std::invalid_argument("Recycled CG requires positive diagonal.");
  if(o.base_preconditioner==PreconditionerType::IncompleteCholesky0)ic0.emplace(A);
 }
 V base(std::span<const double> r)const{
  if(ic0)return ic0->apply(r);
  V v(r.begin(),r.end());
  if(o.base_preconditioner==PreconditionerType::Jacobi)for(std::size_t i=0;i<v.size();++i)v[i]/=diagonal[i];
  if(!finite(v))throw std::overflow_error("Recycled base inverse overflow.");return v;
 }
 std::vector<W> coefficient(const B& columns,std::span<const double> r)const{
  const auto m=Z.size();std::vector<W> c(m);
  for(std::size_t i=0;i<m;++i){W v=dot(columns[i],r);for(std::size_t j=0;j<i;++j)v-=L[packed(i,j)]*c[j];c[i]=v/L[packed(i,i)];}
  for(std::size_t i=m;i-->0;){for(std::size_t j=i+1;j<m;++j)c[i]-=L[packed(j,i)]*c[j];c[i]/=L[packed(i,i)];}
  return c;
 }
 V apply(std::span<const double> r)const{
  if(r.size()!=A.rows()||!finite(r))throw std::invalid_argument("Invalid recycled inverse RHS.");
  if(Z.empty())return base(r);
  const auto c=coefficient(Z,r);V projected(r.size()),q(r.size());
  for(std::size_t i=0;i<r.size();++i){
   W a=0.,b=0.;for(std::size_t j=0;j<Z.size();++j){a+=c[j]*AZ[j][i];b+=c[j]*Z[j][i];}
   projected[i]=checked(static_cast<W>(r[i])-a);q[i]=checked(b);
  }
  auto z=base(projected);const auto c2=coefficient(AZ,z);
  for(std::size_t i=0;i<r.size();++i){W s=0.;for(std::size_t j=0;j<Z.size();++j)s+=c2[j]*Z[j][i];
   z[i]=checked(static_cast<W>(q[i])+z[i]-s);}
  return z;
 }
};
RecycledCoarseCg::RecycledCoarseCg(const CsrMatrix&a,const RecycledCoarseCgOptions&o):impl_(std::make_unique<Impl>(a,o)){}
RecycledCoarseCg::~RecycledCoarseCg()=default;
RecycledCoarseCg::RecycledCoarseCg(RecycledCoarseCg&&) noexcept=default;
RecycledCoarseCg& RecycledCoarseCg::operator=(RecycledCoarseCg&&) noexcept=default;
RecycledCoarseAugmentResult RecycledCoarseCg::augment(std::span<const V> vectors){
 if(!impl_)throw std::logic_error("Moved-from recycled CG.");
 auto& h=*impl_;
 // Validate ALL candidate vectors before staging; invalid later candidate
 // cannot silently publish an earlier accepted vector.
 for(const auto& v:vectors)if(v.size()!=h.A.rows()||!finite(v))throw std::invalid_argument("Invalid recycled basis vector.");
 auto staged=h.Z;RecycledCoarseAugmentResult out;
 for(const auto& v:vectors){
  if(staged.size()>=h.o.maximum_dimension){++out.capacity_rejected;continue;}
  double s=0.;for(auto x:v)s=std::max(s,std::abs(x));
  if(!(s>0.)){++out.dependent;continue;}
  V x;for(auto q:v)x.push_back(q/s);const auto original=norm(x);
  for(unsigned pass=0;pass<2;++pass)for(const auto& z:staged){auto a=dot(z,x);for(std::size_t i=0;i<x.size();++i)x[i]=checked(static_cast<W>(x[i])-a*z[i]);}
  const auto n=norm(x);if(n<=h.o.relative_independence_tolerance*original){++out.dependent;continue;}
  if(staged.size()>=h.A.rows()||h.A.rows()>25000000/(staged.size()+1))throw std::length_error("Recycled basis storage limit.");
  for(auto& v:x)v=checked(v/n);staged.push_back(std::move(x));++out.accepted;
 }
 if(out.accepted){
  B az=h.AZ;for(std::size_t j=h.Z.size();j<staged.size();++j)az.push_back(h.A.multiply(staged[j]));
  const auto m=staged.size();std::vector<W> factor(m*(m+1)/2);
  for(std::size_t i=0;i<m;++i)for(std::size_t j=0;j<=i;++j){
   W x=.5L*(dot(staged[i],az[j])+dot(staged[j],az[i]));
   for(std::size_t k=0;k<j;++k)x-=factor[packed(i,k)]*factor[packed(j,k)];
   if(i==j){if(!(x>0.)||!std::isfinite(x))throw std::invalid_argument("Recycled coarse Gram is not SPD.");factor[packed(i,j)]=std::sqrt(x);}
   else factor[packed(i,j)]=x/factor[packed(j,j)];
  }
  // Commit atomically only after all new products and coarse factor succeed.
  h.Z=std::move(staged);h.AZ=std::move(az);h.L=std::move(factor);++h.builds;
 }
 out.dimension=h.Z.size();out.coarse_builds=h.builds;return out;
}
std::vector<double> RecycledCoarseCg::apply_inverse(std::span<const double> rhs)const{
 if(!impl_)throw std::logic_error("Moved-from recycled CG.");return impl_->apply(rhs);
}
RecycledCoarseCgResult RecycledCoarseCg::solve(std::span<const double> rhs,const SolverOptions&o,std::span<const double> initial){
 if(!impl_)throw std::logic_error("Moved-from recycled CG.");
 auto&h=*impl_;if(o.preconditioner!=PreconditionerType::None)throw std::invalid_argument("Recycled CG owns fixed inverse action.");
 RecycledCoarseCgResult r;
 r.solver=detail::solve_cg_with_inverse_action(h.A,rhs,o,{&h,[](void*ctx,std::span<const double>b,std::span<double>z){
  auto v=static_cast<Impl*>(ctx)->apply(b);std::copy(v.begin(),v.end(),z.begin());}},initial,&r.timings);
 auto residual=h.A.multiply(r.solver.solution);for(std::size_t i=0;i<rhs.size();++i)residual[i]=rhs[i]-residual[i];
 r.independently_recomputed_residual_norm=checked(norm(residual));
 r.original_residual_limit=std::max(o.absolute_tolerance,o.relative_tolerance*r.solver.initial_residual_norm);
 r.residual_validated=r.solver.converged&&r.independently_recomputed_residual_norm<=r.original_residual_limit;
 r.coarse_dimension=h.Z.size();r.coarse_builds=h.builds;r.base_factor_builds=h.ic0?1:0;
 // Counts binary64-equivalent slots; long-double factor reported conservatively.
 r.stored_coarse_doubles=2*h.A.rows()*h.Z.size()+h.L.size()*((sizeof(W)+sizeof(double)-1)/sizeof(double));
 return r;
}
}
