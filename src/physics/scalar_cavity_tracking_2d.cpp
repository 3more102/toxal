#include "toxal/physics/scalar_cavity_tracking_2d.hpp"
#include "toxal/linalg/symmetric_eigen.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
namespace toxal::optics {
namespace {
using V=std::vector<double>;using B=std::vector<V>;
bool positive(double x){return std::isfinite(x)&&x>0.;}
double narrow(long double x){auto y=static_cast<double>(x);if(!std::isfinite(y))throw std::overflow_error("Scalar cavity tracking numerical range.");return y;}
long double dot(const V&a,const V&b){long double z=0.;for(std::size_t i=0;i<a.size();++i)z+=static_cast<long double>(a[i])*b[i];return z;}
void same(const fem::TriangleMesh2D&a,const fem::TriangleMesh2D&b){
 if(a.nodes.size()!=b.nodes.size()||a.elements!=b.elements)throw std::invalid_argument("Scalar cavity tracking requires identical mesh.");
 for(std::size_t i=0;i<a.nodes.size();++i)if(a.nodes[i].x!=b.nodes[i].x||a.nodes[i].y!=b.nodes[i].y)throw std::invalid_argument("Scalar cavity tracking requires identical coordinates.");
}
struct Audited { std::vector<ScalarCavityTrackingModeAudit2D> audit;B field;bool resolved{true}; };
Audited audit(const ScalarCavityMatrices2D& a,const ScalarCavityResult2D&r,std::size_t n,double tol){
 Audited out;out.resolved=r.converged;
 const auto diag=a.mass.diagonal();std::vector<bool> free(n);for(auto i:a.free_nodes)free[i]=true;
 for(const auto& m:r.modes){
  if(m.nodal_field.size()!=n||!positive(m.scaled_eigenvalue))throw std::invalid_argument("Invalid scalar cavity mode for tracking.");
  double scale=0.;for(std::size_t i=0;i<n;++i){const auto x=m.nodal_field[i];if(!std::isfinite(x)||(!free[i]&&x!=0.))throw std::invalid_argument("Invalid scalar cavity mode field/boundary.");scale=std::max(scale,std::abs(x));}
  if(!(scale>0.))throw std::invalid_argument("Zero scalar cavity tracking field.");
  V x;for(auto i:a.free_nodes)x.push_back(m.nodal_field[i]/scale);
  const auto k=a.stiffness.multiply(x),q=a.mass.multiply(x);const auto mass=dot(x,q);
  if(!(mass>0.))throw std::invalid_argument("Invalid scalar cavity tracking mass.");
  const long double lambda=m.scaled_eigenvalue;
  long double rn=0.,kn=0.,mn=0.,dist=0.;
  for(std::size_t i=0;i<x.size();++i){const long double z=static_cast<long double>(k[i])-lambda*q[i];rn=std::hypot(rn,z);kn=std::hypot(kn,static_cast<long double>(k[i]));mn=std::hypot(mn,lambda*q[i]);dist=std::hypot(dist,std::sqrt(2.L/diag[i])*z);}
  const double relative=narrow(rn/(kn+mn)),bound=narrow(dist/std::sqrt(mass));
  out.audit.push_back({relative,bound});out.field.push_back(std::move(x));
  out.resolved=out.resolved&&relative<=tol;
 }
 return out;
}
std::vector<ScalarCavityTrackingGroup2D> groups(const ScalarCavityResult2D&r,const Audited&a,const ScalarCavityTrackingOptions2D&o){
 std::vector<std::size_t> order(r.modes.size());std::iota(order.begin(),order.end(),0);
 std::stable_sort(order.begin(),order.end(),[&](auto i,auto j){return r.modes[i].scaled_eigenvalue<r.modes[j].scaled_eigenvalue;});
 std::vector<ScalarCavityTrackingGroup2D> g;
 for(auto i:order){
  if(!g.empty()){const auto j=g.back().modes.back();const auto x=r.modes[i].scaled_eigenvalue,y=r.modes[j].scaled_eigenvalue;
   if(static_cast<long double>(x)-y<=static_cast<long double>(o.relative_degeneracy_gap)*std::max(x,y)+a.audit[i].eigenvalue_distance_estimate+a.audit[j].eigenvalue_distance_estimate){g.back().modes.push_back(i);continue;}}
  g.push_back({{i},ScalarCavityBranchStatus2D::NoCompatibleGroup});
 }
 if(o.reserve_terminal_guard_mode&&!g.empty())g.back().status=ScalarCavityBranchStatus2D::TerminalGuardGroup;
 return g;
}
struct Basis{B u,mu;};
Basis basis(const linalg::CsrMatrix& mass,const Audited&a,const ScalarCavityTrackingGroup2D&g){
 Basis out;
 for(auto i:g.modes){
  auto x=a.field[i];auto mx=mass.multiply(x);const auto original=dot(x,mx);
  for(unsigned pass=0;pass<2;++pass){for(std::size_t j=0;j<out.u.size();++j){const auto q=dot(out.u[j],mx);for(std::size_t k=0;k<x.size();++k)x[k]=narrow(static_cast<long double>(x[k])-q*out.u[j][k]);}mx=mass.multiply(x);}
  const auto norm=dot(x,mx);if(!(norm>1e-20L*original))throw std::invalid_argument("Linearly dependent scalar cavity tracking subspace.");
  const auto scale=std::sqrt(norm);for(auto&v:x)v=narrow(v/scale);mx=mass.multiply(x);
  out.u.push_back(std::move(x));out.mu.push_back(std::move(mx));
 }
 return out;
}
double score(const Basis&a,const Basis&b){
 const auto n=a.u.size();std::vector<V> C(n,V(n));
 for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j)C[i][j]=narrow(dot(a.u[i],b.mu[j]));
 if(n==1)return std::clamp(C[0][0]*C[0][0],0.,1.);
 std::vector<linalg::Triplet> h,m;
 for(std::size_t i=0;i<n;++i){m.push_back({i,i,1.});for(std::size_t j=0;j<n;++j){long double q=0.;for(std::size_t k=0;k<n;++k)q+=static_cast<long double>(C[k][i])*C[k][j];h.push_back({i,j,narrow(q)});}}
 const auto eig=linalg::solve_symmetric_generalized_eigen(linalg::CsrMatrix::from_triplets(n,n,h),linalg::CsrMatrix::from_triplets(n,n,m));
 if(!eig.converged)throw std::runtime_error("Cavity subspace-angle calculation did not converge.");
 return std::clamp(eig.eigenpairs.front().eigenvalue,0.,1.);
}
struct Assignment{std::vector<std::size_t> col;double score{};};
// Dense bounded Hungarian primal-dual minimization of negative weights.
// Real previous/current group pair can be forbidden; zero-score dummies
// always permit unmatched choices.
Assignment assign(const B&w,std::optional<std::pair<std::size_t,std::size_t>> forbidden={}){
 const auto n=w.size();const auto inf=std::numeric_limits<double>::infinity();
 V u(n+1),v(n+1);std::vector<std::size_t> p(n+1),way(n+1);
 for(std::size_t i=1;i<=n;++i){
  p[0]=i;std::size_t j0=0;V minv(n+1,inf);std::vector<bool> used(n+1);
  do{
   used[j0]=true;const auto i0=p[j0];double delta=inf;std::size_t j1=0;
   for(std::size_t j=1;j<=n;++j)if(!used[j]){
    const bool banned=forbidden&&forbidden->first==i0-1&&forbidden->second==j-1;
    const double cur=(banned?1e6:-w[i0-1][j-1])-u[i0]-v[j];
    if(cur<minv[j]){minv[j]=cur;way[j]=j0;}
    if(minv[j]<delta){delta=minv[j];j1=j;}
   }
   for(std::size_t j=0;j<=n;++j)if(used[j]){u[p[j]]+=delta;v[j]-=delta;}else minv[j]-=delta;
   j0=j1;
  }while(p[j0]!=0);
  do{auto j1=way[j0];p[j0]=p[j1];j0=j1;}while(j0);
 }
 Assignment a;a.col.resize(n);
 for(std::size_t j=1;j<=n;++j)a.col[p[j]-1]=j-1;
 for(std::size_t i=0;i<n;++i){const auto j=a.col[i];if(w[i][j]>0.&&(!forbidden||forbidden->first!=i||forbidden->second!=j))a.score+=w[i][j];}
 return a;
}
}
ScalarCavityTrackingResult2D track_scalar_cavity_modes_2d(const ScalarCavityProblem2D&p,const ScalarCavityResult2D&prev,
 const ScalarCavityProblem2D&q,const ScalarCavityResult2D&curr,const ScalarCavityTrackingOptions2D&o){
 if(!positive(o.minimum_squared_principal_overlap)||o.minimum_squared_principal_overlap>1.||
    !positive(o.minimum_assignment_margin)||o.minimum_assignment_margin>1.||
    !positive(o.relative_degeneracy_gap)||!positive(o.maximum_action_residual)||
    prev.modes.size()>64||curr.modes.size()>64)
  throw std::invalid_argument("Invalid scalar cavity tracking options.");
 same(p.mesh,q.mesh);const auto pa=assemble_scalar_optical_cavity_2d(p),qa=assemble_scalar_optical_cavity_2d(q);
 ScalarCavityTrackingResult2D out;
 auto a=audit(pa,prev,p.mesh.nodes.size(),o.maximum_action_residual),b=audit(qa,curr,q.mesh.nodes.size(),o.maximum_action_residual);
 out.previous_audits=a.audit;out.current_audits=b.audit;
 out.inputs_resolved=a.resolved&&b.resolved&&!prev.modes.empty()&&!curr.modes.empty();
 if(!out.inputs_resolved)return out;
 out.previous_groups=groups(prev,a,o);out.current_groups=groups(curr,b,o);
 ScalarCavityProblem2D geometric=p;geometric.cell_relative_permittivity.assign(p.mesh.elements.size(),1.);
 const auto metric=assemble_scalar_optical_cavity_2d(geometric).mass;
 const auto n=out.previous_groups.size(),m=out.current_groups.size();
 std::vector<Basis> prev_basis,curr_basis;
 for(auto&g:out.previous_groups)prev_basis.push_back(basis(metric,a,g));
 for(auto&g:out.current_groups)curr_basis.push_back(basis(metric,b,g));
 B weights(n+m,V(n+m)); // all dummy choices have zero score
 for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<m;++j){
  const auto&x=out.previous_groups[i];const auto&y=out.current_groups[j];
  weights[i][j]=-1e6;
  if(x.status==ScalarCavityBranchStatus2D::TerminalGuardGroup||y.status==ScalarCavityBranchStatus2D::TerminalGuardGroup||x.modes.size()!=y.modes.size())continue;
  const auto s=score(prev_basis[i],curr_basis[j]);const bool valid=s>=o.minimum_squared_principal_overlap;
  out.candidates.push_back({i,j,s,valid});
  if(valid){weights[i][j]=s;out.previous_groups[i].status=ScalarCavityBranchStatus2D::AmbiguousAssignment;out.current_groups[j].status=ScalarCavityBranchStatus2D::AmbiguousAssignment;}
 }
 const auto best=assign(weights);out.optimal_assignment_score=best.score;
 for(std::size_t i=0;i<n;++i){
  const auto j=best.col[i];if(j>=m||weights[i][j]<=0.)continue;
  const auto alternative=assign(weights,std::pair{i,j});
  const double margin=std::max(0.,best.score-alternative.score);
  out.provisional_assignments.push_back({i,j,weights[i][j],margin});
  if(margin>o.minimum_assignment_margin){
   out.previous_groups[i].status=ScalarCavityBranchStatus2D::Matched;
   out.current_groups[j].status=ScalarCavityBranchStatus2D::Matched;
   out.matches.push_back({i,j,weights[i][j],margin});
  }
 }
 return out;
}
}
