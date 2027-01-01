#include "toxal/linalg/passive_graph_sensitivity.hpp"
#include <cmath>
#include <algorithm>
#include <stdexcept>
namespace toxal::linalg {
namespace {
bool convert(long double x,double& y){y=static_cast<double>(x);return std::isfinite(x)&&std::isfinite(y)&&(x==0||y!=0);}
bool product(long double a,long double b,double& value){auto p=a*b;return (a==0||b==0||p!=0)&&convert(p,value);}
GraphSensitivityStatus map_status(KronStatus s){
 switch(s){
 case KronStatus::Ungrounded:return GraphSensitivityStatus::Ungrounded;
 case KronStatus::WorkBudget:return GraphSensitivityStatus::WorkBudget;
 case KronStatus::FillBudget:return GraphSensitivityStatus::FillBudget;
 default:return GraphSensitivityStatus::Unrepresentable;
 }
}
// Forward load elimination then reverse triangular substitution. Factor stores
// positive weights g/p and pivot p; no repeated numerical factorization.
bool solve_rhs(const KronResult& factor,std::span<const double> b,std::vector<long double>& x){
 std::vector<long double> rhs(b.begin(),b.end());x.resize(rhs.size());
 for(const auto& step:factor.reverse_recipe){
  auto q=rhs[step.node];x[step.node]=q/step.pivot;
  if(!std::isfinite(x[step.node])||(q!=0&&x[step.node]==0))return false;
  for(auto [j,w]:step.weights){
   auto dq=w*q;if(q!=0&&dq==0)return false;
   rhs[j]+=dq;if(!std::isfinite(rhs[j]))return false;
  }
 }
 for(auto it=factor.reverse_recipe.rbegin();it!=factor.reverse_recipe.rend();++it){
  auto& value=x[it->node];
  for(auto [j,w]:it->weights)value+=w*x[j];
  if(!std::isfinite(value))return false;
 }
 return true;
}
bool export_vector(std::span<const long double> x,std::vector<double>& y){
 y.resize(x.size());for(std::size_t i=0;i<x.size();++i)if(!convert(x[i],y[i]))return false;
 return true;
}
double residual(std::span<const double>s,std::span<const PassiveGraphLink>e,std::span<const double>b,std::span<const double>x){
 std::vector<long double> r(x.size()),d(x.size());
 for(std::size_t i=0;i<x.size();++i){auto f=(long double)s[i]*x[i];r[i]=f-b[i];d[i]=std::abs(f)+std::abs((long double)b[i]);}
 for(auto l:e){auto f=(long double)l.conductance*((long double)x[l.a]-x[l.b]);r[l.a]+=f;r[l.b]-=f;
  // Standard |L||x|+|b| scale, using the original graph without assembling.
  auto a=(long double)l.conductance*(std::abs((long double)x[l.a])+std::abs((long double)x[l.b]));d[l.a]+=a;d[l.b]+=a;}
 long double m=0;
 for(std::size_t i=0;i<x.size();++i){if(!std::isfinite(r[i])||!std::isfinite(d[i]))return INFINITY;if(d[i]>0)m=std::max(m,std::abs(r[i])/d[i]);else if(r[i]!=0)return INFINITY;}
 return static_cast<double>(m);
}
}
GraphSensitivityResult passive_graph_sensitivity(std::span<const double>s,std::span<const PassiveGraphLink>e,
 std::span<const double>q,std::span<const double>c,const GraphSensitivityOptions&o){
 const auto n=s.size();
 if(q.size()!=n||c.size()!=n||!std::isfinite(o.relative_residual_tolerance)||o.relative_residual_tolerance<0)throw std::invalid_argument("invalid sensitivity options/dimensions");
 for(auto v:q)if(!std::isfinite(v))throw std::invalid_argument("invalid sensitivity source");
 for(auto v:c)if(!std::isfinite(v))throw std::invalid_argument("invalid functional");
 GraphSensitivityResult result;
 std::size_t total=0;
 auto fail=[&](GraphSensitivityStatus why){GraphSensitivityResult r;r.status=why;r.factor_work=result.factor_work;r.total_work=total;r.factor_peak_edges=result.factor_peak_edges;r.primal_relative_residual=result.primal_relative_residual;r.adjoint_relative_residual=result.adjoint_relative_residual;return r;};
 auto spend=[&](std::size_t count){if(count>o.maximum_total_work-total)return false;total+=count;return true;};
 if(!spend(n)||!spend(e.size()))return fail(GraphSensitivityStatus::WorkBudget);
 auto fo=o.factor;fo.maximum_work=std::min(fo.maximum_work,o.maximum_total_work-total);
 auto factor=reduce_passive_graph(s,e,std::vector<double>(n),{},fo);
 result.factor_work=factor.work;result.factor_peak_edges=factor.peak_edges;
 if(!spend(factor.work))return fail(GraphSensitivityStatus::WorkBudget);
 if(factor.status!=KronStatus::Reduced)return fail(map_status(factor.status));
 // Ledger charges the actual two forward/reverse sweeps and node/edge
 // operations for gradient assembly, field conversion and residual checks.
 for(int i=0;i<2;++i)for(const auto& step:factor.reverse_recipe)
  if(!spend(1)||!spend(step.weights.size())||!spend(step.weights.size()))return fail(GraphSensitivityStatus::WorkBudget);
 for(int i=0;i<5;++i)if(!spend(n)||!spend(e.size()))return fail(GraphSensitivityStatus::WorkBudget);
 std::vector<long double>x,y;
 if(!solve_rhs(factor,q,x)||!solve_rhs(factor,c,y)||!export_vector(x,result.primal)||!export_vector(y,result.adjoint))return fail(GraphSensitivityStatus::Unrepresentable);
 result.primal_relative_residual=residual(s,e,q,result.primal);result.adjoint_relative_residual=residual(s,e,c,result.adjoint);
 if(!std::isfinite(result.primal_relative_residual)||!std::isfinite(result.adjoint_relative_residual))return fail(GraphSensitivityStatus::Unrepresentable);
 if(result.primal_relative_residual>o.relative_residual_tolerance||result.adjoint_relative_residual>o.relative_residual_tolerance)return fail(GraphSensitivityStatus::ResidualScreen);
 long double objective=0;result.sink_derivative.resize(n);result.source_derivative=result.adjoint;
 for(std::size_t i=0;i<n;++i){auto term=(long double)c[i]*x[i];if(c[i]!=0&&x[i]!=0&&term==0)return fail(GraphSensitivityStatus::Unrepresentable);objective+=term;if(!product(-x[i],y[i],result.sink_derivative[i]))return fail(GraphSensitivityStatus::Unrepresentable);}
 if(!convert(objective,result.functional))return fail(GraphSensitivityStatus::Unrepresentable);
 result.edge_derivative.resize(e.size());for(std::size_t k=0;k<e.size();++k){
  auto l=e[k];if(!product(-(x[l.a]-x[l.b]),y[l.a]-y[l.b],result.edge_derivative[k]))return fail(GraphSensitivityStatus::Unrepresentable);
 }
 result.total_work=total;result.status=GraphSensitivityStatus::Available;return result;
}
}
