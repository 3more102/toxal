#include "toxal/linalg/passive_graph_interval_identification.hpp"
#include "csr_exact_dot.hpp"
#include <numeric>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {
namespace {
struct Term {std::size_t parameter;double left,right;};
struct Row {std::vector<Term> terms;GraphBoxInterval load;};
using Acc=detail::ExactAccumulator;
int sign(const Acc&a,const Acc&b){auto k=detail::differing_limb_end(a,b);return k==0?0:(a[k-1]>b[k-1]?1:-1);}
bool valid(GraphBoxInterval a){return std::isfinite(a.low)&&std::isfinite(a.high)&&a.low<=a.high;}
// True proves that the closed box has no feasible vector for this row.
bool contradiction(const Row&r,std::span<const GraphBoxInterval>b){
 Acc minp{},minn{},maxp{},maxn{};
 for(auto t:r.terms){auto x=b[t.parameter];double lo=t.left>=t.right?x.low:x.high,hi=t.left>=t.right?x.high:x.low;
  detail::add_exact_product(minp,minn,lo,t.left);detail::add_exact_product(minp,minn,-lo,t.right);
  detail::add_exact_product(maxp,maxn,hi,t.left);detail::add_exact_product(maxp,maxn,-hi,t.right);}
 detail::add_exact_product(minp,minn,-1,r.load.high);detail::add_exact_product(maxp,maxn,-1,r.load.low);
 return sign(minp,minn)>0||sign(maxp,maxn)<0;
}
}
IntervalIdentificationResult contract_passive_graph_parameters(std::size_t nodes,std::span<const IdentificationEdge>edges,
 std::span<const std::size_t>sinks,std::span<const GraphBoundedObservation>obs,std::span<const GraphBoxInterval>prior,
 const IntervalIdentificationOptions&o){
 if(!nodes||obs.empty()||prior.empty()||edges.size()>std::numeric_limits<std::size_t>::max()-sinks.size()||prior.size()!=edges.size()+sinks.size())
  throw std::invalid_argument("invalid interval inverse dimensions");
 for(auto a:prior)if(!valid(a)||a.low<0)throw std::invalid_argument("invalid parameter prior");
 for(auto e:edges)if(e.a>=nodes||e.b>=nodes||e.a==e.b)throw std::invalid_argument("invalid inverse edge");
 std::vector<bool> seen(nodes);for(auto i:sinks){if(i>=nodes||seen[i])throw std::invalid_argument("invalid sink index");seen[i]=true;}
 for(auto& ob:obs){
  if(ob.field.size()!=nodes||ob.source.size()!=nodes)throw std::invalid_argument("invalid bounded observation size");
  for(double x:ob.field)if(!std::isfinite(x))throw std::invalid_argument("invalid observed field");
  for(auto q:ob.source)if(!valid(q))throw std::invalid_argument("invalid bounded load");
 }
 IntervalIdentificationResult out;
 if(obs.size()>o.maximum_terms/nodes||edges.size()>(std::numeric_limits<std::size_t>::max()-sinks.size())/2){
  out.status=IntervalIdentificationStatus::BudgetLimited;return out;
 }
 auto term_count=2*edges.size()+sinks.size();
 if(term_count&&obs.size()>o.maximum_terms/term_count){out.status=IntervalIdentificationStatus::BudgetLimited;return out;}
 std::vector<Row> rows(nodes*obs.size());
 for(std::size_t k=0;k<obs.size();++k){
  auto& ob=obs[k];auto offset=k*nodes;
  for(std::size_t i=0;i<nodes;++i)rows[offset+i].load=ob.source[i];
  for(std::size_t j=0;j<edges.size();++j){auto e=edges[j];double a=ob.field[e.a],b=ob.field[e.b];if(a!=b){
   rows[offset+e.a].terms.push_back({j,a,b});rows[offset+e.b].terms.push_back({j,b,a});}}
  for(std::size_t j=0;j<sinks.size();++j){auto i=sinks[j];if(ob.field[i]!=0)rows[offset+i].terms.push_back({edges.size()+j,ob.field[i],0});}
 }
 out.parameters.assign(prior.begin(),prior.end());
 auto checked=[&](std::size_t i,std::span<const GraphBoxInterval>b)->int{
  if(out.row_checks>=o.maximum_row_checks)return -1;
  ++out.row_checks;return contradiction(rows[i],b)?1:0;
 };
 auto limited=[&](){out.status=IntervalIdentificationStatus::BudgetLimited;return out;};
 auto impossible=[&](std::size_t i){out.infeasible_row=i;out.parameters.clear();out.status=IntervalIdentificationStatus::Infeasible;return out;};
 try{
 for(std::size_t pass=0;pass<o.maximum_sweeps;++pass){
  ++out.sweeps;bool changed=false;
  for(std::size_t i=0;i<rows.size();++i){
   int full=checked(i,out.parameters);if(full<0)return limited();if(full>0)return impossible(i);
   for(auto t:rows[i].terms){
    auto& p=out.parameters[t.parameter];
    // Raise lower bound by testing a closed prefix; then lower upper by a suffix.
    for(bool lower:{true,false}){
     double a=p.low,b=p.high;
     for(std::size_t k=0;k<o.bisections_per_side;++k){
      auto mid=std::midpoint(a,b);if(!(a<mid&&mid<b))break;
      auto previous=p;if(lower)p.high=mid;else p.low=mid;
      int reject=checked(i,out.parameters);p=previous;
      if(reject<0)return limited();
      if(reject){
       if(out.proof.size()>=o.maximum_cuts)return limited();
       if(lower){p.low=mid;a=mid;}else{p.high=mid;b=mid;}
       out.proof.push_back({i,t.parameter,lower,mid});changed=true;
      }else{if(lower)b=mid;else a=mid;}
     }
    }
   }
  }
  if(!changed)break;
 }
 // Last row audit catches contradictions propagated from later rows.
 for(std::size_t i=0;i<rows.size();++i){int reject=checked(i,out.parameters);if(reject<0)return limited();if(reject>0)return impossible(i);}
 std::vector<GraphBoxInterval>point;for(auto a:out.parameters){double v=std::midpoint(a.low,a.high);point.push_back({v,v});}
 bool feasible=true;
 for(std::size_t i=0;i<rows.size();++i){int reject=checked(i,point);if(reject<0)return limited();if(reject>0){feasible=false;break;}}
 if(feasible)for(auto p:point)out.feasible_midpoint.push_back(p.low);
 }catch(const std::overflow_error&){out.status=IntervalIdentificationStatus::Unrepresentable;out.parameters.clear();out.proof.clear();return out;}
 return out;
}
}
