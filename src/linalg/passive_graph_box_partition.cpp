#include "toxal/linalg/passive_graph_box_partition.hpp"
#include <algorithm>
#include <numeric>
#include <cmath>
#include <stdexcept>
#include <functional>
namespace toxal::linalg {
namespace {
struct Hull {bool complete{};std::vector<double> lo,hi;std::size_t leaves{};};
struct Split {GraphBoxCoordinate kind{};std::size_t index{};double midpoint{};long double score{-1};};
bool valid(GraphBoxInterval p){return std::isfinite(p.low)&&std::isfinite(p.high)&&p.low<=p.high;}
long double maxwidth(const std::vector<double>& lo,const std::vector<double>& hi){
 long double w=0;for(std::size_t i=0;i<lo.size();++i)w=std::max(w,(long double)hi[i]-lo[i]);return w;
}
}
GraphBoxCoverResult partition_passive_graph_box(std::span<const GraphBoxInterval> sink,std::span<const GraphBoxLink> links,
 std::span<const GraphBoxInterval> source,const GraphBoxCoverOptions& o){
 if(sink.empty()||source.size()!=sink.size()||o.maximum_depth>64||!std::isfinite(o.target_maximum_width)||o.target_maximum_width<0)
  throw std::invalid_argument("invalid box cover sizes/options");
 for(auto s:sink)if(!valid(s)||s.low<0)throw std::invalid_argument("invalid sink interval");
 for(auto q:source)if(!valid(q))throw std::invalid_argument("invalid source interval");
 for(auto e:links)if(e.a>=sink.size()||e.b>=sink.size()||e.a==e.b||!valid(e.conductance)||e.conductance.low<0)throw std::invalid_argument("invalid link interval");
 std::vector<GraphBoxInterval>s(sink.begin(),sink.end()),q(source.begin(),source.end());
 std::vector<GraphBoxLink>e(links.begin(),links.end());
 GraphBoxCoverResult result;
 bool budget_hit=false;
 auto choose=[&](bool matrix_only){
  Split best;
  auto test=[&](GraphBoxInterval p,GraphBoxCoordinate kind,std::size_t i){
   double mid=std::midpoint(p.low,p.high);
   if(!(p.low<mid&&mid<p.high))return;
   long double norm=std::max(std::abs((long double)p.low),std::abs((long double)p.high));
   long double score=(long double)p.high/norm-(long double)p.low/norm;
   if(score>best.score)best={kind,i,mid,score};
  };
  for(std::size_t i=0;i<s.size();++i)test(s[i],GraphBoxCoordinate::Sink,i);
  for(std::size_t i=0;i<e.size();++i)test(e[i].conductance,GraphBoxCoordinate::Conductance,i);
  if(!matrix_only||best.score<0)for(std::size_t i=0;i<q.size();++i)test(q[i],GraphBoxCoordinate::Source,i);
  return best;
 };
 auto interval=[&](Split b)->GraphBoxInterval&{
  if(b.kind==GraphBoxCoordinate::Sink)return s[b.index];
  if(b.kind==GraphBoxCoordinate::Conductance)return e[b.index].conductance;
  return q[b.index];
 };
 std::function<Hull(std::size_t)> recurse=[&](std::size_t depth)->Hull{
  if(result.attempted_boxes>=o.maximum_boxes){result.reached_limit=budget_hit=true;return {};}
  ++result.attempted_boxes;
  auto bo=o.box;
  bo.maximum_verification_work=std::min(bo.maximum_verification_work,o.maximum_total_verification_work-result.verification_work);
  // Each T06 call factors at most twice. Half of remaining budget is an
  // intentionally conservative per-factor reservation.
  bo.factor.maximum_work=std::min(bo.factor.maximum_work,(o.maximum_total_factor_work-result.factor_work)/2);
  auto direct=enclose_passive_graph_box(s,e,q,bo);
  result.verification_work+=direct.verification_work;result.factor_work+=direct.factor_work;
  bool cert=direct.status==GraphBoxStatus::Certified;if(cert)++result.certified_boxes;
  if(direct.status==GraphBoxStatus::WorkBudget||direct.status==GraphBoxStatus::FactorUnavailable){
   // FactorUnavailable also includes numerical factor rejection; do not
   // identify it as a budget failure unless reservation is actually exhausted.
   if(direct.status==GraphBoxStatus::WorkBudget||bo.factor.maximum_work<o.box.factor.maximum_work){budget_hit=result.reached_limit=true;}
  }
  std::size_t ix=result.proof_tree.size();result.proof_tree.emplace_back();
  auto& node=result.proof_tree[ix];node.direct_status=direct.status;node.direct_lower=std::move(direct.lower);node.direct_upper=std::move(direct.upper);
  auto direct_hull=[&]()->Hull{
   auto& a=result.proof_tree[ix];
   if(!cert)return {};
   return {true,a.direct_lower,a.direct_upper,1};
  };
  if(direct.status==GraphBoxStatus::Ungrounded)return {};
  if(cert&&maxwidth(node.direct_lower,node.direct_upper)<=o.target_maximum_width)return direct_hull();
  auto b=choose(direct.status==GraphBoxStatus::BarrierUnavailable);
  if(b.score<0)return direct_hull();
  if(depth>=o.maximum_depth||o.maximum_boxes-result.attempted_boxes<2){result.reached_limit=true;if(o.maximum_boxes-result.attempted_boxes<2)budget_hit=true;return direct_hull();}
  auto& p=interval(b);auto original=p;auto left=result.proof_tree.size();
  p.high=b.midpoint;auto l=recurse(depth+1);p=original;
  if(!l.complete){result.proof_tree.resize(ix+1);++result.discarded_subtrees;return direct_hull();}
  auto right=result.proof_tree.size();
  p.low=b.midpoint;auto r=recurse(depth+1);p=original;
  if(!r.complete){result.proof_tree.resize(ix+1);++result.discarded_subtrees;return direct_hull();}
  Hull h;h.complete=true;h.leaves=l.leaves+r.leaves;h.lo.resize(s.size());h.hi.resize(s.size());
  auto& parent=result.proof_tree[ix];
  bool improved=false;
  for(std::size_t i=0;i<s.size();++i){
   h.lo[i]=std::min(l.lo[i],r.lo[i]);h.hi[i]=std::max(l.hi[i],r.hi[i]);
   if(cert){
    h.lo[i]=std::max(h.lo[i],parent.direct_lower[i]);h.hi[i]=std::min(h.hi[i],parent.direct_upper[i]);
    if(h.lo[i]>h.hi[i])throw std::logic_error("inconsistent independent certificates");
    improved|=h.lo[i]>parent.direct_lower[i]||h.hi[i]<parent.direct_upper[i];
   }
  }
  if(cert&&!improved){result.proof_tree.resize(ix+1);++result.discarded_subtrees;return direct_hull();}
  parent.split_kind=b.kind;parent.split_index=b.index;parent.split_value=b.midpoint;parent.left=left;parent.right=right;
  return h;
 };
 auto h=recurse(0);
 if(h.complete){result.status=GraphBoxCoverStatus::Certified;result.lower=std::move(h.lo);result.upper=std::move(h.hi);result.leaves=h.leaves;}
 else{
  bool ung=!result.proof_tree.empty()&&result.proof_tree.front().direct_status==GraphBoxStatus::Ungrounded;
  result.proof_tree.clear();result.status=ung?GraphBoxCoverStatus::Ungrounded:budget_hit?GraphBoxCoverStatus::WorkBudget:GraphBoxCoverStatus::Incomplete;
 }
 return result;
}
}
