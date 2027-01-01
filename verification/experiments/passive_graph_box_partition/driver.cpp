#include "toxal/linalg/passive_graph_box_partition.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::linalg;
int main(){
 std::cout<<std::setprecision(17);
 for(int kind=0;kind<3;++kind)for(int n:{2,3,5,8})for(double width:{.125,1.,2.})for(double scale:{1e-30,1.,1e30}){
  std::vector<GraphBoxInterval>s(n),q(n);std::vector<GraphBoxLink>e;
  for(int i=0;i<n;++i){
   auto si=(i==0||kind==2)?scale*(1+i%3):0;
   s[i]={si,si*(1+width)};
   auto qi=scale*((i*7+kind*3)%11-5)*.125;
   q[i]={qi-width*scale*.25,qi+width*scale*.25};
   if(i){auto g=scale*(1+(i*7)%5)*.25;e.push_back({(std::size_t)(kind==1?0:i-1),(std::size_t)i,{g,g*(1+width)}});}
   if(kind==2&&i>=2){auto g=scale*.5;e.push_back({(std::size_t)(i-2),(std::size_t)i,{g,g*(1+width)}});}
  }
  GraphBoxCoverOptions o;o.maximum_boxes=127;o.maximum_depth=5;
  auto direct=enclose_passive_graph_box(s,e,q);auto r=partition_passive_graph_box(s,e,q,o);
  std::cout<<"case,"<<kind<<','<<n<<','<<width<<','<<scale<<','<<static_cast<int>(direct.status)<<','<<static_cast<int>(r.status)<<','<<r.attempted_boxes<<','<<r.certified_boxes<<','<<r.leaves<<','<<r.discarded_subtrees<<','<<r.verification_work<<','<<r.factor_work<<','<<r.reached_limit<<'\n';
  for(int i=0;i<n;++i){std::cout<<"node,"<<i<<','<<s[i].low<<','<<s[i].high<<','<<q[i].low<<','<<q[i].high;
   if(direct.status==GraphBoxStatus::Certified)std::cout<<','<<direct.lower[i]<<','<<direct.upper[i];else std::cout<<",,";
   if(r.status==GraphBoxCoverStatus::Certified)std::cout<<','<<r.lower[i]<<','<<r.upper[i];std::cout<<'\n';}
  for(auto a:e)std::cout<<"edge,"<<a.a<<','<<a.b<<','<<a.conductance.low<<','<<a.conductance.high<<'\n';
  for(std::size_t j=0;j<r.proof_tree.size();++j){auto&a=r.proof_tree[j];std::cout<<"proof,"<<j<<','<<static_cast<int>(a.direct_status)<<','<<static_cast<int>(a.split_kind)<<','<<a.split_index<<','<<a.split_value<<','<<a.left<<','<<a.right<<'\n';
   for(std::size_t i=0;i<a.direct_lower.size();++i)std::cout<<"bound,"<<j<<','<<i<<','<<a.direct_lower[i]<<','<<a.direct_upper[i]<<'\n';}
 }
}
