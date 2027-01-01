#include <toxal/fem/mesh_refinement_3d.hpp>
#include <toxal/fem/refined_p1_dual_transfer.hpp>
#include <vector>
#include <limits>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <algorithm>
using namespace toxal::fem;
template<class V>void seq(const V& v){bool first=true;for(const auto&x:v){if(!first)std::cout<<';';first=false;std::cout<<x;}}
int main(){
 std::cout<<std::setprecision(17)<<"id,theta,indicators,marked,edges,coarse,fine,prolonged,restricted\n";
 std::size_t id=0;
 for(std::size_t nx=1;nx<=4;++nx){
  const auto box=make_box_mesh_3d(0,1,0,1,0,1,nx,1,1);
  auto ne=box.mesh.elements.size();
  for(unsigned pat=0;pat<4;++pat){
   std::vector<double> ind(ne);
   const double tiny=std::numeric_limits<double>::denorm_min();
   for(std::size_t i=0;i<ne;++i){
    if(pat==0)ind[i]=i<2?1.:(i==ne-1?tiny:0.);
    if(pat==1)ind[i]=i%3==0?1.:(i%3==1?std::ldexp(1.,-100):0.);
    if(pat==2)ind[i]=double(i%4+1);
    if(pat==3)ind[i]=i==0?std::numeric_limits<double>::max():(i==ne-1?tiny:0.);
   }
   for(double theta: {0.5,1.0}){
    auto r=refine_tetrahedra_by_indicators_3d(box.mesh,ind,theta,box.boundary_faces);
    auto &q=r.refinement;
    std::vector<double> c(q.coarse_node_count),f(q.mesh.nodes.size());
    for(std::size_t i=0;i<c.size();++i)c[i]=double(int(i%13)-6);
    for(std::size_t i=0;i<f.size();++i)f[i]=double(int(i%11)-5);
    auto p=prolongate_p1_refined_3d(q,c),u=restrict_refined_p1_dual_load(q,f);
    auto constant=prolongate_p1_refined_3d(q,std::vector<double>(c.size(),tiny));
    if(!std::ranges::all_of(constant,[&](double z){return z==tiny;}))return 1;
    std::cout<<id++<<','<<theta<<',';seq(ind);std::cout<<',';seq(r.marked_elements);std::cout<<',';
    bool first=true;for(auto e:q.midpoint_parent_edges){if(!first)std::cout<<';';first=false;std::cout<<e[0]<<':'<<e[1];}
    std::cout<<',';seq(c);std::cout<<',';seq(f);std::cout<<',';seq(p);std::cout<<',';seq(u);std::cout<<'\n';
   }
  }
 }
}
