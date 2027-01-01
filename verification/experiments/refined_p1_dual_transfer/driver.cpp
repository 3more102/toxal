#include "toxal/fem/refined_p1_dual_transfer.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
using namespace toxal::fem;
void list(const std::vector<double>& x){for(std::size_t i=0;i<x.size();++i)std::cout<<(i?";":"")<<x[i];}
void edges(const std::vector<RefinedP1Edge>& p){for(std::size_t i=0;i<p.size();++i)std::cout<<(i?";":"")<<p[i][0]<<':'<<p[i][1];}
int main(){
 std::mt19937_64 rng(20270101);
 std::cout<<std::setprecision(17)<<"id,coarse_count,edges,coarse_value,fine_load,prolongated,restricted\n";
 const auto rect=make_rectangle_mesh_2d(0,1,0,1,1,1);
 const auto r2=refine_triangles_uniformly_2d(rect.mesh,rect.boundary_edges);
 const auto box=make_box_mesh_3d(0,1,0,1,0,1,1,1,1);
 const auto r3=refine_tetrahedra_uniformly_3d(box.mesh,box.boundary_faces);
 const auto ra=refine_tetrahedra_adaptively_3d(box.mesh,std::array<std::size_t,1>{0},box.boundary_faces);
 for(int k=0;k<180;++k){
   const auto n=k%3==0?r2.coarse_node_count:k%3==1?r3.coarse_node_count:ra.coarse_node_count;
   const auto& e=k%3==0?r2.midpoint_parent_edges:k%3==1?r3.midpoint_parent_edges:ra.midpoint_parent_edges;
   std::vector<double> coarse(n),fine(n+e.size());
   for(auto& x:coarse){
       const int exp=static_cast<int>(rng()%2098)-1074;
       x=std::ldexp(rng()%2?1.:-1.,exp);
   }
   for(auto& x:fine){
       const int exp=static_cast<int>(rng()%1975)-1074;
       x=std::ldexp(rng()%2?1.:-1.,exp);
   }
   if(k%11==0)for(auto& x:coarse)x=std::numeric_limits<double>::denorm_min();
   if(k%13==0)for(auto& x:fine)x=std::numeric_limits<double>::denorm_min();
   const auto pro=k%3==0?prolongate_p1_uniform_2d(r2,coarse):k%3==1?prolongate_p1_refined_3d(r3,coarse):prolongate_p1_refined_3d(ra,coarse);
   const auto res=k%3==0?restrict_refined_p1_dual_load(r2,fine):k%3==1?restrict_refined_p1_dual_load(r3,fine):restrict_refined_p1_dual_load(ra,fine);
   std::cout<<k<<','<<n<<',';edges(e);std::cout<<',';list(coarse);std::cout<<',';list(fine);std::cout<<',';list(pro);std::cout<<',';list(res);std::cout<<'\n';
 }
}
