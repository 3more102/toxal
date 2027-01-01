#include "toxal/fem/mesh_refinement_2d.hpp"
#include "toxal/fem/mesh_refinement_3d.hpp"
#include <algorithm>
#include <array>
#include <iostream>
#include <limits>
using namespace toxal::fem;
int main(){
 const double t=std::numeric_limits<double>::denorm_min();
 const auto rect=make_rectangle_mesh_2d(0,1,0,1,1,1);
 const auto a=refine_triangles_uniformly_2d(rect.mesh,rect.boundary_edges);
 const auto va=prolongate_p1_uniform_2d(a,std::vector<double>(a.coarse_node_count,t));
 const auto box=make_box_mesh_3d(0,1,0,1,0,1,1,1,1);
 const auto b=refine_tetrahedra_uniformly_3d(box.mesh,box.boundary_faces);
 const auto vb=prolongate_p1_refined_3d(b,std::vector<double>(b.coarse_node_count,t));
 const auto c=refine_tetrahedra_adaptively_3d(box.mesh,std::array<std::size_t,1>{0},box.boundary_faces);
 const auto vc=prolongate_p1_refined_3d(c,std::vector<double>(c.coarse_node_count,t));
 for(const auto& [name,v]:{std::pair{"2d_uniform",va},std::pair{"3d_uniform",vb},std::pair{"3d_adaptive",vc}}){
   std::cout<<name<<','<<v.size()<<','<<std::count(v.begin(),v.end(),t)<<','<<std::count(v.begin(),v.end(),0.)<<'\n';
 }
}
