#include "toxal/fem/mesh_refinement_3d.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
using namespace toxal::fem;
int main(){
    const auto tiny=std::ldexp(1.,-100);
    const auto a=mark_dorfler_elements_3d(std::array{1.,tiny},1.);
    const auto b=mark_dorfler_elements_3d(std::array{1.,1.,tiny},0.5);
    const auto c=mark_dorfler_elements_3d(std::array{1.,std::numeric_limits<double>::denorm_min()},1.);
    std::cout<<"theta1,"<<a.size()<<"\ntheta_half,"<<b.size()<<"\ntheta1_subnormal,"<<c.size()<<'\n';
    const auto box=make_box_mesh_3d(0,1,0,1,0,1,1,1,1);
    const std::array<double,6> indicators{1,1,tiny,0,0,0};
    const auto r=refine_tetrahedra_by_indicators_3d(box.mesh,indicators,.5,box.boundary_faces);
    std::cout<<"actual_refinement,"<<r.marked_elements.size()<<','<<r.refinement.mesh.nodes.size()<<','<<r.refinement.mesh.elements.size()<<'\n';
}
