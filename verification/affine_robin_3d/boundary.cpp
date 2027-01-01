#include "toxal/fem/affine_robin_operator_3d.hpp"
#include "toxal/fem/simplex_quadrature.hpp"
#include "toxal/fem/triangle_p1.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
int main(){
    using namespace toxal::fem;
    using Clock=std::chrono::steady_clock;
    const std::array<Point3D,3> p{{{0,0,0},{1,0,0},{0,1,0}}};
    const auto local=integrate_affine_robin_face_3d(p,{1,0,0},{1,0,0},{0,0,0});
    double old=0,high=0;
    for(auto q:triangle_face_degree_two_quadrature)old+=q.weight*std::pow(q.shape[0],3);
    for(auto q:triangle_degree_four_quadrature)high+=q.weight*std::pow(triangle_p1_shape_values(q.r,q.s)[0],3);
    std::cout<<std::setprecision(17)<<"native_degree_two_M00,"<<old<<"\nexact_affine_M00,"<<local.matrix[0][0]
      <<"\nnative_degree_four_M00,"<<high<<"\ndegree_two_relative_error,"<<(old/local.matrix[0][0]-1)<<"\n";
    if(std::abs(high-local.matrix[0][0])>1e-14 || std::abs(old/local.matrix[0][0]-1)<.01)
        throw std::runtime_error("unexpected degree-two/four comparator");
    std::cout<<"subdivisions,cells,faces,net_heat,exact_net,weighted_gap,exact_gap,nodal_sum,ms\n";
    for(std::size_t n:{1,2,4,8,12}){
        auto box=make_box_mesh_3d(0,1,0,1,0,1,n,n,n);
        std::vector<double> u;for(auto p0:box.mesh.nodes)u.push_back(1+p0.x);
        std::vector<AffineRobinFaceData3D> faces;
        for(auto f:box.boundary_faces){
            std::reverse(f.begin(),f.end());
            std::array<double,3> h{};for(unsigned i=0;i<3;++i)h[i]=1+box.mesh.nodes[f[i]].x;
            faces.push_back({f,h,{0,0,0}});
        }
        auto start=Clock::now();auto r=assemble_affine_robin_boundary_3d(box.mesh,u,faces);
        const double ms=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
        long double sum=0;for(auto x:r.outward_nodal_heat)sum+=x;
        if(std::abs(r.net_outward_heat-43./3)>1e-12||std::abs(r.weighted_temperature_gap-std::sqrt(24.))>1e-12||
           std::abs(sum-r.net_outward_heat)>1e-12)throw std::runtime_error("analytic cube boundary disagreement");
        std::cout<<n<<','<<box.mesh.elements.size()<<','<<faces.size()<<','<<r.net_outward_heat<<','<<43./3<<','
            <<r.weighted_temperature_gap<<','<<std::sqrt(24.)<<','<<static_cast<double>(sum)<<','<<ms<<'\n';
    }
}
