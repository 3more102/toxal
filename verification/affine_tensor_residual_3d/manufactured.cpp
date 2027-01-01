#include "toxal/fem/affine_tensor_residual_3d.hpp"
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
    std::cout<<std::setprecision(17)<<"subdivisions,cells,faces,global,max_strong,max_jump,max_natural,max_divergence_error,ms\n";
    for(std::size_t n:{1,2,4,8}){
        auto m=make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
        for(std::size_t c=0;c<m.elements.size();c+=2)std::swap(m.elements[c][1],m.elements[c][2]);
        std::vector<double> u;for(auto p:m.nodes)u.push_back(p.x);
        std::vector<AffineTensorResidualCell3D> data;
        for(auto t:m.elements){
            AffineTensorResidualCell3D c{};c.source.fill(-1.25);
            for(unsigned a=0;a<4;++a){auto p=m.nodes[t[a]];c.conductivity[a]={2+p.x,3,4,.25*p.y,0,0};}
            data.push_back(c);
        }
        std::vector<AffineNeumannResidualFace3D> neumann;std::vector<AffineRobinResidualFace3D> robin;
        for(const auto& f:extract_boundary_faces_3d(m)){
            auto all=[&](unsigned axis,double x){
                for(auto j:f){auto p=m.nodes[j];const std::array<double,3> v{p.x,p.y,p.z};if(v[axis]!=x)return false;}return true;};
            if(all(0,1))robin.push_back({f,2,{2.5,2.5,2.5}});
            else {const double q=all(0,0)?2.:all(1,1)?-.25:0.;neumann.push_back({f,{q,q,q}});}
        }
        const auto start=Clock::now();auto a=estimate_affine_tensor_residual_3d(m,u,data,neumann,robin);
        double ms=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
        double strong=0,jump=0,natural=0,div=0;
        for(const auto& c:a.cells){strong=std::max(strong,c.strong_residual_l2);div=std::max(div,std::abs(c.flux_divergence+1.25));}
        for(const auto& f:a.faces)if(f.kind==AffineResidualFaceKind3D::Interior)jump=std::max(jump,f.mismatch_l2);else natural=std::max(natural,f.mismatch_l2);
        if(a.global_indicator>1e-12||div>1e-12)throw std::runtime_error("manufactured affine tensor residual failed");
        std::cout<<n<<','<<m.elements.size()<<','<<a.faces.size()<<','<<a.global_indicator<<','<<strong<<','<<jump<<','<<natural<<','<<div<<','<<ms<<'\n';
    }
}
