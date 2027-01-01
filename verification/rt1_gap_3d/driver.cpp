#include "toxal/fem/rt1_constitutive_gap_3d.hpp"
#include <array>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
int main(){
    using namespace toxal::fem;
    std::string name;std::cout<<std::setprecision(17);
    while(std::cin>>name){
        TetrahedralMesh3D m;m.nodes.resize(4);m.elements.resize(1);
        std::array<double,4> u{},source{};
        std::array<Point3D,4> q{};
        std::array<SymmetricTensor3D,1> k{};
        int mismatch{};
        for(auto& p:m.nodes)std::cin>>p.x>>p.y>>p.z;
        for(auto& j:m.elements[0])std::cin>>j;
        for(auto& x:u)std::cin>>x;
        for(auto& p:q)std::cin>>p.x>>p.y>>p.z;
        for(auto& x:source)std::cin>>x;
        std::cin>>k[0].xx>>k[0].yy>>k[0].zz>>k[0].xy>>k[0].xz>>k[0].yz>>mismatch;
        if(!std::cin)throw std::runtime_error("malformed case");
        RT1FluxCell3D c{};
        for(unsigned i=0;i<4;++i){
            auto j=m.elements[0][i];if(j>=4)throw std::runtime_error("driver bad index");
            c.vertices[i]=m.nodes[j];c.flux_at_vertices_W_m2[i]=q[j];
            c.affine_source_at_vertices_W_m3[i]=source[j];
        }
        if(mismatch)std::swap(c.vertices[1],c.vertices[2]);
        try{
            auto r=compute_rt1_constitutive_gap_3d(m,u,k,std::span(&c,1));
            std::cout<<name<<",ok,"<<r.global_gap<<','<<r.maximum_cell_gap<<','<<r.cell_gaps.at(0)<<'\n';
        }catch(const std::invalid_argument&){std::cout<<name<<",invalid\n";}
        catch(const std::overflow_error&){std::cout<<name<<",overflow\n";}
    }
}
