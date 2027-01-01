#include "toxal/fem/p1_discrepancy_3d.hpp"
#include <array>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
int main() {
    using namespace toxal::fem;
    std::cout<<std::setprecision(17);
    std::string id;
    while(std::cin>>id) {
        TetrahedralMesh3D mesh;
        mesh.nodes.resize(4); mesh.elements.resize(1);
        std::array<double,4> lhs{},rhs{};
        std::array<double,1> rho{};
        std::array<SymmetricTensor3D,1> k{};
        for(auto& p:mesh.nodes) std::cin>>p.x>>p.y>>p.z;
        for(auto& i:mesh.elements[0]) std::cin>>i;
        for(auto& v:lhs) std::cin>>v;
        for(auto& v:rhs) std::cin>>v;
        std::cin>>rho[0]>>k[0].xx>>k[0].yy>>k[0].zz>>k[0].xy>>k[0].xz>>k[0].yz;
        if(!std::cin) throw std::runtime_error("malformed input");
        try {
            const auto r=compute_p1_discrepancy_3d(mesh,lhs,rhs,rho,k);
            const auto g=r.total,e=r.elements.at(0);
            std::cout<<id<<",ok,"<<g.l2<<','<<g.weighted_l2<<','<<g.gradient_l2<<','<<g.conductivity_energy
                <<','<<e.l2<<','<<e.weighted_l2<<','<<e.gradient_l2<<','<<e.conductivity_energy<<'\n';
        } catch(const std::invalid_argument&) {
            std::cout<<id<<",invalid\n";
        } catch(const std::overflow_error&) {
            std::cout<<id<<",overflow\n";
        }
    }
}
