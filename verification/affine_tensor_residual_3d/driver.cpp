#include "toxal/fem/affine_tensor_residual_3d.hpp"
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
int main(){
    using namespace toxal::fem;
    std::cout<<std::setprecision(17);
    std::string name;std::size_t nv,nc,nn,nr;
    while(std::cin>>name>>nv>>nc>>nn>>nr){
        TetrahedralMesh3D m;m.nodes.resize(nv);m.elements.resize(nc);
        std::vector<double> u(nv);
        std::vector<AffineTensorResidualCell3D> data(nc);
        std::vector<AffineNeumannResidualFace3D> n(nn);std::vector<AffineRobinResidualFace3D> r(nr);
        for(auto& p:m.nodes)std::cin>>p.x>>p.y>>p.z;
        for(auto& t:m.elements)for(auto& a:t)std::cin>>a;
        for(auto& a:u)std::cin>>a;
        for(auto& c:data){
            for(auto& k:c.conductivity)std::cin>>k.xx>>k.yy>>k.zz>>k.xy>>k.xz>>k.yz;
            for(auto& f:c.source)std::cin>>f;
        }
        for(auto& f:n){for(auto& a:f.nodes)std::cin>>a;for(auto& a:f.outward_flux)std::cin>>a;}
        for(auto& f:r){for(auto& a:f.nodes)std::cin>>a;std::cin>>f.transfer_coefficient;for(auto& a:f.ambient)std::cin>>a;}
        if(!std::cin)throw std::runtime_error("malformed affine tensor residual case");
        try{
            const auto x=estimate_affine_tensor_residual_3d(m,u,data,n,r);
            std::cout<<name<<",ok,"<<x.global_indicator<<'\n';
            for(std::size_t i=0;i<x.cells.size();++i){const auto& c=x.cells[i];
                std::cout<<name<<",cell,"<<i<<','<<c.flux_divergence<<','<<c.strong_residual_l2<<','<<c.volume_indicator<<','<<c.interior_indicator<<','<<c.natural_indicator<<','<<c.indicator<<'\n';}
            for(const auto& f:x.faces){
                std::cout<<name<<",face,"<<f.nodes[0]<<','<<f.nodes[1]<<','<<f.nodes[2]<<','<<static_cast<int>(f.kind)<<','<<f.first_cell<<','<<f.second_cell<<','<<f.mismatch_l2<<','<<f.indicator<<'\n';}
        }catch(const std::invalid_argument&){std::cout<<name<<",invalid\n";}
        catch(const std::overflow_error&){std::cout<<name<<",overflow\n";}
    }
}
