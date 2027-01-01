#include "toxal/fem/affine_tensor_residual_3d.hpp"
#include "toxal/fem/residual_error_estimator_3d.hpp"
#include <array>
#include <iomanip>
#include <iostream>
#include <stdexcept>
int main(){
    using namespace toxal::fem;
    const TetrahedralMesh3D m{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}};
    const std::array<double,4> u{0,1,0,0};
    const std::array<P1TetrahedralFlux3D,1> avg{{{{1,0,0},{-1.25,0,0}}}};
    const auto old=estimate_diffusion_residual_error_3d(m,u,avg,
        [](double,double,double){return -1.;},{},{},{});
    AffineTensorResidualCell3D cell{};
    for(unsigned i=0;i<4;++i)cell.conductivity[i]={1+m.nodes[i].x,1+m.nodes[i].x,1+m.nodes[i].x,0,0,0};
    cell.source.fill(-1);
    const auto fresh=estimate_affine_tensor_residual_3d(m,u,std::span(&cell,1));
    if(!(old.total_error>0)||fresh.global_indicator!=0||fresh.cells[0].flux_divergence!=-1)
        throw std::runtime_error("unexpected manufactured variable-K diagnostic");
    std::cout<<std::setprecision(17)<<"source_only_indicator,"<<old.total_error<<"\naffine_strong_indicator,"<<fresh.global_indicator<<"\nflux_divergence,"<<fresh.cells[0].flux_divergence<<"\n";
}
