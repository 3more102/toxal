#include "toxal/fem/error_norms_3d.hpp"
#include "toxal/fem/p1_discrepancy_3d.hpp"
#include <array>
#include <iostream>
#include <stdexcept>
int main() {
    using namespace toxal::fem;
    const TetrahedralMesh3D mesh{{{0,0,0},{.5,0,0},{0,.5,0},{0,0,.5}},{{0,1,2,3}}};
    const std::array<double,4> u{1e308,1e308,1e308,1e308};
    const ExactScalarField3D same{[](double,double,double){return 1e308;},
      [](double,double,double){return 0.;},[](double,double,double){return 0.;},[](double,double,double){return 0.;}};
    try {
        const auto r=compute_error_norms_3d(mesh,u,same);
        std::cout<<"BASELINE callback_returned "<<r.l2<<' '<<r.h1_seminorm<<'\n';
    } catch(const std::overflow_error&) {
        std::cout<<"BASELINE callback_overflow\n";
    }
    const auto r=compute_p1_discrepancy_3d(mesh,u,u);
    if(r.total.l2!=0 || r.total.gradient_l2!=0 || r.total.conductivity_energy!=0)
        throw std::runtime_error("identical discrete fields should be zero");
    std::cout<<"CANDIDATE identical_discrete_fields exact_zero\n";
}
