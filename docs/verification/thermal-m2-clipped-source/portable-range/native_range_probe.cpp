#include "toxal/fem/transient_heat_3d.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>
int main() {
    using namespace toxal::fem;
    TransientHeat3DProblem p;
    p.diffusion.mesh={{{0.,0.,0.},{1.,0.,0.},{0.,1.,0.},{0.,0.,1.}}, {{0,1,2,3}}};
    p.diffusion.cell_diffusivity={1.};
    p.cell_volumetric_capacity={1.};
    p.initial_temperature={0.,0.,0.,0.};
    p.diffusion.dirichlet_constraints={{0,0.},{1,0.},{2,0.},{3,0.}};
    const double q=std::ldexp(1.,1010);
    p.nodal_positive_affine_source={std::ldexp(1.,650),-q,-q,-q};
    TransientHeat3DOptions o;
    o.time_step=.25;
    const auto r=solve_transient_heat_3d(p,o);
    const auto& d=r.diagnostics.at(0);
    std::cout<<std::setprecision(17)<<"source_J "<<d.source_energy<<"\n"
             <<"dirichlet_J "<<d.dirichlet_energy<<"\n"<<"balance_J "<<d.balance_residual<<"\n"
             <<"independent_J "<<std::ldexp(1./24.,-432)<<"\n";
}
