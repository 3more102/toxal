#include "toxal/fem/p1_flux_3d.hpp"
#include <cmath>
#include <iostream>
using namespace toxal::fem;
int main(){
    ScalarDiffusion3DProblem p;
    p.mesh={{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}};
    p.cell_diffusivity_tensors={{std::ldexp(1.,1023),1.5,1.,std::ldexp(1.,511),0.,0.}};
    try {
        auto q=evaluate_p1_tetrahedral_flux_3d(p,std::array{0.,2.,-std::ldexp(1.,513),0.});
        std::cout<<"tensor,"<<q[0].flux.x<<','<<q[0].flux.y<<'\n';
    } catch(const std::exception& e){std::cout<<"tensor,rejected,"<<e.what()<<'\n';}
    p.mesh.nodes[2].x=2;
    p.cell_diffusivity_tensors.clear();
    p.cell_diffusivity={std::ldexp(1.,-1022)};
    try {
        auto q=evaluate_p1_tetrahedral_flux_3d(p,std::array{0.,1e308,1e308,0.});
        std::cout<<"gradient,"<<q[0].gradient.x<<','<<q[0].gradient.y<<'\n';
    } catch(const std::exception& e){std::cout<<"gradient,rejected,"<<e.what()<<'\n';}
}
