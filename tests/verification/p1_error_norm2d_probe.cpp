#include "toxal/fem/error_norms_2d.hpp"
#include <array>
#include <iomanip>
#include <iostream>
int main(){
    std::cout<<std::setprecision(17);
    double x0,y0,x1,y1,x2,y2,v0,v1,v2,exact;
    while(std::cin>>x0>>y0>>x1>>y1>>x2>>y2>>v0>>v1>>v2>>exact){
        toxal::fem::TriangleMesh2D mesh{{{x0,y0},{x1,y1},{x2,y2}},{{0,1,2}}};
        const std::array<double,3> values{v0,v1,v2};
        const toxal::fem::ExactScalarField2D field{
          [exact](double,double){return exact;},
          [](double,double){return 0.;},[](double,double){return 0.;}
        };
        try{
          const auto n=toxal::fem::compute_error_norms_2d(mesh,values,field);
          std::cout<<"PASS,"<<n.l2<<","<<n.h1_seminorm<<","<<n.h1<<"\n";
        }catch(const std::exception&e){std::cout<<"HOLD,"<<e.what()<<"\n";}
    }
}
