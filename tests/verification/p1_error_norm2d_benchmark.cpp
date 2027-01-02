#include "toxal/fem/error_norms_2d.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <vector>
int main(){
    using namespace toxal::fem;
    const auto rectangle=make_rectangle_mesh_2d(0,1,0,1,64,64);
    const ExactScalarField2D exact{
      [](double x,double y){return x*(1-x)*y*(1-y);},
      [](double x,double y){return (1-2*x)*y*(1-y);},
      [](double x,double y){return x*(1-x)*(1-2*y);}
    };
    std::vector<double> values;
    for(const auto& p:rectangle.mesh.nodes)values.push_back(exact.value(p.x,p.y));
    for(int run=0;run<5;++run){
        const auto start=std::chrono::steady_clock::now();
        auto e=compute_error_norms_2d(rectangle.mesh,values,exact);
        const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::cout<<std::setprecision(17)<<seconds<<","<<e.l2<<","<<e.h1_seminorm<<","<<e.h1<<"\n";
    }
}
