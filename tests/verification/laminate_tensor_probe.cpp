#include "toxal/physics/laminate_effective_medium.hpp"
#include <array>
#include <iomanip>
#include <iostream>
int main(){
    std::cout<<std::setprecision(17);
    double epr,epi,enr,eni,x,y,z;
    while(std::cin>>epr>>epi>>enr>>eni>>x>>y>>z){
      try{
        auto T=toxal::optics::laminate_permittivity_tensor({{epr,epi},{enr,eni}},{x,y,z});
        std::cout<<"PASS";
        for(auto v:T)std::cout<<","<<v.real()<<","<<v.imag();
        std::cout<<"\n";
      }catch(const std::exception& e){std::cout<<"HOLD,"<<e.what()<<"\n";}
    }
}
