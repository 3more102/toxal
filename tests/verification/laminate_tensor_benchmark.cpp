#include "toxal/physics/laminate_effective_medium.hpp"
#include <chrono>
#include <iostream>
#include <iomanip>
#include <vector>
int main(){
    using namespace toxal::optics;
    std::vector<std::array<double,3>> normals;
    for(unsigned i=0;i<1024;++i)normals.push_back({1.,(1+i%31)/32.,(1+i%17)/18.});
    const LaminateEffectiveMedium medium{{6.5,.3},{4.1,.2}};
    for(unsigned run=0;run<5;++run){
        auto start=std::chrono::steady_clock::now();double checksum=0.;
        for(unsigned j=0;j<200000;++j){
            const auto result=laminate_permittivity_tensor(medium,normals[j%normals.size()]);
            checksum+=result[j%6].real()+result[j%6].imag();
        }
        double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::cout<<std::setprecision(17)<<elapsed<<","<<checksum<<"\n";
    }
}
