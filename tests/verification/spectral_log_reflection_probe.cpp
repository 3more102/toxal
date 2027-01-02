#include "toxal/physics/optical_spectral_band.hpp"
#include <array>
#include <iomanip>
#include <iostream>
int main(){
    std::cout<<std::setprecision(17);
    double n,d,a,b,lo,hi;
    while(std::cin>>n>>d>>a>>b>>lo>>hi){
        const std::array<toxal::optics::Layer,1> layers{{{{n,0.},d}}};
        const std::array<toxal::optics::SpectralKnot,2> spectral{{{a,lo},{b,hi}}};
        try{
            auto r=toxal::optics::integrate_optical_spectral_band(1,1,layers,spectral);
            std::cout<<"PASS,"<<r.reflection.fraction<<","<<r.reflection.log_fraction<<","
                     <<r.reflection.conditional_mean_inverse_wavelength<<","<<r.transmission.fraction
                     <<","<<r.evaluations<<"\n";
        }catch(const std::exception&e){std::cout<<"HOLD,"<<e.what()<<"\n";}
    }
}
