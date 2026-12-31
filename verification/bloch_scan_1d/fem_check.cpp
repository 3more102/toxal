#include "toxal/physics/optical_bloch_scan_1d.hpp"
#include "toxal/physics/optical_helmholtz_1d.hpp"
#include <iostream>
#include <iomanip>
#include <array>
#include <cmath>
using namespace toxal::optics;
int main(){
 std::cout<<std::setprecision(17);
 const double w=650e-9;
 for(double n:{1.1,1.8}){
  std::array<BlochLayer1D,2> l{{{n,w/(4*n)},{1.,w/4}}};
  auto scan=scan_optical_bloch_1d(.65*w,1.7*w,l);
  if(scan.edge_brackets.size()!=2)return 1;
  for(size_t j=0;j<scan.edge_brackets.size();j++){
   auto b=scan.edge_brackets[j];double middle=(b.lower_wavelength_m+b.upper_wavelength_m)/2;
   for(double offset:{-.005,.005}){
    double lambda=middle*(1+offset);
    auto band=solve_optical_bloch_1d(lambda,l).band;
    if(band!=BlochBand1D::propagating&&band!=BlochBand1D::stop_band)return 2;
    for(int repetitions:{3,9})for(int mesh:{8,16,32}){
     std::vector<double> x{0};std::vector<std::complex<double>> eps;double start=0;
     for(int r=0;r<repetitions;r++)for(auto layer:l){
      for(int k=1;k<=mesh;k++){x.push_back(start+layer.thickness_m*k/mesh);eps.emplace_back(layer.refractive_index*layer.refractive_index,0);}
      start+=layer.thickness_m;
     }
     auto v=solve_helmholtz_1d(lambda,1.,1.,x,eps);
     std::cout<<n<<","<<l[0].thickness_m<<","<<l[1].thickness_m<<","<<j<<","<<offset<<","<<b.lower_wavelength_m<<","<<b.upper_wavelength_m<<","<<lambda<<","<<static_cast<int>(band)<<","<<repetitions<<","<<mesh<<","<<v.reflectance<<","<<v.transmittance<<","<<v.reflection.real()<<","<<v.reflection.imag()<<","<<v.transmission.real()<<","<<v.transmission.imag()<<","<<v.power_balance_residual<<"\n";
    }
   }
  }
 }
}
