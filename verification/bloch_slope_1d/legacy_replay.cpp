#include "toxal/physics/optical_bloch_1d.hpp"
#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::ifstream in(argv[1]);if(!in)return 2;
 std::cout<<std::setprecision(17);
 std::string line;
 while(std::getline(in,line)){
  std::istringstream stream(line);std::string v;std::vector<std::string> fields;
  while(std::getline(stream,v,','))fields.push_back(v);
  if(fields.size()<13||fields.size()%2!=1)return 2;
  std::vector<BlochLayer1D> layers;for(size_t i=11;i<fields.size();i+=2)layers.push_back({std::stod(fields[i]),std::stod(fields[i+1])});
  auto b=solve_optical_bloch_1d(std::stod(fields[2]),layers);
  std::cout<<static_cast<int>(b.band)<<","<<b.period_m<<","<<b.trace_sign<<","<<b.log_abs_half_trace<<","<<b.log_trace_roundoff_estimate<<",";
  auto emit=[](std::optional<double> a){if(a)std::cout<<*a;else std::cout<<"NA";};
  emit(b.half_trace);std::cout<<",";emit(b.phase_rad);std::cout<<",";emit(b.attenuation_per_period);std::cout<<"\n";
 }
}
