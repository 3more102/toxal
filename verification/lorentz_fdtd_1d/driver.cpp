#include "toxal/physics/optical_lorentz_fdtd_1d.hpp"
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <string>
#include <chrono>
using namespace toxal::optics;
std::vector<std::string> split(std::string line){std::istringstream in(line);std::string x;std::vector<std::string> r;while(std::getline(in,x,','))r.push_back(x);return r;}
int main(int argc,char**argv){
 std::cout<<std::setprecision(17);
 if(argc==1){
  for(size_t n:{1000,10000,100000}){
   double dx=20e-9,dt=.55*dx/optical_speed_of_light;
   std::vector<LorentzDielectric1D> m(n,{2.,.65,3e15,2e13});
   std::vector<double> e(n,.1),h(n,0),p(n,0),v(n,0);
   auto t=std::chrono::steady_clock::now();auto a=solve_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,100);
   std::cout<<n<<","<<100<<","<<std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count()<<","<<a.initial_modified_energy<<","<<a.final_modified_energy<<","<<a.dissipated_energy<<"\n";
  }return 0;
 }
 std::ifstream f(argv[1]);if(!f)return 2;std::string line;
 while(std::getline(f,line)){
  auto r=split(line);size_t id=std::stoul(r[1]),n=std::stoul(r[3]),steps=std::stoul(r[6]);double dx=std::stod(r[4]),dt=std::stod(r[5]);
  std::vector<LorentzDielectric1D> m;std::vector<double> e,h,p,v;
  for(size_t i=0;i<n;i++){
   if(!std::getline(f,line))return 2;auto a=split(line);
   m.push_back({std::stod(a[3]),std::stod(a[4]),std::stod(a[5]),std::stod(a[6])});
   e.push_back(std::stod(a[7]));h.push_back(std::stod(a[8]));p.push_back(std::stod(a[9]));v.push_back(std::stod(a[10]));
  }
  auto a=solve_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,steps);
  std::cout<<"R,"<<id<<","<<a.courant_ratio<<","<<a.initial_modified_energy<<","<<a.final_modified_energy<<","<<a.dissipated_energy<<"\n";
  for(size_t i=0;i<n;i++)std::cout<<"V,"<<id<<","<<i<<","<<a.electric[i]<<","<<a.scaled_magnetic_half[i]<<","<<a.polarization[i]<<","<<a.scaled_polarization_velocity[i]<<"\n";
 }
}
