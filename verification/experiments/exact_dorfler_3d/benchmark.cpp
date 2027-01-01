#include "toxal/fem/mesh_refinement_3d.hpp"
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
using namespace toxal::fem;
int main(){
 std::mt19937_64 rng(101);
 std::cout<<std::setprecision(17)<<"n,theta,median_ms,marked,hash\n";
 for(std::size_t n:{10000,100000,300000}){
   std::vector<double> v(n);
   for(auto& x:v)x=static_cast<double>(1+rng()%1000)/128;
   for(double theta:{.5,1.}){
     std::vector<double> times;
     std::uint64_t checksum=0;std::size_t count=0;
     for(int repeat=0;repeat<5;++repeat){
       const auto start=std::chrono::steady_clock::now();
       const auto marked=mark_dorfler_elements_3d(v,theta);
       times.push_back(std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count());
       count=marked.size();checksum=1469598103934665603ULL;
       for(auto i:marked){checksum^=static_cast<std::uint64_t>(i);checksum*=1099511628211ULL;}
     }
     std::sort(times.begin(),times.end());
     std::cout<<n<<','<<theta<<','<<times[2]<<','<<count<<','<<checksum<<'\n';
   }
 }
}
