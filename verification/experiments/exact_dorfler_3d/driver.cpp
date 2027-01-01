#include "toxal/fem/mesh_refinement_3d.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <vector>
using namespace toxal::fem;
int main(){
 std::mt19937_64 rng(20270101);
 std::cout<<std::setprecision(17)<<"id,theta,values,marked\n";
 for(int k=0;k<320;++k){
   const int count=1+static_cast<int>(rng()%129);
   std::vector<double> v;
   for(int i=0;i<count;++i){
       if(i%11==0)v.push_back(0.);
       else if(k%4==0)v.push_back(std::ldexp(1.,static_cast<int>(rng()%2098)-1074));
       else if(k%4==1)v.push_back(static_cast<double>(rng()%7));
       else if(k%4==2)v.push_back(std::ldexp(1.,static_cast<int>(rng()%10)-1020));
       else v.push_back(std::ldexp(1.,static_cast<int>(rng()%10)+1014));
   }
   double theta;
   switch(k%8){
     case 0:theta=1.;break;
     case 1:theta=.5;break;
     case 2:theta=std::nextafter(.5,1.);break;
     case 3:theta=std::nextafter(.5,0.);break;
     case 4:theta=std::numeric_limits<double>::denorm_min();break;
     case 5:theta=std::nextafter(1.,0.);break;
     case 6:theta=.75;break;
     default:theta=static_cast<double>(1+rng()%65535)/65536;break;
   }
   const auto marked=mark_dorfler_elements_3d(v,theta);
   std::cout<<k<<','<<theta<<',';
   for(std::size_t i=0;i<v.size();++i)std::cout<<(i?";":"")<<v[i];
   std::cout<<',';
   for(std::size_t i=0;i<marked.size();++i)std::cout<<(i?";":"")<<marked[i];
   std::cout<<'\n';
 }
}
