#include "toxal/fem/refined_p1_dual_transfer.hpp"
#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
using namespace toxal::fem;
int main(){
 std::cout<<std::setprecision(17)<<"nodes,edges,scatter_median_ms,exact_median_ms,matched\n";
 for(std::size_t n:{1000,10000,100000}){
   std::vector<RefinedP1Edge> e;
   for(std::size_t i=0;i<n;++i){e.push_back({i,(i+1)%n});e.push_back({i,(i+7)%n});}
   std::vector<double> f(n+e.size());
   for(std::size_t i=0;i<f.size();++i)f[i]=(static_cast<double>(i%33)-16)/8;
   std::vector<double> t0,t1;
   bool matched=true;
   for(int k=0;k<5;++k){
     std::vector<double> plain,exact;
     const auto timed=[&](bool robust){
       const auto start=std::chrono::steady_clock::now();
       if(robust)exact=restrict_refined_p1_dual_load(n,e,f);
       else{
         plain.assign(f.begin(),f.begin()+static_cast<std::ptrdiff_t>(n));
         for(std::size_t j=0;j<e.size();++j){plain[e[j][0]]+=f[n+j]/2;plain[e[j][1]]+=f[n+j]/2;}
       }
       return std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
     };
     if(k%2){t1.push_back(timed(true));t0.push_back(timed(false));}
     else{t0.push_back(timed(false));t1.push_back(timed(true));}
     matched&=plain==exact;
   }
   std::sort(t0.begin(),t0.end());std::sort(t1.begin(),t1.end());
   std::cout<<n<<','<<e.size()<<','<<t0[2]<<','<<t1[2]<<','<<matched<<'\n';
   if(!matched)return 1;
 }
}
