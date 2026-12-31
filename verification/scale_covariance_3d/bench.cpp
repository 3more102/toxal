#include "toxal/fem/nedelec_tetrahedron_3d.hpp"
#include <chrono>
#include <iostream>
using namespace toxal::fem;
int main(){for(double L:{1e-100,1e-9,1.,1e100}){
 auto c=make_nedelec_tetrahedron_3d({{{0,0,0},{L,0,0},{.125*L,L,0},{.125*L,.25*L,L}},{{0,1,2,3}}},0);
 auto t=std::chrono::steady_clock::now();double sum=0;int good=0;
 for(int i=0;i<100000;++i){try{auto m=nedelec_element_matrices_3d(c);sum+=m.curl_curl[0][0]*L;good++;}catch(const std::exception&) {}}
 std::cout<<L<<","<<good<<","<<std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count()<<","<<sum<<"\n";
}}
