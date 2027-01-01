#include "toxal/linalg/passive_graph_harmonic.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>
using namespace toxal::linalg;using C=std::complex<double>;
int main(){std::cout<<std::setprecision(17)<<"case,frequency,n,status,node,real,imag,component_upper,residual_upper,rate_lower,singular_lower,weighted_upper,work,relaxation_work,factor_work\n";
for(int k=0;k<48;++k){std::size_t n=2+k%7;std::vector<double>c(n),s(n);std::vector<PassiveGraphLink>e;std::vector<C>f(n);
for(std::size_t i=0;i<n;++i){c[i]=std::ldexp(double(1+(k+3*i)%7),k%5-2);s[i]=k%4==0?0:std::ldexp(double((k+i)%5+1),int(i%3)-2);f[i]=C(std::ldexp(double(int((k+2*i)%7)-3),-2),std::ldexp(double(int((2*k+i)%7)-3),-3));if(i&&!(k%3==0&&i==n/2))e.push_back({i-1,i,std::ldexp(double(1+(i+2*k)%7),int((i+k)%5)-2)});}
if(n>2&&k%3==1)e.push_back({0,n-1,.125});
for(double t:{0.,0x1p-14,.125,1.,8.,1024.}){auto r=solve_graph_harmonic(c,s,e,f,t);if(r.status!=GraphHarmonicStatus::Certified){std::cout<<k<<','<<t<<','<<n<<','<<int(r.status)<<",-1,0,0,0,0,0,0,0,"<<r.work<<','<<r.relaxation_work<<','<<r.factor_work<<'\n';continue;}
for(std::size_t i=0;i<n;++i)std::cout<<k<<','<<t<<','<<n<<','<<int(r.status)<<','<<i<<','<<r.field[i].real()<<','<<r.field[i].imag()<<','<<r.component_error_upper[i]<<','<<r.residual_weighted_upper<<','<<r.spectral_rate_lower<<','<<r.singular_value_lower<<','<<r.field_weighted_error_upper<<','<<r.work<<','<<r.relaxation_work<<','<<r.factor_work<<'\n';}}
}
