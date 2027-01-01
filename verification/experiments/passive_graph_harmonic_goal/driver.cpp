#include "toxal/linalg/passive_graph_harmonic_goal.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>
using namespace toxal::linalg;using C=std::complex<double>;
int main(){std::cout<<std::setprecision(17)<<"case,n,w,status,node,zr,zi,yr,yi,primal_res,primal_err,adjoint_err,direct_err,remainder,center_rl,center_ru,center_il,center_iu,corr_rl,corr_ru,corr_il,corr_iu,direct_rl,direct_ru,direct_il,direct_iu,corrected_rl,corrected_ru,corrected_il,corrected_iu,inter_rl,inter_ru,inter_il,inter_iu\n";
for(int k=0;k<48;++k){std::size_t n=1+k%6;std::vector<double>c(n),s(n);std::vector<PassiveGraphLink>e;std::vector<C>f(n),g(n);
for(std::size_t i=0;i<n;++i){c[i]=std::ldexp(double(1+(k+3*i)%7),k%5-2);s[i]=k%4==0?0:std::ldexp(double((k+i)%5+1),int(i%3)-2);f[i]=C(.25*(int((k+2*i)%7)-3),.125*(int((2*k+i)%7)-3));g[i]=C(.5*(int((2*k+3*i)%5)-2),.25*(int((k+i)%5)-2));if(i&&!(k%3==0&&i==n/2))e.push_back({i-1,i,std::ldexp(double(1+(i+2*k)%7),int((i+k)%5)-2)});}
if(n>2&&k%3==1)e.push_back({0,n-1,.125});
for(double w:{0.,0x1p-14,.125,8.}){auto r=certify_graph_harmonic_goal(c,s,e,f,w,g);if(r.status!=HarmonicGoalStatus::Certified){std::cout<<k<<','<<n<<','<<w<<','<<int(r.status)<<",-1\n";continue;}
for(std::size_t i=0;i<n;++i){auto z=r.primal.field[i],y=r.adjoint.field[i];std::cout<<k<<','<<n<<','<<w<<','<<int(r.status)<<','<<i<<','<<z.real()<<','<<z.imag()<<','<<y.real()<<','<<y.imag()<<','<<r.primal.residual_weighted_upper<<','<<r.primal.field_weighted_error_upper<<','<<r.adjoint.field_weighted_error_upper<<','<<r.direct_error_upper<<','<<r.correction_remainder_upper;
for(auto a:{r.primal_center,r.dual_correction,r.direct,r.corrected,r.intersection})std::cout<<','<<a.real.lower<<','<<a.real.upper<<','<<a.imag.lower<<','<<a.imag.upper;std::cout<<'\n';}}}
}
