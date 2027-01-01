#include "toxal/linalg/passive_graph_harmonic_band.hpp"
#include <iostream>
#include <iomanip>
using namespace toxal::linalg;using C=std::complex<double>;
int main(){std::cout<<std::setprecision(17)<<"case,n,kind,status,cell,node,lo,hi,center,certified,real,imag,center_r,rate,sigma,weighted,maglo,maghi,centerlo,centerhi,minlo,minhi,maxlo,maxhi,solves,work\n";
for(int k=0;k<24;++k){std::size_t n=1+k%4;std::vector<double>c(n),s(n);std::vector<PassiveGraphLink>e;std::vector<C>f(n);
for(std::size_t i=0;i<n;++i){c[i]=double(1+(k+2*i)%4);s[i]=k%4==0?0:.5*double(1+(k+i)%5);f[i]=C(.25*(int((k+2*i)%7)-3),.125*(int((2*k+i)%7)-3));if(i)e.push_back({i-1,i,.25*double(1+(k+i)%5)});}
if(n>2&&k%3==1)e.push_back({0,n-1,.125});double lo=k%3==0?0:.25,hi=lo+(k%2==0?1:2);GraphHarmonicBandOptions o;o.maximum_cells=k%2==0?16:64;o.absolute_tolerance=.08;o.relative_tolerance=.05;auto r=enclose_graph_harmonic_band(c,s,e,f,lo,hi,o);
for(std::size_t i=0;i<n;++i){bool ok=!r.minimum_magnitude.empty();auto mn=ok?r.minimum_magnitude[i]:RelaxationInterval{},mx=ok?r.maximum_magnitude[i]:RelaxationInterval{};std::cout<<k<<','<<n<<",result,"<<int(r.status)<<",-1,"<<i<<','<<lo<<','<<hi<<",0,"<<ok<<",0,0,0,0,0,0,0,0,0,0,"<<mn.lower<<','<<mn.upper<<','<<mx.lower<<','<<mx.upper<<','<<r.solves<<','<<r.solver_work<<'\n';}
for(std::size_t j=0;j<r.cover.size();++j){auto const&z=r.cover[j];for(std::size_t i=0;i<n;++i){auto x=z.certified?z.center_solution.field[i]:C{};auto m=z.certified?z.magnitudes[i]:RelaxationInterval{},u=z.certified?z.center_magnitudes[i]:RelaxationInterval{};std::cout<<k<<','<<n<<",cell,"<<int(r.status)<<','<<j<<','<<i<<','<<z.frequency_lower<<','<<z.frequency_upper<<','<<z.center<<','<<z.certified<<','<<x.real()<<','<<x.imag()<<','<<z.center_solution.residual_weighted_upper<<','<<z.center_solution.spectral_rate_lower<<','<<z.singular_value_lower<<','<<z.weighted_error_upper<<','<<m.lower<<','<<m.upper<<','<<u.lower<<','<<u.upper<<",0,0,0,0,"<<r.solves<<','<<r.solver_work<<'\n';}}}
}
