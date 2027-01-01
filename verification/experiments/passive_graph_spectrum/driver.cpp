#include "toxal/linalg/passive_graph_spectrum.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>
using namespace toxal::linalg;
int main(){std::cout<<std::setprecision(17);std::cout<<"case,n,index,kind,shift,status,negative,positive,work,lower,upper,pivots\n";
for(int k=0;k<48;++k){std::size_t n=2+k%7;std::vector<double>c(n),s(n);std::vector<PassiveGraphLink>e;
for(std::size_t i=0;i<n;++i){c[i]=std::ldexp(double(1+(k+3*i)%7),k%5-2);s[i]=k%4==0?0:std::ldexp(double((k+i)%5),int(i%3)-2);if(i&&!(k%3==0&&i==n/2))e.push_back({i-1,i,std::ldexp(double(1+(i+2*k)%7),int((i+k)%5)-2)});}
if(n>2&&k%3==1)e.push_back({0,n-1,.125});
for(std::size_t j=0;j<n;++j){auto r=enclose_graph_eigenvalue(c,s,e,j);std::cout<<k<<','<<n<<','<<j<<",result,0,"<<int(r.status)<<",0,0,"<<r.work<<','<<r.lower<<','<<r.upper<<",\n";
for(auto const& q:r.probes){auto const& a=q.inertia;std::cout<<k<<','<<n<<','<<j<<",probe,"<<q.shift<<','<<int(a.status)<<','<<a.negative<<','<<a.positive<<','<<a.work<<",0,0,";for(auto p:a.pivots)std::cout<<p.first<<':'<<p.second<<':'<<p.pair<<':'<<p.negative<<';';std::cout<<'\n';}}
}
// Direct controls: exact midpoint of a two-node Laplacian requires a
// certified 2x2 block; exact eigen shifts must abstain instead of guessing.
std::vector<double> c{1,1},s{0,0};std::vector<PassiveGraphLink> e{{0,1,1}};
for(double t:{0.,1.,2.,-1.,3.}){auto a=certify_graph_inertia(c,s,e,t);std::cout<<48<<','<<2<<','<<0<<",probe,"<<t<<','<<int(a.status)<<','<<a.negative<<','<<a.positive<<','<<a.work<<",0,0,";for(auto p:a.pivots)std::cout<<p.first<<':'<<p.second<<':'<<p.pair<<':'<<p.negative<<';';std::cout<<'\n';}
}
