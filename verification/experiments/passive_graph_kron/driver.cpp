#include "toxal/linalg/passive_graph_kron.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
using namespace toxal::linalg;
// Benchmark-only dense elimination of the reduced system.
std::vector<double> solve(const KronResult&r){
 auto n=r.sink.size();std::vector<long double>a(n*n),b(r.source.begin(),r.source.end());
 for(std::size_t i=0;i<n;++i)a[i*n+i]=r.sink[i];
 for(auto e:r.links){a[e.a*n+e.a]+=e.conductance;a[e.b*n+e.b]+=e.conductance;a[e.a*n+e.b]-=e.conductance;a[e.b*n+e.a]-=e.conductance;}
 for(std::size_t k=0;k<n;++k)for(std::size_t i=k+1;i<n;++i){
  auto f=a[i*n+k]/a[k*n+k];for(std::size_t j=k+1;j<n;++j)a[i*n+j]-=f*a[k*n+j];b[i]-=f*b[k];
 }
 for(std::size_t k=n;k-->0;){for(std::size_t j=k+1;j<n;++j)b[k]-=a[k*n+j]*b[j];b[k]/=a[k*n+k];}
 return std::vector<double>(b.begin(),b.end());
}
int main(){
 std::cout<<std::setprecision(17);
 for(int kind=0;kind<4;++kind)for(int n:{8,16,32,64})for(int retain:{0,1,2,4})for(double scale:{1e-100,1.,1e100}){
  std::vector<double>s(n),q(n);std::vector<PassiveGraphLink>e;std::vector<std::size_t>keep;
  auto add=[&](int a,int b,int k){e.push_back({(std::size_t)a,(std::size_t)b,scale*(1+(k*7)%13)*.125});};
  for(int i=0;i<n;++i){s[i]=(i==0||i==n-1||i%11==0)?scale*(1+i%3):0;q[i]=scale*((i*13+kind*7)%19-9)*.125;
   if(i) add(kind==1?0:i-1,i,i);
   if(kind==2&&i>=3)add(i-3,i,i+4);
   if(kind==3&&i>=4){add(i-4,i,i+3);if(i%3==0)add(i-2,i,i+6);}
  }
  for(int j=0;j<retain;++j)keep.push_back(n-1-j*(n/retain));
  auto r=reduce_passive_graph(s,e,q,keep);if(r.status!=KronStatus::Reduced)return 1;
  auto x=reconstruct_passive_graph(r,solve(r));
  std::cout<<"case,"<<kind<<','<<n<<','<<retain<<','<<scale<<','<<r.work<<','<<r.peak_edges<<'\n';
  for(int i=0;i<n;++i)std::cout<<"node,"<<i<<','<<s[i]<<','<<q[i]<<','<<x[i]<<'\n';
  for(auto l:e)std::cout<<"edge,"<<l.a<<','<<l.b<<','<<l.conductance<<'\n';
  for(std::size_t j=0;j<keep.size();++j)std::cout<<"retained,"<<j<<','<<keep[j]<<','<<r.sink[j]<<','<<r.source[j]<<'\n';
  for(auto l:r.links)std::cout<<"reduced,"<<l.a<<','<<l.b<<','<<l.conductance<<'\n';
 }
}
