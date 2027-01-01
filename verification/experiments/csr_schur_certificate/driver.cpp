#include "toxal/linalg/csr_schur_certificate.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <cmath>
using namespace toxal::linalg;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path d=argv[1];std::filesystem::create_directories(d);
 std::ofstream af(d/"matrix.csv"),vf(d/"vectors.csv"),pf(d/"ports.csv"),sf(d/"summary.csv"),rf(d/"bounds.csv");
 af<<std::setprecision(17)<<"case,i,j,value\n";vf<<std::setprecision(17)<<"case,column,i,b,x,w\n";
 pf<<std::setprecision(17)<<"case,i,j,c,pw,z\n";
 sf<<std::setprecision(17)<<"case,n,m,trial,delta,status,sign,probe_lower,probe_upper\n";
 rf<<std::setprecision(17)<<"case,i,j,lower,upper\n";
 std::mt19937 rng(68111);int id=0;
 for(int n:{2,8,24})for(int m:{2,4,8}){
  std::vector<double>w(n),diag(n,0),p(m),z(m,1);
  for(int i=0;i<n;++i)w[i]=std::ldexp(1.,i%3-1);
  for(int i=0;i<m;++i)p[i]=std::ldexp(1.,i%3-1);
  std::vector<Triplet>entries;
  for(int i=0;i+1<n;++i){
   const double v=1.+double(rng()%3);diag[i]+=v;diag[i+1]+=v;
   const double q=-v/(w[i]*w[i+1]);entries.push_back({std::size_t(i),std::size_t(i+1),q});entries.push_back({std::size_t(i+1),std::size_t(i),q});
  }
  for(int i=0;i<n;++i)entries.push_back({std::size_t(i),std::size_t(i),(diag[i]+.5)/(w[i]*w[i])});
  auto A=CsrMatrix::from_triplets(n,n,entries);
  std::vector<double>y(n*m),b(n*m),K(m*m);
  for(auto&v:y)v=(int(rng()%17)-8)/8.;
  for(int k=0;k<m;++k){auto f=A.multiply(std::span<const double>(y.data()+k*n,n));std::copy(f.begin(),f.end(),b.begin()+k*n);}
  for(int i=0;i<m;++i)for(int j=0;j<m;++j)for(int k=0;k<n;++k)K[i*m+j]+=b[i*n+k]*y[j*n+k];
  // Deliberately correlated, weighted spring network: S has null along p
  // before diagonal shift; use that direction rather than a diagonal test.
  z=p;
  for(double delta:{-1.,-1e-9,0.,1e-9,1.})for(int trial=0;trial<3;++trial){
   auto x=y; if(trial==0)std::fill(x.begin(),x.end(),0.);
   if(trial==1)for(std::size_t k=0;k<x.size();++k)x[k]+=(k%2?.03125:-.03125);
   auto c=K;
   for(int i=0;i<m;++i)for(int j=0;j<m;++j)c[i*m+j]+=(i==j?(m-1)/(p[i]*p[i])+delta:-1/(p[i]*p[j]));
   auto result=certify_csr_schur(A,m,b,c,x,w,p,z);
   A.for_each_nonzero([&](std::size_t i,std::size_t j,double v){af<<id<<','<<i<<','<<j<<','<<v<<'\n';});
   for(int j=0;j<m;++j)for(int i=0;i<n;++i)vf<<id<<','<<j<<','<<i<<','<<b[j*n+i]<<','<<x[j*n+i]<<','<<w[i]<<'\n';
   for(int i=0;i<m;++i)for(int j=0;j<m;++j)pf<<id<<','<<i<<','<<j<<','<<c[i*m+j]<<','<<p[i]<<','<<z[i]<<'\n';
   sf<<id<<','<<n<<','<<m<<','<<trial<<','<<delta<<','<<int(result.status)<<','<<int(result.sign)<<','<<result.direction_lower<<','<<result.direction_upper<<'\n';
   if(result.status==SchurStatus::Enclosed)for(int i=0;i<m;++i)for(int j=0;j<m;++j)rf<<id<<','<<i<<','<<j<<','<<result.lower[i*m+j]<<','<<result.upper[i*m+j]<<'\n';
   ++id;
  }
 }
 std::cout<<id<<" native Schur sweeps\n";
}
