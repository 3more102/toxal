#include "toxal/linalg/csr_block_response.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
using namespace toxal::linalg;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path d=argv[1];std::filesystem::create_directories(d);
 std::ofstream af(d/"matrix.csv"),vf(d/"vectors.csv"),sf(d/"summary.csv"),rf(d/"bounds.csv");
 af<<std::setprecision(17)<<"case,i,j,value\n";
 vf<<std::setprecision(17)<<"case,column,i,b,x,w\n";
 sf<<std::setprecision(17)<<"case,n,m,mode,weighted,status,min_diagonal\n";
 rf<<std::setprecision(17)<<"case,i,j,lower,upper,residual_upper\n";
 std::mt19937 rng(68020);int id=0;
 for(int n:{2,4,8,16,32})for(int m:{2,4,8}){
  std::vector<double>w(n,1),diag(n,0);const bool weighted=(n+m)%3!=0;
  if(weighted)for(int i=0;i<n;++i)w[i]=std::ldexp(1.,(i%5)-2);
  std::vector<Triplet>entries;
  for(int i=0;i+1<n;++i){
   const double v=(1.+double(rng()%4))*(i%2?1:-1);
   diag[i]+=std::abs(v);diag[i+1]+=std::abs(v);
   const double q=v/(w[i]*w[i+1]);
   entries.push_back({std::size_t(i),std::size_t(i+1),q});entries.push_back({std::size_t(i+1),std::size_t(i),q});
  }
  for(int i=0;i<n;++i)entries.push_back({std::size_t(i),std::size_t(i),(diag[i]+.5)/(w[i]*w[i])});
  auto A=CsrMatrix::from_triplets(n,n,entries);
  std::vector<double>solution(n*m);
  for(auto&v:solution)v=(int(rng()%17)-8)/8.;
  for(int mode=0;mode<5;++mode){
   if(mode==4&&!weighted)continue; // unweighted witness stress on scaled A
   auto y=solution,x=solution,ww=w;
   if(mode==0)std::fill(x.begin(),x.end(),0);
   if(mode==1||mode==3||mode==4)for(std::size_t i=0;i<x.size();++i)x[i]+=(i%2?.0625:-.0625);
   if(mode==3){
    for(int i=0;i<n;++i){y[n+i]=y[i];x[n+i]=x[i];}
    if(m>2)for(int i=0;i<n;++i){y[(m-1)*n+i]=0;x[(m-1)*n+i]=0;}
   }
   if(mode==4)std::fill(ww.begin(),ww.end(),1);
   std::vector<double>b(n*m);
   for(int k=0;k<m;++k){
    auto f=A.multiply(std::span<const double>(y.data()+k*n,n));
    std::copy(f.begin(),f.end(),b.begin()+k*n);
   }
   auto cert=certify_csr_block_response(A,m,b,x,ww);
   A.for_each_nonzero([&](std::size_t i,std::size_t j,double v){af<<id<<','<<i<<','<<j<<','<<v<<'\n';});
   for(int k=0;k<m;++k)for(int i=0;i<n;++i)vf<<id<<','<<k<<','<<i<<','<<b[k*n+i]<<','<<x[k*n+i]<<','<<ww[i]<<'\n';
   sf<<id<<','<<n<<','<<m<<','<<mode<<','<<weighted<<','<<int(cert.status)<<','<<cert.minimum_diagonal_lower<<'\n';
   if(cert.status==BlockResponseStatus::Certified){
    for(int i=0;i<m;++i)for(int j=0;j<m;++j){auto k=i*m+j;rf<<id<<','<<i<<','<<j<<','<<cert.lower[k]<<','<<cert.upper[k]<<','<<cert.residual_upper[k]<<'\n';}
   }
   ++id;
  }
 }
 std::cout<<id<<" native block response cases\n";
}
