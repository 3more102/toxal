#include "toxal/linalg/csr_goal_certificate.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
using namespace toxal::linalg;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path d=argv[1];std::filesystem::create_directories(d);
 std::ofstream mf(d/"matrix.csv"),vf(d/"vectors.csv"),sf(d/"summary.csv");
 mf<<std::setprecision(17)<<"case,i,j,value\n";
 vf<<std::setprecision(17)<<"case,i,b,c,x,z,w\n";
 sf<<std::setprecision(17)<<"case,n,kind,trial,status,lower,upper,center_lo,center_hi,radius,min_diagonal,primal_norm,dual_norm\n";
 std::mt19937 rng(63101);int id=0;
 for(int n:{2,4,8,16,32})for(int kind=0;kind<4;++kind){
  std::vector<double>w(n,1),diag(n,0),p(n),q(n),b(n),c(n);
  if(kind==1||kind==2)for(int i=0;i<n;++i)w[i]=std::ldexp(1.,(i%5)-2);
  std::vector<Triplet>e;
  for(int i=0;i+1<n;++i){
    double v=1.+double(rng()%4); if(kind==3&&i%2)v=-v;
    diag[i]+=std::abs(v);diag[i+1]+=std::abs(v);
    double f=v/(w[i]*w[i+1]);e.push_back({std::size_t(i),std::size_t(i+1),f});e.push_back({std::size_t(i+1),std::size_t(i),f});
  }
  for(int i=0;i<n;++i){e.push_back({std::size_t(i),std::size_t(i),(diag[i]+(kind==2?.125:2.))/(w[i]*w[i])});p[i]=(int(rng()%17)-8)/8.;q[i]=(int(rng()%17)-8)/8.;}
  auto A=CsrMatrix::from_triplets(n,n,e);b=A.multiply(p);c=A.multiply(q);
  for(int trial=0;trial<4;++trial,++id){
    std::vector<double>x=p,z=q,weight=w;
    for(int i=0;i<n;++i){x[i]+=(i%2?.125:-.125);if(trial==0)z[i]=0;else if(trial==1)z[i]+=(i%2?.25:-.25);else if(trial==2)z[i]+=(i%2?0x1p-12:-0x1p-12);}
    if(trial==0&&kind==2)std::fill(weight.begin(),weight.end(),1);
    A.for_each_nonzero([&](std::size_t i,std::size_t j,double v){mf<<id<<','<<i<<','<<j<<','<<v<<'\n';});
    for(int i=0;i<n;++i)vf<<id<<','<<i<<','<<b[i]<<','<<c[i]<<','<<x[i]<<','<<z[i]<<','<<weight[i]<<'\n';
    auto r=certify_csr_goal(A,b,c,x,z,weight);
    sf<<id<<','<<n<<','<<kind<<','<<trial<<','<<int(r.status)<<','<<r.lower<<','<<r.upper<<','<<r.correction_lower<<','<<r.correction_upper<<','<<r.error_radius<<','<<r.minimum_diagonal_lower<<','<<r.primal_weighted_norm_upper<<','<<r.dual_weighted_norm_upper<<'\n';
  }
 }
 std::cout<<id<<" native goal cases\n";
}
