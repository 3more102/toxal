#include "alloc_tracker.hpp"
#include "toxal/linalg/csr_matrix.hpp"
#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <span>
#include <string>
#include <vector>
using namespace toxal::linalg;
using Clock=std::chrono::steady_clock;
template<class T>auto stream(const std::filesystem::path&p,T h){std::ofstream f(p);f<<h<<"\n"<<std::setprecision(17);return f;}
std::uint64_t fnv(std::span<const double> x){
 std::uint64_t h=14695981039346656037ULL;
 for(double a:x){auto b=std::bit_cast<std::uint64_t>(a);for(unsigned j=0;j<8;++j){h^=(b>>(j*8))&255U;h*=1099511628211ULL;}}
 return h;
}
bool bits(std::span<const double>a,std::span<const double>b){
 if(a.size()!=b.size())return false;
 for(std::size_t i=0;i<a.size();++i)if(std::bit_cast<std::uint64_t>(a[i])!=std::bit_cast<std::uint64_t>(b[i]))return false;
 return true;
}
void save(const std::filesystem::path&p,std::span<const double>x){
 std::ofstream f(p,std::ios::binary);
 for(double a:x){auto b=std::bit_cast<std::uint64_t>(a);for(unsigned j=0;j<8;++j)f.put(static_cast<char>((b>>(j*8))&255U));}
}
int main(int argc,char**argv){
 if(argc<2)return 2;const std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 auto summary=stream(dir/"summary.csv","id,requested,used,rows,nnz,hash,bit_equal");
 auto partitions=stream(dir/"partitions.csv","id,requested,worker,first,end,weighted_work");
 auto costs=stream(dir/"cost.csv","id,requested,repeat,us,peak,largest,requests");
 auto inventory=stream(dir/"cases.csv","id,family,n,rows,columns,nnz");
 bool pass=true;unsigned calls=0;
 auto run=[&](const std::string&id,const std::string&family,unsigned n,const CsrMatrix&A,const std::vector<double>&x){
  inventory<<id<<","<<family<<","<<n<<","<<A.rows()<<","<<A.columns()<<","<<A.non_zeros()<<"\n";
  const auto reference=A.multiply(x);save(dir/(id+"_input.bin"),x);save(dir/(id+"_output.bin"),reference);
  std::vector<std::size_t> weights(A.rows()+1,0);
  A.for_each_nonzero([&](auto i,auto,double){++weights[i+1];});
  for(std::size_t i=0;i<A.rows();++i)weights[i+1]+=weights[i]+1;
  for(unsigned requested:{0,1,2,4,8}){
#ifdef BASELINE_ONLY
   if(requested)continue;
#endif
   for(unsigned repeat=0;repeat<3;++repeat){
    alloc::start();const auto start=Clock::now();
    std::vector<double> y;std::vector<std::size_t> boundaries;
    if(!requested){y=A.multiply(x);boundaries={0,A.rows()};}
#ifndef BASELINE_ONLY
    else{auto r=A.multiply_parallel(x,requested);y=std::move(r.values);boundaries=std::move(r.row_boundaries);}
#endif
    const auto us=std::chrono::duration<double,std::micro>(Clock::now()-start).count();auto stat=alloc::stop();
    const bool equal=bits(y,reference);pass=pass&&equal;++calls;
    costs<<id<<","<<requested<<","<<repeat<<","<<us<<","<<stat.peak<<","<<stat.largest<<","<<stat.requests<<"\n";
    if(!repeat){
      summary<<id<<","<<requested<<","<<boundaries.size()-1<<","<<A.rows()<<","<<A.non_zeros()<<","<<fnv(y)<<","<<equal<<"\n";
      for(std::size_t w=1;w<boundaries.size();++w)partitions<<id<<","<<requested<<","<<w-1<<","<<boundaries[w-1]<<","<<boundaries[w]<<","<<weights[boundaries[w]]-weights[boundaries[w-1]]<<"\n";
    }
   }
  }
 };
 // Passive ideal constant-conductivity 7-point finite-difference operator,
 // homogeneous outer Dirichlet slots omitted. Coordinates are grid indices.
 for(unsigned n:{32,48,64}){
    const std::size_t N=std::size_t(n)*n*n;
    std::vector<Triplet> e;e.reserve(7*N);
    for(unsigned k=0;k<n;++k)for(unsigned j=0;j<n;++j)for(unsigned i=0;i<n;++i){
      auto r=(std::size_t(k)*n+j)*n+i;
      if(k)e.push_back({r,r-std::size_t(n)*n,-1});
      if(j)e.push_back({r,r-n,-1});
      if(i)e.push_back({r,r-1,-1});
      e.push_back({r,r,6});
      if(i+1<n)e.push_back({r,r+1,-1});
      if(j+1<n)e.push_back({r,r+n,-1});
      if(k+1<n)e.push_back({r,r+std::size_t(n)*n,-1});
    }
    auto A=CsrMatrix::from_triplets(N,N,e);std::vector<Triplet>().swap(e);
    std::vector<double>x(N),z(N);const double pi=std::acos(-1.);
    for(unsigned k=0;k<n;++k)for(unsigned j=0;j<n;++j)for(unsigned i=0;i<n;++i){
      auto r=(std::size_t(k)*n+j)*n+i;
      x[r]=double((i+1)*(i+1)+(j+1)*(j+1)+(k+1)*(k+1));
      z[r]=std::sin(pi*(i+1)/(n+1))*std::sin(pi*(j+1)/(n+1))*std::sin(pi*(k+1)/(n+1));
    }
    run("grid"+std::to_string(n)+"_poly","grid_poly",n,A,x);
    run("grid"+std::to_string(n)+"_sine","grid_sine",n,A,z);
 }
 {constexpr std::size_t N=8192,d=1024;std::vector<Triplet> e;
  for(std::size_t i=0;i<N;++i)for(std::size_t j=0;j<(i<128?d:1);++j)e.push_back({i,j,1});
  auto A=CsrMatrix::from_triplets(N,d,e);std::vector<double>x(d);
  for(unsigned j=0;j<d;++j)x[j]=int(j%31)-15;
  run("skew","skew",0,A,x);}
 for(std::size_t N:{8192U,131072U}){std::vector<Triplet>e;const double max=std::numeric_limits<double>::max(),tiny=std::numeric_limits<double>::denorm_min();
  for(std::size_t i=0;i<N;++i)switch(i%6){
   case 0:e.insert(e.end(),{{i,0,max},{i,1,-max},{i,2,1}});break;
   case 1:e.insert(e.end(),{{i,2,1e16},{i,3,1},{i,4,-1e16}});break;
   case 2:e.push_back({i,5,tiny});break;
   case 3:e.insert(e.end(),{{i,6,1},{i,7,-1}});break;
   case 4:break;
   case 5:e.insert(e.end(),{{i,2,3},{i,4,5}});break;
  }
  auto A=CsrMatrix::from_triplets(N,8,e);std::vector<double>x{2,2,1,1,1,1.5,
   std::numeric_limits<double>::infinity(),std::numeric_limits<double>::infinity()};
  run(N==8192?"extreme":"extreme_large","extreme",0,A,x);}
 std::cout<<calls<<" native SpMV calls; all rows bit-identical="<<pass<<"\n";
 return pass?0:1;
}
