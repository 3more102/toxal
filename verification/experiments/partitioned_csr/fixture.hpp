#pragma once
#include "toxal/linalg/partitioned_csr.hpp"
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <vector>
namespace partition_fixture {
using namespace toxal::linalg;
inline std::vector<std::size_t> permutation(unsigned side,bool shuffled){
 std::vector<std::size_t> p(static_cast<std::size_t>(side)*side);std::iota(p.begin(),p.end(),0);
 if(shuffled){std::uint64_t x=0x4972a8534e0b19c7ULL;for(std::size_t i=p.size();i>1;--i){x^=x<<13;x^=x>>7;x^=x<<17;std::swap(p[i-1],p[x%i]);}}
 return p;
}
inline CsrMatrix matrix(unsigned side,const std::vector<std::size_t>&p){
 const std::size_t n=p.size();std::vector<Triplet> t;t.reserve(5*n);
 for(unsigned y=0;y<side;++y)for(unsigned x=0;x<side;++x){
  const auto i=static_cast<std::size_t>(y)*side+x;double d=.25;
  auto add=[&](std::size_t j){double w=1.+static_cast<double>((i+j)%7)/8.;t.push_back({p[i],p[j],-w});d+=w;};
  if(x)add(i-1);if(x+1<side)add(i+1);if(y)add(i-side);if(y+1<side)add(i+side);
  t.push_back({p[i],p[i],d});
 }
 return CsrMatrix::from_triplets(n,n,t);
}
inline std::vector<double> input(std::size_t n,unsigned q){
 std::vector<double>x(n);for(std::size_t i=0;i<n;++i)x[i]=static_cast<double>(static_cast<int>((i*73+q*41)%251)-125)/64.;return x;
}
}
