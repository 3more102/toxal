#pragma once
#include "toxal/linalg/algebraic_multigrid.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
namespace fixture {
using namespace toxal::linalg;
struct Fixture{CsrMatrix A;std::vector<double>x,b;std::vector<size_t>order;};
inline Fixture make(size_t n,int power,bool rotate,bool permute,bool mixed,bool low_mode=false){
 double strong=std::ldexp(1.,power);
 const size_t N=n*n;std::vector<size_t> order(N);std::iota(order.begin(),order.end(),0);
 if(permute){std::mt19937 gen(345);std::shuffle(order.begin(),order.end(),gen);}
 std::vector<Triplet> tr;std::vector<double>d(N),x(N);
 auto w=[&](size_t i,size_t j,bool horizontal){
  bool r=rotate;if(mixed)r=(i/n>=n/2&&j/n>=n/2)?!rotate:rotate;
  return horizontal!=r?strong:1.;
 };
 for(size_t y=0;y<n;y++)for(size_t j=0;j<n;j++){
  size_t i=y*n+j;
  auto edge=[&](size_t k,bool hor){double a=w(i,k,hor);tr.push_back({order[i],order[k],-a});tr.push_back({order[k],order[i],-a});d[i]+=a;d[k]+=a;};
  if(j+1<n)edge(i+1,true);if(y+1<n)edge(i+n,false);
  // Only weak-direction boundaries anchored, preserving high anisotropy.
  if(mixed||rotate){if(j==0||j+1==n)d[i]+=1.;}
  if(mixed||!rotate){if(y==0||y+1==n)d[i]+=1.;}
  double a=rotate?double(y):double(j),b=rotate?double(j):double(y);
  x[order[i]]=low_mode?std::sin(.01*a)*std::cos(.7*b)+std::cos(.3*b):std::sin(.13*a)*std::cos(.31*b)+.2*std::sin(.71*(a+b));
 }
 for(size_t i=0;i<N;i++)tr.push_back({order[i],order[i],d[i]});
 auto A=CsrMatrix::from_triplets(N,N,tr);auto b=A.multiply(x);return {std::move(A),std::move(x),std::move(b),std::move(order)};
}
}
