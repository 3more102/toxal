#include "toxal/linalg/certified_affine_envelope.hpp"
#include "toxal/linalg/affine_residual_envelope.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <vector>
using namespace toxal::linalg;
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 std::ofstream lines(out/"lines.csv"),data(out/"results.csv");
 lines<<std::setprecision(std::numeric_limits<double>::max_digits10);data<<std::setprecision(std::numeric_limits<long double>::max_digits10);
 lines<<"case,index,left,right\n";data<<"case,budget,maxdepth,absolute_tol,relative_tol,status,lower,upper,leaves,splits,linear_leaves,depth,hull_estimate\n";
 std::mt19937 rng(20270105);
 int id=0;
 for(int n:{1,2,4,8,16,32})for(int rep=0;rep<20;++rep,++id){
  std::vector<Binary64AffineLine> v;
  for(int j=0;j<n;++j){
   const double a=double(int(rng()%2049)-1024)/32.,b=rep%3==0?a:double(int(rng()%2049)-1024)/32.;
   const int exponent=rep%4==0?800:rep%4==1?-800:0;
   v.push_back({std::ldexp(a,exponent),std::ldexp(b,exponent)});
  }
  if(id==0)v={{-1,1}};
  if(id==1)v={{1,0},{0,2}};
  if(id==2)v={{0,0}};
  if(id==3){const double t=std::numeric_limits<double>::denorm_min();v={{-t,t}};}
  if(id==4)v={{1e308,1e308}};
  if(id==5)v={{-std::numeric_limits<double>::max(),std::numeric_limits<double>::max()}};
  for(std::size_t i=0;i<v.size();++i)lines<<id<<','<<i<<','<<v[i].left<<','<<v[i].right<<'\n';
  std::vector<AffineEndpointLine> h;for(const auto& x:v)h.push_back({x.left,x.right});
  const auto hull=integrate_absolute_affine_envelope(h);
  for(std::size_t cap:{1,4,64,4096}){
   CertifiedEnvelopeOptions o;o.maximum_leaves=cap;o.absolute_tolerance=0;o.relative_tolerance=1e-9;
   const auto r=enclose_affine_absolute_envelope(v,o);
   data<<id<<','<<cap<<','<<o.maximum_depth<<','<<o.absolute_tolerance<<','<<o.relative_tolerance<<','<<int(r.status)<<','<<r.lower<<','<<r.upper<<','<<r.leaves<<','<<r.splits<<','<<r.linear_leaves<<','<<r.deepest_level<<','<<hull.integral<<'\n';
  }
 }
 std::cout<<"120 native cases x4 interval budgets\n";
}
