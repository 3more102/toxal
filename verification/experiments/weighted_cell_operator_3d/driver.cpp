#include "toxal/fvm/weighted_cell_operator_3d.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
using namespace toxal::fvm;
namespace {
std::size_t count(const CartesianCellFaces3D& a){std::size_t n=1;for(const auto& f:a)n*=f.size()-1;return n;}
std::vector<double> faces(std::mt19937& rng,double l,double r,int n){
 std::vector<int> p;for(int j=1;j<32;++j)p.push_back(j);std::shuffle(p.begin(),p.end(),rng);p.resize(static_cast<std::size_t>(n-1));std::sort(p.begin(),p.end());
 std::vector<double> q{l};for(int j:p)q.push_back(l+(r-l)*j/32.);q.push_back(r);return q;
}
using clock_type=std::chrono::steady_clock;
double elapsed(clock_type::time_point a){return std::chrono::duration<double>(clock_type::now()-a).count();}
}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 std::ofstream geom(out/"faces.csv"),source(out/"source.csv"),dest(out/"destination.csv"),summary(out/"summary.csv"),cost(out/"cost.csv");
 for(auto* f:{&geom,&source,&dest,&summary,&cost})*f<<std::setprecision(std::numeric_limits<long double>::max_digits10);
 geom<<"case,grid,axis,index,coord\n";source<<"case,index,capacity,input,mass,transpose,weighted_adjoint\n";
 dest<<"case,index,probe,mass,forward\n";summary<<"case,terms,column_mass_defect\n";
 cost<<"n,cells,terms,repetitions,build_seconds,reuse_forward_seconds,rebuild_remap_seconds,max_reuse_delta\n";
 std::mt19937 rng(20270103);
 for(int id=0;id<96;++id){
  CartesianCellFaces3D s,d;
  for(std::size_t a=0;a<3;++a){double l=id%5==0?-0.3:0,r=id%5==0?0.7:1;
   s[a]=faces(rng,l,r,1+int(rng()%5));d[a]=faces(rng,l,r,1+int(rng()%5));}
  std::vector<double> c(count(s)),u(c.size()),v(count(d));
  for(std::size_t i=0;i<c.size();++i){c[i]=std::ldexp(1.+double(rng()%64)/64.,int(rng()%61)-30);u[i]=double(int(rng()%201)-100)/64.;}
  for(auto& q:v)q=double(int(rng()%201)-100)/64.;
  const auto op=WeightedCellOperator3D::build(s,d,c);
  if(op.status()!=CapacityTransferStatus::Available)return 3;
  const auto p=op.forward(u),pt=op.transpose(v),a=op.weighted_adjoint(v);
  if(p.status!=CapacityTransferStatus::Available||pt.status!=p.status||a.status!=p.status)return 4;
  for(int g=0;g<2;++g){const auto& f=g?s:d;for(std::size_t j=0;j<3;++j)for(std::size_t i=0;i<f[j].size();++i)geom<<id<<','<<g<<','<<j<<','<<i<<','<<f[j][i]<<'\n';}
  for(std::size_t i=0;i<c.size();++i)source<<id<<','<<i<<','<<c[i]<<','<<u[i]<<','<<op.source_mass()[i]<<','<<pt.field[i]<<','<<a.field[i]<<'\n';
  for(std::size_t i=0;i<v.size();++i)dest<<id<<','<<i<<','<<v[i]<<','<<op.destination_mass()[i]<<','<<p.field[i]<<'\n';
  summary<<id<<','<<op.overlap_terms()<<','<<op.maximum_column_mass_defect()<<'\n';
 }
 // Measured host-dependent reuse experiment. The positive field is identical
 // in both algorithms; compare every output. Rebuild baseline is G6T18 API.
 for(int n:{16,32,64}){
  CartesianCellFaces3D s,d;for(std::size_t a=0;a<3;++a){
   for(int i=0;i<=n;++i){s[a].push_back(double(i)/n);d[a].push_back(i==0?0.:i==n?1.:(double(i)+.5)/n);}}
  std::vector<double> c(count(s)),u(c.size());for(std::size_t i=0;i<c.size();++i){c[i]=1.+double(i%17)/16.;u[i]=280.+double(i%37);}
  auto start=clock_type::now();const auto op=WeightedCellOperator3D::build(s,d,c);const double build=elapsed(start);if(op.status()!=CapacityTransferStatus::Available)return 5;
  constexpr int repetitions=5;double reuse=0,rebuild=0,maxerr=0;
  for(int rep=0;rep<repetitions;++rep){
   for(auto& t:u)t+=1;
   start=clock_type::now();const auto a=op.forward(u);reuse+=elapsed(start);
   start=clock_type::now();const auto b=transfer_capacity_weighted_temperature_3d(s,d,c,u);rebuild+=elapsed(start);
   if(a.status!=b.status||a.status!=CapacityTransferStatus::Available)return 6;
   for(std::size_t j=0;j<a.field.size();++j)maxerr=std::max(maxerr,std::abs(a.field[j]-b.temperature[j]));
  }
  if(maxerr>1e-10)return 7;
  cost<<n<<','<<c.size()<<','<<op.overlap_terms()<<','<<repetitions<<','<<build<<','<<reuse<<','<<rebuild<<','<<maxerr<<'\n';
 }
 std::cout<<"96 native operator cases plus measured reuse stress\n";
}
