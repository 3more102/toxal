#include "toxal/fvm/capacity_projection_error_3d.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
using namespace toxal::fvm;
namespace {
std::size_t count(const CartesianCellFaces3D& f){std::size_t n=1;for(auto& a:f)n*=a.size()-1;return n;}
std::vector<double> faces(std::mt19937& rng,double l,double r,int n){
 std::vector<int> p;for(int j=1;j<32;++j)p.push_back(j);std::shuffle(p.begin(),p.end(),rng);p.resize(static_cast<std::size_t>(n-1));std::sort(p.begin(),p.end());
 std::vector<double> q{l};for(int j:p)q.push_back(l+(r-l)*j/32.);q.push_back(r);return q;
}
}
int main(int argc,char** argv){
 if(argc!=2)return 2;
 std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 std::ofstream geometry(out/"faces.csv"),source(out/"source.csv"),dest(out/"destination.csv"),summary(out/"summary.csv");
 for(auto* f:{&geometry,&source,&dest,&summary})*f<<std::setprecision(std::numeric_limits<long double>::max_digits10);
 geometry<<"case,grid,axis,index,coordinate\n";source<<"case,index,capacity,field\n";
 dest<<"case,index,trial,projected,projection_loss,mismatch,direct\n";
 summary<<"case,status,terms,projection_loss,mismatch,direct,identity_defect\n";
 std::mt19937 rng(20270102);
 for(int id=0;id<100;++id){
  CartesianCellFaces3D s,d;
  for(std::size_t a=0;a<3;++a){double l=id%5==0?-0.3:0,r=id%5==0?0.7:1;
   s[a]=faces(rng,l,r,1+int(rng()%5));d[a]=faces(rng,l,r,1+int(rng()%5));}
  if(id<4){s={{{0,.5,1},{0,1},{0,1}}};d={{{0,1},{0,1},{0,1}}};}
  if(id==2){s={{{0,1,2,3},{0,1},{0,1}}};d={{{0,3},{0,1},{0,1}}};}
  std::vector<double> c(count(s)),u(c.size()),v(count(d));
  const double offset=id%4==0?0x1p40:0;
  for(std::size_t i=0;i<c.size();++i){
   c[i]=std::ldexp(1.+double(rng()%64)/64.,int(rng()%41)-20);
   u[i]=offset+double(int(rng()%201)-100)/64.;
  }
  for(auto& a:v)a=offset+double(int(rng()%201)-100)/64.;
  if(id==0){c={1,9};u={100,300};v={200};}
  if(id==1){c={1,1};u={0x1p40-1,0x1p40+1};v={0x1p40};}
  if(id==2){c={1,1,1};u={1e20,-1e20,1};v={0};}
  if(id==3){c={1,1};u={0x1p40,std::nextafter(0x1p40,std::numeric_limits<double>::infinity())};v={u[1]};}
  for(int g=0;g<2;++g){const auto& f=g?s:d;for(std::size_t a=0;a<3;++a)for(std::size_t i=0;i<f[a].size();++i)geometry<<id<<','<<g<<','<<a<<','<<i<<','<<f[a][i]<<'\n';}
  for(std::size_t i=0;i<c.size();++i)source<<id<<','<<i<<','<<c[i]<<','<<u[i]<<'\n';
  const auto r=audit_capacity_projection_3d(s,d,c,u,v);
  summary<<id<<','<<int(r.status)<<','<<r.overlap_terms<<','<<r.projection_loss<<','<<r.trial_mismatch<<','<<r.direct_discrepancy<<','<<r.relative_identity_defect<<'\n';
  if(r.status!=CapacityTransferStatus::Available)return 3;
  for(std::size_t i=0;i<r.cells.size();++i){const auto& q=r.cells[i];dest<<id<<','<<i<<','<<v[i]<<','<<q.projected_field<<','<<q.projection_loss<<','<<q.trial_mismatch<<','<<q.direct_discrepancy<<'\n';}
 }
 std::cout<<"100 native capacity projection audits\n";
}
