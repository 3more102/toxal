#include "toxal/fvm/capacity_weighted_cell_transfer_3d.hpp"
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
std::size_t cells(const CartesianCellFaces3D& a){std::size_t n=1;for(auto& f:a)n*=f.size()-1;return n;}
std::vector<double> faces(std::mt19937& g,double left,double right,int n){
 std::vector<int> q;for(int v=1;v<64;++v)q.push_back(v);
 std::shuffle(q.begin(),q.end(),g);q.resize(static_cast<std::size_t>(n-1));std::sort(q.begin(),q.end());
 std::vector<double> a{left};for(int v:q)a.push_back(left+(right-left)*v/64.);a.push_back(right);return a;
}
}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 std::ofstream geo(out/"faces.csv"),in(out/"source.csv"),res(out/"destination.csv"),sum(out/"summary.csv");
 for(auto* p:{&geo,&in,&res,&sum})*p<<std::setprecision(std::numeric_limits<long double>::max_digits10);
 geo<<"case,grid,axis,index,coordinate\n";in<<"case,index,capacity,temperature\n";
 res<<"case,index,capacity,temperature,baseline_temperature\n";
 sum<<"case,status,source_cells,destination_cells,terms,capacity_defect,energy_defect,max_local_energy_defect\n";
 std::mt19937 rng(20270101);
 for(int case_id=0;case_id<100;++case_id){
  CartesianCellFaces3D s,d;
  for(std::size_t a=0;a<3;++a){
   const double left=case_id%5==0?-0.3:double(a)-2,right=case_id%5==0?0.7:double(a)+1;
   s[a]=faces(rng,left,right,1+int(rng()%5));d[a]=faces(rng,left,right,1+int(rng()%5));
  }
  if(case_id==0){s={{{0,.5,1},{0,1},{0,1}}};d={{{0,1},{0,1},{0,1}}};}
  if(case_id>=98){s={{{0,.5,1},{0,1},{0,1}}};d={{{0,1},{0,1},{0,1}}};}
  std::vector<double> c(cells(s)),t(cells(s));
  for(std::size_t j=0;j<c.size();++j){
   c[j]=std::ldexp(1.0+double(rng()%256)/256.,case_id%4==0?int(rng()%201)-100:int(rng()%12)-5);
   t[j]=case_id%7==0?290.:double(rng()%4096)/8.;
  }
  if(case_id==0){c={1,9};t={100,300};}
  if(case_id==98){c={1e300,1e300};t={1e100,2e100};}
  if(case_id==99){c={1,1};t={std::numeric_limits<double>::denorm_min(),0};}
  for(int grid=0;grid<2;++grid){const auto& f=grid?s:d;for(std::size_t a=0;a<3;++a)for(std::size_t i=0;i<f[a].size();++i)geo<<case_id<<','<<grid<<','<<a<<','<<i<<','<<f[a][i]<<'\n';}
  for(std::size_t i=0;i<c.size();++i)in<<case_id<<','<<i<<','<<c[i]<<','<<t[i]<<'\n';
  auto r=transfer_capacity_weighted_temperature_3d(s,d,c,t);
  sum<<case_id<<','<<int(r.status)<<','<<c.size()<<','<<cells(d)<<','<<r.overlap_terms<<','<<r.relative_capacity_defect<<','<<r.relative_energy_defect<<','<<r.maximum_local_relative_energy_defect<<'\n';
  if(r.status==CapacityTransferStatus::Available){
   auto baseline=transfer_cell_averages_3d(s,d,t);
   for(std::size_t i=0;i<r.temperature.size();++i)res<<case_id<<','<<i<<','<<r.volumetric_capacity[i]<<','<<r.temperature[i]<<','<<baseline[i]<<'\n';
  }
 }
 std::cout<<"100 native remap cases\n";
}
