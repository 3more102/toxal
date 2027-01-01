#include "toxal/linalg/csr_condition_bounds.hpp"
#include "alloc_tracker.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <cmath>
using namespace toxal::linalg;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string dir=argv[1];
 auto csv=[&](auto n,auto h){std::ofstream f(dir+"/"+n);f<<std::setprecision(17)<<h<<"\n";return f;};
 auto ma=csv("matrix.csv","id,i,j,a");
 auto su=csv("summary.csv","id,kind,n,estimate_mode,norm_lo,norm_hi,lower,upper,upper_available,null_witness,scaled_upper,candidates,probe_solves,probe_converged,comparison_solves,upper_checks");
 auto wi=csv("witness.csv","id,estimate_mode,kind,i,w");
 auto co=csv("cost.csv","id,estimate_mode,us,peak");
 unsigned id=0;
 auto run=[&](const CsrMatrix&A,int kind){
  auto n=A.rows();
  A.for_each_nonzero([&](auto i,auto j,double v){ma<<id<<','<<i<<','<<j<<','<<v<<"\n";});
  for(int mode=0;mode<2;++mode){
   CsrConditionOptions o;o.maximum_cg_iterations=500;o.maximum_probe_rounds=4;o.try_comparison_scaled_witness=mode==1;
   alloc::start();auto start=std::chrono::steady_clock::now();
   auto r=estimate_symmetric_csr_condition_bounds(A,o);
   auto elapsed=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto mem=alloc::stop();
   su<<id<<','<<kind<<','<<n<<','<<mode<<','<<r.matrix_norm_one_lower<<','<<r.matrix_norm_one_upper<<','<<r.condition_lower<<','<<(r.condition_upper?*r.condition_upper:0)<<','<<bool(r.condition_upper)<<','<<r.exact_null_witness<<','<<r.upper_uses_scaled_witness<<','<<r.lower_candidates<<','<<r.native_probe_solves<<','<<r.native_probe_converged<<','<<r.comparison_solves<<','<<r.upper_witness_assessments<<"\n";
   co<<id<<','<<mode<<','<<elapsed<<','<<mem.peak<<"\n";
   for(std::size_t i=0;i<r.lower_witness.size();++i)wi<<id<<','<<mode<<",0,"<<i<<','<<r.lower_witness[i]<<"\n";
   for(std::size_t i=0;i<r.upper_witness.size();++i)wi<<id<<','<<mode<<",1,"<<i<<','<<r.upper_witness[i]<<"\n";
  }
  ++id;
 };
 for(double s:{1e-200,1.,1e200})run(CsrMatrix::from_triplets(4,4,{{0,0,s},{1,1,2*s},{2,2,1e-10*s},{3,3,1e-5*s}}),0);
 for(unsigned n:{8u,32u,128u})for(int k=0;k<2;++k){
  std::vector<double>e(n+1);
  for(unsigned i=0;i<=n;++i)e[i]=k==0?1.:i%2?1e3:1e-3;
  std::vector<Triplet> t;
  for(unsigned i=0;i<n;++i){t.push_back({i,i,e[i]+e[i+1]});if(i+1<n){t.push_back({i,i+1,-e[i+1]});t.push_back({i+1,i,-e[i+1]});}}
  run(CsrMatrix::from_triplets(n,n,t),k+1);
 }
 for(unsigned n:{6u,10u,12u}){
  std::vector<Triplet>t;for(unsigned i=0;i<n;++i)for(unsigned j=0;j<n;++j)t.push_back({i,j,1./(i+j+1)});
  run(CsrMatrix::from_triplets(n,n,t),3);
 }
 run(CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,-2},{1,0,-2},{1,1,5}}),4);
 std::vector<Triplet> t;for(unsigned i=0;i<3;++i)for(unsigned j=0;j<3;++j)t.push_back({i,j,i==j?1.:.9});
 run(CsrMatrix::from_triplets(3,3,t),5);
 run(CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,1},{1,0,1},{1,1,1}}),6);
 t.clear();for(unsigned i=0;i<3;++i)for(unsigned j=0;j<3;++j)t.push_back({i,j,1});
 run(CsrMatrix::from_triplets(3,3,t),6);
 const double d=0x1p52,q=d-1;
 run(CsrMatrix::from_triplets(2,2,{{0,0,d},{0,1,q},{1,0,q},{1,1,d}}),7);
 for(double s:{1e-308,1e308})run(CsrMatrix::from_triplets(2,2,{{0,0,s},{1,1,1.5*s}}),8);
 std::cout<<id<<" actual CSR systems, "<<id*2<<" diagnostic runs (scaled witness disabled/enabled)\n";
}
