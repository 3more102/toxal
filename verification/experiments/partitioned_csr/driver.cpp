#include "fixture.hpp"
#include <chrono>
#include <bit>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
using namespace partition_fixture;using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
double dot(const std::vector<double>&a,const std::vector<double>&b){long double s=0;for(size_t i=0;i<a.size();++i)s+=static_cast<long double>(a[i])*b[i];return static_cast<double>(s);}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path d=argv[1];std::filesystem::create_directories(d);
 std::ofstream ss(d/"summary.csv"),sample(d/"samples.csv"),mp(d/"permutation.csv"),timing(d/"timing.csv"),cg(d/"cg.csv"),cf(d/"cg_fields.csv");
 for(auto* f:{&ss,&sample,&mp,&timing,&cg,&cf})*f<<std::setprecision(17);
 ss<<"case,side,shuffled,partitions,workers,input,rows,nnz,ghost,peers,max_rows,max_nnz,max_ghost,payload,ghost_bytes,dot,norm,vector_digest\n";
 sample<<"case,row,value\n";mp<<"side,shuffled,coordinate,row\n";timing<<"config,side,shuffled,partitions,workers,constructor_seconds,apply_mean_seconds,serial_matvec_mean_seconds\n";
 cg<<"case,side,shuffled,partitions,workers,iterations,residual,solution_max_error\n";cf<<"case,row,solution\n";
 unsigned id=0,cgid=0,config=0;
 for(unsigned side:{16,32,64,128})for(bool shuffled:{false,true}){
  const auto p=permutation(side,shuffled);const auto A=matrix(side,p);auto n=A.rows();
  for(size_t i=0;i<n;++i)mp<<side<<','<<shuffled<<','<<i<<','<<p[i]<<'\n';
  for(unsigned parts:{1,2,4,8,16}){
   const auto b=contiguous_partition_boundaries(n,parts);std::set<unsigned> ws{1,std::min(parts,4u),std::min(parts,8u)};
   for(auto workers:ws){
    ++config;auto start=Clock::now();PartitionedCsrOperator op(A,b,workers);double setup=elapsed(start),apply=0.,serial=0.;
    for(unsigned q=0;q<3;++q){
     ++id;auto x=input(n,q);start=Clock::now();auto r=op.apply(x);apply+=elapsed(start);
     start=Clock::now();auto y=A.multiply(x);serial+=elapsed(start);
     if(y!=r.values)throw std::runtime_error("Partitioned/native full product differs");
     std::uint64_t digest=14695981039346656037ULL;for(double v:r.values){digest^=std::bit_cast<std::uint64_t>(v);digest*=1099511628211ULL;}
     const auto&m=op.metrics();
     ss<<id<<','<<side<<','<<shuffled<<','<<parts<<','<<workers<<','<<q<<','<<n<<','<<m.coefficients<<','<<m.ghost_values<<','<<m.neighbor_pairs<<','<<m.max_partition_rows<<','<<m.max_partition_coefficients<<','<<m.max_partition_ghosts<<','<<m.logical_persistent_payload_bytes<<','<<m.logical_ghost_bytes_per_apply<<','<<r.input_output_dot<<','<<r.output_l2_norm<<','<<digest<<'\n';
     for(unsigned z=0;z<=20;++z){size_t i=(n-1)*z/20;sample<<id<<','<<i<<','<<r.values[i]<<'\n';}
    }
    timing<<config<<','<<side<<','<<shuffled<<','<<parts<<','<<workers<<','<<setup<<','<<apply/3<<','<<serial/3<<'\n';
    // Generic SPD CG fixture to demonstrate repeated ghost refresh over
    // independent input vectors, not a new production PCG algorithm.
    if(side==32&&((parts==1&&workers==1)||(parts==4&&workers==4)||(parts==8&&workers==8))){
     ++cgid;auto truth=input(n,7),rhs=A.multiply(truth);std::vector<double> v(n),r=rhs,direction=r;double rr=dot(r,r),initial=rr;unsigned it=0;
     for(;it<200&&rr>initial*1e-22;++it){
      auto step=op.apply(direction);if(!(step.input_output_dot>0))throw std::runtime_error("Non-SPD fixture");
      const double alpha=rr/step.input_output_dot;for(size_t j=0;j<n;++j){v[j]+=alpha*direction[j];r[j]-=alpha*step.values[j];}
      double nrr=dot(r,r);const double beta=nrr/rr;rr=nrr;for(size_t j=0;j<n;++j)direction[j]=r[j]+beta*direction[j];
     }
     auto av=op.apply(v);for(size_t j=0;j<n;++j)r[j]=av.values[j]-rhs[j];
     double e=0.;for(size_t j=0;j<n;++j){e=std::max(e,std::abs(v[j]-truth[j]));cf<<cgid<<','<<j<<','<<v[j]<<'\n';}
     cg<<cgid<<','<<side<<','<<shuffled<<','<<parts<<','<<workers<<','<<it<<','<<std::sqrt(dot(r,r))<<','<<e<<'\n';
    }
   }
  }
 }
 std::cout<<id<<" partitioned CSR products, "<<cgid<<" native CG workload controls\n";
}
