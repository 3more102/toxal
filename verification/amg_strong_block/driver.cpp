#include <array>
#include "fixture.hpp"
#include <iostream>
#include <iomanip>
#include <chrono>
using namespace fixture;
int main(int argc,char**){
 std::cout<<std::setprecision(17);size_t id=0;
 auto run=[&](size_t n,int power,bool rotate,bool perm,bool mixed,size_t block){
  auto f=make(n,power,rotate,perm,mixed,true);
  AlgebraicMultigridOptions point,strong;strong.smoother_block_size=block;
  std::array<AlgebraicMultigridResult,4> results;
  std::array<double,4> times{};
  for(size_t k=0;k<4;k++){SolverOptions o{k<2?1000u:50u,1e-9,1e-13,PreconditionerType::None};auto start=std::chrono::steady_clock::now();results[k]=solve_algebraic_multigrid_cg(f.A,f.b,o,k%2?strong:point);times[k]=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();}
  if(argc>1){std::cout<<id++<<','<<n<<','<<power<<','<<rotate<<','<<perm<<','<<mixed<<','<<block;for(auto t:times)std::cout<<','<<t;for(auto& r:results)std::cout<<','<<r.solver.iterations<<','<<r.solver.converged;std::cout<<'\n';return;}
  std::cout<<"R,"<<id<<','<<n<<','<<power<<','<<rotate<<','<<perm<<','<<mixed<<','<<block<<'\n';
  f.A.for_each_nonzero([&](size_t i,size_t j,double v){std::cout<<"A,"<<id<<','<<i<<','<<j<<','<<v<<'\n';});
  for(size_t k=0;k<4;k++){
   auto& r=results[k];std::cout<<"S,"<<id<<','<<k<<','<<r.solver.converged<<','<<r.solver.iterations<<','<<r.solver.residual_norm<<','<<r.solver.initial_residual_norm<<','<<r.inverse_applications<<'\n';
   for(size_t i=0;i<r.level_sizes.size();i++)std::cout<<"L,"<<id<<','<<k<<','<<i<<','<<r.level_sizes[i]<<','<<r.level_nonzeros[i]<<','<<r.level_smoother_blocks[i]<<','<<r.level_max_smoother_block[i]<<','<<r.level_smoother_factor_entries[i]<<'\n';
  }
  for(size_t i=0;i<f.x.size();i++){std::cout<<"X,"<<id<<','<<i<<','<<f.x[i]<<','<<f.b[i];for(auto& r:results)std::cout<<','<<r.solver.solution[i];std::cout<<'\n';}
  ++id;
 };
 run(24,0,false,false,false,32);run(24,0,false,true,false,32);run(32,8,false,true,false,32);
 run(32,16,false,false,false,32);run(32,16,false,true,false,32);run(32,24,false,true,false,32);
 run(32,16,true,true,false,32);run(32,12,false,true,true,32);
 run(64,16,false,true,false,32);run(64,24,false,true,false,32);run(32,16,false,true,false,16);run(64,16,false,true,false,64);
 if(argc==1){
  for(bool perm:{false,true})for(size_t levels:{1,32}){
   auto f=make(5,12,false,perm,false);AlgebraicMultigridOptions o;o.coarse_size=2;o.max_levels=levels;o.smoother_block_size=5;
   std::cout<<"Q,"<<id<<','<<f.A.rows()<<','<<levels<<','<<perm<<'\n';
   f.A.for_each_nonzero([&](size_t i,size_t j,double v){std::cout<<"A,"<<id<<','<<i<<','<<j<<','<<v<<'\n';});
   for(size_t j=0;j<f.A.rows();j++){std::vector<double>b(f.A.rows());b[j]=1;auto x=apply_algebraic_multigrid(f.A,b,o);for(size_t i=0;i<x.size();i++)std::cout<<"B,"<<id<<','<<i<<','<<j<<','<<x[i]<<'\n';}
   ++id;
  }
 }
}
