#include "toxal/linalg/compatible_graph_laplacian.hpp"
#include "alloc_tracker.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <algorithm>
#include <cmath>
using namespace toxal::linalg;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string dir=argv[1];
 auto csv=[&](auto n,auto h){std::ofstream f(dir+"/"+n);f<<std::setprecision(17)<<h<<"\n";return f;};
 auto ed=csv("edges.csv","id,i,j,w");auto in=csv("rhs.csv","id,i,b,component");
 auto so=csv("solutions.csv","id,method,i,x");
 auto su=csv("summary.csv","id,kind,n,method,converged,solver_converged,iterations,reported_residual,original_exact_residual,target,components");
 auto au=csv("components.csv","id,component,n,mean_upper,residual_l1_upper,gap_available,gap_lower,error_available,error_upper");
 auto co=csv("cost.csv","id,method,us,peak");unsigned id=0;
 auto run=[&](std::size_t n,std::vector<WeightedGraphEdge>e,std::vector<double>b,int kind){
  for(auto x:e)ed<<id<<','<<x.first<<','<<x.second<<','<<x.weight<<"\n";
  SolverOptions o{4000,1e-10,1e-12,PreconditionerType::Jacobi};
  // Native new graph solver, augmented matrix-free CG plus exact audit.
  std::vector<std::size_t> labels;std::size_t count=0;
  decltype(std::chrono::steady_clock::now()) start;
  double elapsed;alloc::Stats mem;
  {
  alloc::start();start=std::chrono::steady_clock::now();
  auto r=solve_compatible_graph_laplacian(n,e,b,o);
  elapsed=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();mem=alloc::stop();
  co<<id<<",1,"<<elapsed<<','<<mem.peak<<"\n";
  su<<id<<','<<kind<<','<<n<<",1,"<<r.converged<<','<<r.augmented_solver.converged<<','<<r.augmented_solver.iterations<<','<<r.augmented_solver.residual_norm<<','<<r.original_exact_residual_norm<<','<<r.original_residual_target<<','<<r.components.size()<<"\n";
  labels=r.component_labels;count=r.components.size();
  for(std::size_t i=0;i<n;++i){in<<id<<','<<i<<','<<b[i]<<','<<labels[i]<<"\n";so<<id<<",1,"<<i<<','<<r.values[i]<<"\n";}
  for(std::size_t k=0;k<count;++k){auto x=r.components[k];au<<id<<','<<k<<','<<x.nodes<<','<<x.mean_absolute_upper<<','<<x.exact_residual_l1_upper<<','<<bool(x.spectral_gap_lower)<<','<<(x.spectral_gap_lower?*x.spectral_gap_lower:0)<<','<<bool(x.solution_l2_error_upper)<<','<<(x.solution_l2_error_upper?*x.solution_l2_error_upper:0)<<"\n";}
  } // Destroy all tracked result storage before measuring baseline.
  alloc::start();start=std::chrono::steady_clock::now();
  std::vector<std::size_t> pin(count,n);std::vector<bool> pinned(n);
  for(std::size_t i=0;i<n;++i)if(pin[labels[i]]==n){pin[labels[i]]=i;pinned[i]=true;}
  std::vector<Triplet> t;std::vector<double> bb=b;
  for(auto x:e){
   if(!pinned[x.first])t.push_back({x.first,x.first,x.weight});if(!pinned[x.second])t.push_back({x.second,x.second,x.weight});
   if(!pinned[x.first]&&!pinned[x.second]){t.push_back({x.first,x.second,-x.weight});t.push_back({x.second,x.first,-x.weight});}
  }
  for(auto i:pin){t.push_back({i,i,1});bb[i]=0;}
  auto A=CsrMatrix::from_triplets(n,n,t);auto old=solve_conjugate_gradient(A,bb,o);
  std::vector<long double> mean(count);std::vector<std::size_t> sizes(count);
  for(std::size_t i=0;i<n;++i){mean[labels[i]]+=old.solution[i];++sizes[labels[i]];}
  for(std::size_t i=0;i<n;++i)old.solution[i]=static_cast<double>(static_cast<long double>(old.solution[i])-mean[labels[i]]/sizes[labels[i]]);
  elapsed=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();mem=alloc::stop();
  co<<id<<",0,"<<elapsed<<','<<mem.peak<<"\n";
  su<<id<<','<<kind<<','<<n<<",0,"<<old.converged<<','<<old.converged<<','<<old.iterations<<','<<old.residual_norm<<",0,0,"<<count<<"\n";
  for(std::size_t i=0;i<n;++i)so<<id<<",0,"<<i<<','<<old.solution[i]<<"\n";
  ++id;
 };
 for(std::size_t n:{8u,32u,128u})for(int c=0;c<3;++c){
  std::vector<WeightedGraphEdge>e;std::vector<double>b(n);
  for(std::size_t i=0;i+1<n;++i)e.push_back({i,i+1,c==0?1.:c==1?(i%2?100.:.01):(i%2?10000.:.0001)});
  b.front()=1;b.back()=-1;run(n,e,b,c);
 }
 for(std::size_t n:{8u,32u,128u}){
  std::vector<WeightedGraphEdge>e;std::vector<double>b(n);
  for(std::size_t i=1;i<n;++i){e.push_back({0,i,1.+(i%5)});b[i]=i%2?1:-1;b[0]-=b[i];}
  run(n,e,b,3);
 }
 {
  std::vector<WeightedGraphEdge>e;std::vector<double>b(16);
  for(std::size_t y=0;y<4;++y)for(std::size_t x=0;x<4;++x){auto i=4*y+x;if(x<3)e.push_back({i,i+1,1.+x});if(y<3)e.push_back({i,i+4,2.+y});}
  b[0]=2;b[15]=-2;run(16,e,b,4);
 }
 {
  std::vector<WeightedGraphEdge>e;std::vector<double>b(34);
  for(std::size_t i=0;i<15;++i)e.push_back({i,i+1,1.+(i%3)});
  for(std::size_t i=16;i<32;++i)e.push_back({i,i+1,.1+(i%3)});
  b[0]=1;b[15]=-1;b[16]=3;b[32]=-3;run(34,e,b,5);
 }
 run(4,{},std::vector<double>(4),6);
 std::cout<<id<<" graph cases; "<<id*2<<" native augmented and pinned solves\n";
}
