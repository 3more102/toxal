#include "toxal/linalg/algebraic_multigrid.hpp"
#include <chrono>
#include <algorithm>
#include <iomanip>
#include "alloc_tracker.hpp"
#include <iostream>
#include <random>
#include <numeric>
#include <cmath>
using namespace toxal::linalg;
int main(){std::cout<<std::setprecision(17)<<"aggregate,coarse,max_levels,iters,levels,terminal,converged,residual,max_solution_error,operator_nnz,us,peak\n";std::size_t n=128,N=n*n;std::vector<std::size_t>p(N);std::iota(p.begin(),p.end(),0);std::mt19937 rng(20261231);std::shuffle(p.begin(),p.end(),rng);std::vector<double>d(N),x(N);std::vector<Triplet>a;auto link=[&](auto u,auto v,double w){auto i=p[u],j=p[v];a.push_back({i,j,-w});a.push_back({j,i,-w});d[i]+=w;d[j]+=w;};
for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j){auto k=i*n+j,q=p[k];x[q]=std::sin(3.141592653589793*(i+1)/(n+1))*std::sin(3.141592653589793*(j+1)/(n+1));if(j+1<n)link(k,k+1,1+(i/4+j/4)%8);if(i+1<n)link(k,k+n,1+(i/4+j/4+3)%8);d[q]+=(i==0)+(i+1==n)+(j==0)+(j+1==n);}
for(std::size_t i=0;i<N;++i)a.push_back({i,i,d[i]});auto A=CsrMatrix::from_triplets(N,N,a);auto b=A.multiply(x);SolverOptions opts{6000,1e-10,1e-13,PreconditionerType::None};
for(auto cfg:{AlgebraicMultigridOptions{4,16,32},AlgebraicMultigridOptions{4,64,12},AlgebraicMultigridOptions{8,64,12},AlgebraicMultigridOptions{8,16,8},AlgebraicMultigridOptions{2,64,12}}){alloc::start();auto start=std::chrono::steady_clock::now();auto r=solve_algebraic_multigrid_cg(A,b,opts,cfg);auto us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto stats=alloc::stop();double err=0;for(std::size_t i=0;i<N;++i)err=std::max(err,std::abs(r.solver.solution[i]-x[i]));std::cout<<cfg.aggregate_size<<","<<cfg.coarse_size<<","<<cfg.max_levels<<","<<r.solver.iterations<<","<<r.level_sizes.size()<<","<<r.level_sizes.back()<<","<<r.solver.converged<<","<<r.solver.residual_norm<<","<<err<<","<<std::accumulate(r.level_nonzeros.begin(),r.level_nonzeros.end(),std::size_t(0))<<","<<us<<","<<stats.peak<<"\n";}
}
