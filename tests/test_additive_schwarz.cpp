#include "test_framework.hpp"
#include "toxal/linalg/additive_schwarz.hpp"
#include <cmath>
#include <numeric>
#include <limits>
using namespace toxal::linalg;
namespace {
CsrMatrix stencil(std::size_t n) {
 std::vector<Triplet>a;
 for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j){auto k=i*n+j;a.push_back({k,k,4});if(i)a.push_back({k,k-n,-1});if(i+1<n)a.push_back({k,k+n,-1});if(j)a.push_back({k,k-1,-1});if(j+1<n)a.push_back({k,k+1,-1});}
 return CsrMatrix::from_triplets(n*n,n*n,a);
}
std::vector<std::size_t>partition(std::size_t n){std::vector<std::size_t>p(n*n);for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j)p[i*n+j]=(i/(n/2))*2+j/(n/2);return p;}
template<class F>void rejects(F f){bool caught=false;try{f();}catch(const std::invalid_argument&){caught=true;}TOXAL_REQUIRE(caught);}
}
TOXAL_TEST(schwarz_overlapping_actions_bit_exact_across_cpu_workers){
 auto a=stencil(8);auto p=partition(8);
 std::vector<double>x(a.rows()),y(a.rows());
 for(std::size_t i=0;i<x.size();++i){x[i]=std::cos(double(i));y[i]=std::sin(double(i));}
 auto zx=apply_additive_schwarz(a,x,p,{1,64,1}),zy=apply_additive_schwarz(a,y,p,{1,64,1});
 auto dot=[](auto& a,auto& b){return std::inner_product(a.begin(),a.end(),b.begin(),0.);};
 TOXAL_REQUIRE_NEAR(dot(x,zy),dot(y,zx),1e-12);
 TOXAL_REQUIRE(dot(x,zx)>0&&dot(y,zy)>0);
 for(auto w:{2U,4U,8U})TOXAL_REQUIRE(apply_additive_schwarz(a,x,p,{1,64,w})==zx);
 SolverOptions o{500,1e-10,1e-13,PreconditionerType::None};
 auto b=a.multiply(x);auto r=solve_additive_schwarz_cg(a,b,p,o,{1,64,1});
 auto s=solve_additive_schwarz_cg(a,b,p,o,{1,64,4});
 TOXAL_REQUIRE(r.solver.converged&&s.solver.converged);
 TOXAL_REQUIRE(s.diagnostics.workers_used==4);
 TOXAL_REQUIRE(r.solver.solution==s.solver.solution);
 TOXAL_REQUIRE(s.diagnostics.core_sizes==std::vector<std::size_t>(4,16));
 TOXAL_REQUIRE(s.diagnostics.expanded_sizes==std::vector<std::size_t>(4,24));
 for(std::size_t i=0;i<x.size();++i)TOXAL_REQUIRE_NEAR(s.solver.solution[i],x[i],1e-8);
}
TOXAL_TEST(schwarz_exact_block_diagonal_and_duplicate_overlap_sum){
 auto a=CsrMatrix::from_triplets(4,4,{{0,0,2},{0,1,-1},{1,0,-1},{1,1,2},{2,2,4},{2,3,-2},{3,2,-2},{3,3,4}});
 std::vector<std::size_t>p{0,0,1,1};auto r=solve_additive_schwarz_cg(a,std::vector<double>{1,1,2,2},p,{}, {0,2,2});
 TOXAL_REQUIRE(r.solver.converged&&r.solver.iterations==1);
 for(auto x:r.solver.solution)TOXAL_REQUIRE_NEAR(x,1,1e-12);
 auto b=CsrMatrix::from_triplets(2,2,{{0,0,2},{0,1,-1},{1,0,-1},{1,1,2}});
 auto z=apply_additive_schwarz(b,std::vector<double>{1,1},std::vector<std::size_t>{0,1},{1,2,2});
 TOXAL_REQUIRE_NEAR(z[0],2,1e-12);TOXAL_REQUIRE_NEAR(z[1],2,1e-12);
}
TOXAL_TEST(schwarz_partition_overlap_and_spd_rejection){
 auto a=stencil(4);auto p=partition(4);std::vector<double>b(a.rows(),1);
 rejects([&]{(void)apply_additive_schwarz(a,b,p,{1,4,1});});
 rejects([&]{(void)apply_additive_schwarz(a,b,p,{3,64,1});});
 rejects([&]{(void)apply_additive_schwarz(a,b,p,{0,64,33});});
 auto q=p;for(auto& i:q)++i;rejects([&]{(void)apply_additive_schwarz(a,b,q);});
 q=p;q.pop_back();rejects([&]{(void)apply_additive_schwarz(a,b,q);});
 auto asym=CsrMatrix::from_triplets(2,2,{{0,0,2},{0,1,-1},{1,0,-.5},{1,1,2}});
 rejects([&]{(void)apply_additive_schwarz(asym,std::vector<double>{1,1},std::vector<std::size_t>{0,1});});
 auto bad=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,2},{1,0,2},{1,1,1}});
 rejects([&]{(void)apply_additive_schwarz(bad,std::vector<double>{1,1},std::vector<std::size_t>{0,0});});
 auto invalid=CsrMatrix::from_triplets(3,3,{{0,0,1},{1,1,1},{1,2,2},{2,1,2},{2,2,1}});
 rejects([&]{(void)apply_additive_schwarz(invalid,std::vector<double>{1,1,1},std::vector<std::size_t>{0,1,1},{0,3,2});});
}
TOXAL_TEST(schwarz_iteration_limit_audits_original_residual){
 auto a=stencil(8);auto p=partition(8);std::vector<double>b(a.rows(),1);
 SolverOptions o{1,1e-14,1e-14,PreconditionerType::None};
 auto r=solve_additive_schwarz_cg(a,b,p,o,{1,64,4});
 TOXAL_REQUIRE(!r.solver.converged&&r.solver.iterations==1);
 auto z=a.multiply(r.solver.solution);double v=0;for(std::size_t i=0;i<z.size();++i)v+=(b[i]-z[i])*(b[i]-z[i]);
 TOXAL_REQUIRE_NEAR(std::sqrt(v),r.solver.residual_norm,1e-12);
}
