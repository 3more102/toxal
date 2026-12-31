#include "test_framework.hpp"
#include "toxal/linalg/algebraic_multigrid.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
using namespace toxal::linalg;
namespace {
CsrMatrix grid(std::size_t n) {
 std::vector<Triplet> a;
 for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j){
  auto k=i*n+j;double d=4;
  if(i)a.push_back({k,k-n,-1});
  if(i+1<n)a.push_back({k,k+n,-1});
  if(j)a.push_back({k,k-1,-1});
  if(j+1<n)a.push_back({k,k+1,-1});
  a.push_back({k,k,d});
 }
 return CsrMatrix::from_triplets(n*n,n*n,a);
}
template<class F>void rejects(F f){bool b=false;try{f();}catch(const std::invalid_argument&){b=true;}TOXAL_REQUIRE(b);}
}
TOXAL_TEST(amg_solves_diffusion_grid_and_reuses_hierarchy) {
 auto a=grid(16);
 std::vector<double> x(a.rows());for(std::size_t i=0;i<x.size();++i)x[i]=std::sin(double(i)/20);
 auto b=a.multiply(x);
 SolverOptions o{500,1e-11,1e-13,PreconditionerType::None};
 auto r=solve_algebraic_multigrid_cg(a,b,o);
 TOXAL_REQUIRE(r.solver.converged);
 TOXAL_REQUIRE(r.level_sizes.size()>=3);
 TOXAL_REQUIRE(r.level_sizes.front()==256);
 TOXAL_REQUIRE(r.level_sizes.back()<=16);
 TOXAL_REQUIRE(r.inverse_applications>0);
 for(std::size_t i=0;i<x.size();++i)TOXAL_REQUIRE_NEAR(r.solver.solution[i],x[i],1e-8);
 auto again=solve_algebraic_multigrid_cg(a,b,o);
 TOXAL_REQUIRE(again.solver.solution==r.solver.solution);
 TOXAL_REQUIRE(again.level_sizes==r.level_sizes);
}
TOXAL_TEST(amg_inverse_is_symmetric_positive_and_bounded_terminal) {
 auto a=grid(5);std::vector<double>x(a.rows()),y(a.rows());
 for(std::size_t i=0;i<x.size();++i){x[i]=std::cos(double(i));y[i]=std::sin(double(i));}
 auto dot=[](auto& x,auto& y){return std::inner_product(x.begin(),x.end(),y.begin(),0.);};
 for(auto o:{AlgebraicMultigridOptions{},AlgebraicMultigridOptions{3,2,1}}){
  auto bx=apply_algebraic_multigrid(a,x,o),by=apply_algebraic_multigrid(a,y,o);
  TOXAL_REQUIRE_NEAR(dot(x,by),dot(y,bx),1e-12);
  TOXAL_REQUIRE(dot(x,bx)>0);TOXAL_REQUIRE(dot(y,by)>0);
  TOXAL_REQUIRE(apply_algebraic_multigrid(a,x,o)==bx);
 }
}
TOXAL_TEST(amg_rejects_unanchored_asymmetric_and_exact_negative_row_sum) {
 auto solve=[](std::vector<Triplet> entries){auto a=CsrMatrix::from_triplets(2,2,entries);(void)apply_algebraic_multigrid(a,std::vector<double>{1,2});};
 rejects([&]{solve({{0,0,1},{0,1,-1},{1,0,-1},{1,1,1}});});
 rejects([&]{solve({{0,0,2},{0,1,-1},{1,0,-.5},{1,1,2}});});
 rejects([&]{solve({{0,0,2},{0,1,1},{1,0,1},{1,1,2}});});
 rejects([&]{solve({{0,0,.5},{0,1,-1},{1,0,-1},{1,1,4}});});
 // Tiny negative row sum concealed by ordinary long double with large edge.
 const auto a=CsrMatrix::from_triplets(3,3,{{0,0,1e30},{0,1,-1e30},{0,2,-1},{1,0,-1e30},{1,1,2e30},{2,0,-1},{2,2,2}});
 rejects([&]{(void)apply_algebraic_multigrid(a,std::vector<double>{1,1,1});});
}
TOXAL_TEST(amg_disconnected_anchored_diagonal_and_invalid_parameters) {
 auto a=CsrMatrix::from_triplets(3,3,{{0,0,2},{1,1,4},{2,2,8}});
 auto r=solve_algebraic_multigrid_cg(a,std::vector<double>{2,4,8});
 TOXAL_REQUIRE(r.solver.converged);
 for(auto x:r.solver.solution)TOXAL_REQUIRE_NEAR(x,1,1e-12);
 rejects([&]{(void)solve_algebraic_multigrid_cg(a,std::vector<double>{1,2,3},{},{1,16,32});});
 SolverOptions options;options.preconditioner=PreconditionerType::Jacobi;
 rejects([&]{(void)solve_algebraic_multigrid_cg(a,std::vector<double>{1,2,3},options);});
 rejects([&]{(void)apply_algebraic_multigrid(a,std::vector<double>{1,2});});
}
