#include "test_framework.hpp"
#include "toxal/linalg/incomplete_lu.hpp"
#include "toxal/linalg/gmres.hpp"
#include "toxal/linalg/bicgstab.hpp"
#include <limits>
using namespace toxal::linalg;
namespace {
CsrMatrix tridiag(std::size_t n,double scale=1){
 std::vector<Triplet>a;for(std::size_t i=0;i<n;++i){a.push_back({i,i,4*scale});if(i)a.push_back({i,i-1,-3*scale});if(i+1<n)a.push_back({i,i+1,-scale});}
 return CsrMatrix::from_triplets(n,n,a);
}
template<class E,class F>void rejects(F f){bool b=false;try{f();}catch(const E&){b=true;}TOXAL_REQUIRE(b);}
}
TOXAL_TEST(ilu0_exact_tridiagonal_and_row_scaling){
 for(double scale:{1e-80,1.,1e80}){
  auto a=tridiag(12,scale);std::vector<double>x(12);for(std::size_t i=0;i<x.size();++i)x[i]=double(i+1);
  auto b=a.multiply(x);IncompleteLu0 ilu(a);
  auto y=ilu.solve(b);
  TOXAL_REQUIRE(ilu.diagnostics().modified_pivots==0);
  TOXAL_REQUIRE(ilu.diagnostics().stored_nonzeros==a.non_zeros());
  for(std::size_t i=0;i<x.size();++i)TOXAL_REQUIRE_NEAR(y[i],x[i],1e-11);
  ilu.solve_into(b,b);TOXAL_REQUIRE(b==y);
 }
}
TOXAL_TEST(ilu0_integrated_gmres_and_bicgstab_true_residual){
 auto a=tridiag(32);std::vector<double>x(32);for(std::size_t i=0;i<x.size();++i)x[i]=double(i%5)-2;
 auto b=a.multiply(x);auto saved=a;
 SolverOptions o{100,1e-11,1e-13,PreconditionerType::IncompleteLu0};
 auto gm=solve_gmres(a,b,{o,8});auto bi=solve_bicgstab(a,b,o);
 TOXAL_REQUIRE(gm.converged&&bi.converged&&gm.iterations==1&&bi.iterations==1);
 TOXAL_REQUIRE(gm.ilu0_stored_nonzeros==a.non_zeros()&&bi.ilu0_modified_pivots==0);
 TOXAL_REQUIRE(a.exactly_equal(saved));
 for(std::size_t i=0;i<x.size();++i){TOXAL_REQUIRE_NEAR(gm.solution[i],x[i],1e-10);TOXAL_REQUIRE_NEAR(bi.solution[i],x[i],1e-10);}
}
TOXAL_TEST(ilu0_guard_missing_and_weak_pivots_not_system_shift){
 auto a=CsrMatrix::from_triplets(2,2,{{0,1,1},{1,0,1},{1,1,2}});
 rejects<std::invalid_argument>([&]{(void)IncompleteLu0(a);});
 auto saved=a;IncompleteLu0 guard(a,true);
 TOXAL_REQUIRE(guard.diagnostics().modified_pivots==1);
 TOXAL_REQUIRE(guard.diagnostics().stored_nonzeros==4);
 TOXAL_REQUIRE_NEAR(guard.diagnostics().minimum_relative_pivot,1e-6,1e-16);
 SolverOptions o{100,1e-9,1e-12,PreconditionerType::SafeguardedIncompleteLu0};
 auto b=a.multiply(std::vector<double>{2,3});
 auto r=solve_gmres(a,b,{o,2});TOXAL_REQUIRE(r.converged);
 TOXAL_REQUIRE(r.ilu0_modified_pivots==1&&a.exactly_equal(saved));
 TOXAL_REQUIRE_NEAR(r.solution[0],2,1e-8);TOXAL_REQUIRE_NEAR(r.solution[1],3,1e-8);
 auto z=CsrMatrix::from_triplets(2,2,{{0,0,1e-12},{0,1,1},{1,0,1},{1,1,2}});
 rejects<std::runtime_error>([&]{(void)IncompleteLu0(z);});
 TOXAL_REQUIRE(IncompleteLu0(z,true).diagnostics().modified_pivots==1);
}
TOXAL_TEST(ilu0_rejects_invalid_and_does_not_claim_singular_solve){
 auto empty=CsrMatrix::from_triplets(2,2,{{0,0,1}});
 rejects<std::invalid_argument>([&]{(void)IncompleteLu0(empty,true);});
 auto a=tridiag(4);IncompleteLu0 f(a);
 rejects<std::invalid_argument>([&]{(void)f.solve(std::vector<double>{1,2});});
 rejects<std::invalid_argument>([&]{(void)f.solve(std::vector<double>{1,2,3,std::numeric_limits<double>::infinity()});});
 auto singular=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,1},{1,0,1},{1,1,1}});
 SolverOptions o{8,1e-12,1e-14,PreconditionerType::SafeguardedIncompleteLu0};
 auto r=solve_gmres(singular,std::vector<double>{1,0},{o,2});
 TOXAL_REQUIRE(!r.converged);
 auto product=singular.multiply(r.solution);
 TOXAL_REQUIRE_NEAR(r.residual_norm,std::hypot(1-product[0],-product[1]),1e-10);
}
