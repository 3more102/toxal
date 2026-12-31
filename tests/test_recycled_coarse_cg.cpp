#include "test_framework.hpp"
#include "toxal/linalg/recycled_coarse_cg.hpp"
#include <cmath>
#include <stdexcept>
#include <vector>
using namespace toxal::linalg;
namespace {
auto tri(unsigned n){
 std::vector<Triplet> t;for(unsigned i=0;i<n;++i){t.push_back({i,i,2.});if(i){t.push_back({i,i-1,-1.});t.push_back({i-1,i,-1.});}}
 return CsrMatrix::from_triplets(n,n,t);
}
}
TOXAL_TEST(recycled_coarse_inverse_exact_on_declared_subspace_and_symmetric){
 auto A=tri(12);RecycledCoarseCg r(A);
 std::vector<std::vector<double>> z(2,std::vector<double>(12));for(unsigned i=0;i<12;++i){z[0][i]=std::sin(.2*(i+1));z[1][i]=std::cos(.3*(i+1));}
 auto a=r.augment(z);TOXAL_REQUIRE(a.dimension==2&&a.accepted==2);
 for(auto x:z){auto b=A.multiply(x),y=r.apply_inverse(b);for(unsigned i=0;i<12;++i)TOXAL_REQUIRE_NEAR(x[i],y[i],1e-11);}
 std::vector<std::vector<double>> columns;
 for(unsigned i=0;i<12;++i){std::vector<double> e(12);e[i]=1.;columns.push_back(r.apply_inverse(e));}
 for(unsigned i=0;i<12;++i){TOXAL_REQUIRE(columns[i][i]>0.);for(unsigned j=0;j<12;++j)TOXAL_REQUIRE_NEAR(columns[i][j],columns[j][i],1e-12);}
}
TOXAL_TEST(recycled_coarse_augments_atomically_and_reuses_factor){
 auto A=tri(16);RecycledCoarseCgOptions o;o.maximum_dimension=2;o.base_preconditioner=PreconditionerType::IncompleteCholesky0;
 RecycledCoarseCg r(A,o);std::vector<double> b(16,1.);
 auto a=r.solve(b);TOXAL_REQUIRE(a.residual_validated&&a.base_factor_builds==1&&a.coarse_dimension==0);
 auto up=r.augment(std::vector<std::vector<double>>{a.solver.solution,a.solver.solution});TOXAL_REQUIRE(up.accepted==1&&up.dependent==1&&up.coarse_builds==1);
 auto old=r.apply_inverse(b);bool failed=false;
 try{(void)r.augment(std::vector<std::vector<double>>{std::vector<double>(16,1.),{1.}});}catch(const std::invalid_argument&){failed=true;}
 TOXAL_REQUIRE(failed&&r.apply_inverse(b)==old);
 auto s=r.solve(b);TOXAL_REQUIRE(s.residual_validated&&s.coarse_dimension==1&&s.coarse_builds==1&&s.base_factor_builds==1);
}
TOXAL_TEST(recycled_coarse_clustered_and_actual_residual_limit){
 const unsigned n=32;std::vector<Triplet> t;
 for(unsigned i=0;i<n;++i)t.push_back({i,i,i<4?1e-5*(i+1):1.+.2*i});
 auto A=CsrMatrix::from_triplets(n,n,t);RecycledCoarseCgOptions o;o.base_preconditioner=PreconditionerType::None;RecycledCoarseCg r(A,o);
 std::vector<std::vector<double>> z(4,std::vector<double>(n));for(unsigned i=0;i<4;++i)z[i][i]=1.;
 auto a=r.augment(z);TOXAL_REQUIRE(a.dimension==4);
 SolverOptions s;s.relative_tolerance=1e-10;s.absolute_tolerance=1e-14;
 std::vector<double> b(n,1.);auto x=r.solve(b,s);auto plain=solve_conjugate_gradient(A,b,s);
 TOXAL_REQUIRE(x.residual_validated&&plain.converged&&x.solver.iterations<plain.iterations);
 s.max_iterations=1;auto limited=r.solve(b,s);TOXAL_REQUIRE(!limited.solver.converged&&!limited.residual_validated);
 const auto Ax=A.multiply(limited.solver.solution);double rr=0.;for(unsigned i=0;i<n;++i)rr=std::hypot(rr,b[i]-Ax[i]);
 TOXAL_REQUIRE_NEAR(rr,limited.independently_recomputed_residual_norm,1e-14);
}
TOXAL_TEST(recycled_coarse_rejects_asymmetry_and_capacity){
 std::vector<Triplet> t{{0,0,2.},{1,1,2.},{0,1,1.}};bool bad=false;
 try{RecycledCoarseCg r(CsrMatrix::from_triplets(2,2,t));}catch(const std::invalid_argument&){bad=true;}TOXAL_REQUIRE(bad);
 RecycledCoarseCgOptions o;o.maximum_dimension=1;RecycledCoarseCg r(tri(4),o);
 auto a=r.augment(std::vector<std::vector<double>>{{1.,0.,0.,0.},{0.,1.,0.,0.}});
 TOXAL_REQUIRE(a.accepted==1&&a.capacity_rejected==1);
 auto x=r.solve(std::vector<double>(4));TOXAL_REQUIRE(x.residual_validated&&x.solver.iterations==0);
}

TOXAL_TEST(recycled_coarse_failed_gram_update_is_atomic){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1.},{1,1,1.},{0,1,2.},{1,0,2.}});
 RecycledCoarseCgOptions o;o.base_preconditioner=PreconditionerType::None;
 RecycledCoarseCg r(A,o);auto a=r.augment(std::vector<std::vector<double>>{{1.,1.}});
 TOXAL_REQUIRE(a.accepted==1);
 const auto before=r.apply_inverse(std::vector<double>{1.,2.});bool failed=false;
 try{(void)r.augment(std::vector<std::vector<double>>{{1.,-1.}});}catch(const std::invalid_argument&){failed=true;}
 TOXAL_REQUIRE(failed&&r.apply_inverse(std::vector<double>{1.,2.})==before);
}
