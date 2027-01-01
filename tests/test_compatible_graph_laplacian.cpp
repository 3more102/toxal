#include "test_framework.hpp"
#include "toxal/linalg/compatible_graph_laplacian.hpp"
#include <array>
#include <algorithm>
#include <cmath>
using namespace toxal::linalg;
namespace {
SolverOptions opts(){return {2000,1e-12,1e-14,PreconditionerType::Jacobi};}
template<class F>bool rejects(F f){try{f();}catch(const std::invalid_argument&){return true;}return false;}
}
TOXAL_TEST(compatible_graph_disconnected_components_and_isolate){
 std::array<WeightedGraphEdge,3>e{{{0,1,1},{1,2,1},{3,4,2}}};
 std::array<double,6>b{1,0,-1,2,-2,0};
 auto r=solve_compatible_graph_laplacian(6,e,b,opts());
 TOXAL_REQUIRE(r.converged&&r.components.size()==3&&r.component_labels==std::vector<std::size_t>({0,0,0,1,1,2}));
 std::array<double,6> exact{1,0,-1,.5,-.5,0};
 for(std::size_t i=0;i<6;++i)TOXAL_REQUIRE_NEAR(r.values[i],exact[i],1e-13);
 TOXAL_REQUIRE(r.components[0].spectral_gap_lower&&*r.components[0].spectral_gap_lower<=.75);
 TOXAL_REQUIRE(r.components[1].spectral_gap_lower&&*r.components[1].spectral_gap_lower<=4);
 TOXAL_REQUIRE(!r.components[2].spectral_gap_lower&&r.components[2].solution_l2_error_upper&&*r.components[2].solution_l2_error_upper==0);
}
TOXAL_TEST(compatible_graph_exact_hidden_incompatibility_rejected){
 std::array<WeightedGraphEdge,2>e{{{0,1,1},{1,2,1}}};
 std::array<double,3>b{1,0x1p-100,-1};
 TOXAL_REQUIRE(b[0]+b[1]+b[2]==0);
 TOXAL_REQUIRE(rejects([&]{(void)solve_compatible_graph_laplacian(3,e,b,opts());}));
 b={1,-1,1};std::array<WeightedGraphEdge,1>f{{{0,1,1}}};
 TOXAL_REQUIRE(rejects([&]{(void)solve_compatible_graph_laplacian(3,f,b,opts());}));
}
TOXAL_TEST(compatible_graph_tree_bound_contains_independent_path_solution){
 std::array<WeightedGraphEdge,4>e{{{0,1,3},{1,2,.25},{2,3,100},{3,4,2}}};
 std::array<double,5>b{1,2,-1,-2,0};
 auto r=solve_compatible_graph_laplacian(5,e,b,opts());TOXAL_REQUIRE(r.converged);
 // For a path, flux on edge equals cumulative load through its left subtree.
 long double cumulative=0;std::array<long double,5> exact{};
 for(std::size_t i=0;i<4;++i){cumulative+=b[i];exact[i+1]=exact[i]-cumulative/e[i].weight;}
 long double mean=0;for(auto x:exact)mean+=x/5;
 long double err=0;for(std::size_t i=0;i<5;++i)err=std::hypot(err,static_cast<long double>(r.values[i])-(exact[i]-mean));
 TOXAL_REQUIRE(r.components[0].solution_l2_error_upper&&err<=*r.components[0].solution_l2_error_upper+1e-16);
}
TOXAL_TEST(compatible_graph_canonical_edge_order_and_zero_load){
 std::array<WeightedGraphEdge,3>e{{{0,1,2},{1,2,3},{2,3,4}}};
 std::array<double,4>b{1,-2,3,-2};
 auto a=solve_compatible_graph_laplacian(4,e,b,opts());
 std::reverse(e.begin(),e.end());for(auto& x:e)std::swap(x.first,x.second);
 auto r=solve_compatible_graph_laplacian(4,e,b,opts());
 TOXAL_REQUIRE(a.values==r.values&&a.original_exact_residual_norm==r.original_exact_residual_norm);
 b.fill(0);r=solve_compatible_graph_laplacian(4,{},b,opts());
 TOXAL_REQUIRE(r.converged&&r.components.size()==4);
 for(double x:r.values)TOXAL_REQUIRE(x==0);
}
TOXAL_TEST(compatible_graph_validation_and_iteration_limit){
 std::array<WeightedGraphEdge,3>e{{{0,1,1},{1,2,2},{2,3,3}}};
 std::array<double,4>b{1,2,-1,-2};auto o=opts();o.max_iterations=1;
 auto r=solve_compatible_graph_laplacian(4,e,b,o);
 TOXAL_REQUIRE(!r.converged&&r.original_exact_residual_norm>r.original_residual_target);
 e[2]={1,0,1};TOXAL_REQUIRE(rejects([&]{(void)solve_compatible_graph_laplacian(4,e,b,opts());}));
 e[2]={2,3,-1};TOXAL_REQUIRE(rejects([&]{(void)solve_compatible_graph_laplacian(4,e,b,opts());}));
}
