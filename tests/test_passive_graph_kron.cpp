#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_kron.hpp"
#include <cmath>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(kron_star_mesh_and_reconstruction){
 auto r=reduce_passive_graph(std::vector<double>{1,4,0},std::vector<PassiveGraphLink>{{0,1,2},{1,2,3}},std::vector<double>{0,9,0},std::vector<std::size_t>{2,0});
 TOXAL_REQUIRE(r.status==KronStatus::Reduced&&r.links.size()==1);
 TOXAL_REQUIRE(std::abs(r.links[0].conductance-2./3)<1e-15);
 TOXAL_REQUIRE(std::abs(r.sink[0]-4./3)<1e-15&&std::abs(r.sink[1]-17./9)<1e-15);
 TOXAL_REQUIRE(r.source==std::vector<double>({3,2}));
 auto x=reconstruct_passive_graph(r,std::vector<double>{3,2});
 TOXAL_REQUIRE(std::abs(x[1]-22./9)<1e-15);
}
TOXAL_TEST(kron_all_eliminated_and_grounding){
 auto r=reduce_passive_graph(std::vector<double>{2,0},std::vector<PassiveGraphLink>{{0,1,3}},std::vector<double>{4,6},{});
 TOXAL_REQUIRE(r.status==KronStatus::Reduced&&r.retained.empty());
 TOXAL_REQUIRE(reconstruct_passive_graph(r,{})==std::vector<double>({5,7}));
 r=reduce_passive_graph(std::vector<double>{2,0},{},std::vector<double>{4,6},std::vector<std::size_t>{1});
 TOXAL_REQUIRE(r.status==KronStatus::Ungrounded&&r.sink.empty()&&r.reverse_recipe.empty());
}
TOXAL_TEST(kron_parallel_links_and_scaling){
 for(double a:{1e-200,1.,1e200}){
 auto r=reduce_passive_graph(std::vector<double>{2*a,0,0},std::vector<PassiveGraphLink>{{0,1,a},{1,0,2*a},{1,2,3*a}},std::vector<double>{4*a,6*a,3*a},std::vector<std::size_t>{0,2});
 TOXAL_REQUIRE(r.status==KronStatus::Reduced&&r.links.size()==1);
 TOXAL_REQUIRE(std::abs(r.links[0].conductance/a-1.5)<1e-14);
 TOXAL_REQUIRE(std::abs(r.source[0]/a-7)<1e-14);
 TOXAL_REQUIRE(std::abs(r.source[1]/a-6)<1e-14);
 }
}
TOXAL_TEST(kron_work_fill_and_underflow_fail_closed){
 std::vector<double>s{1,0,0,0,0,0};std::vector<double>q(6);
 std::vector<PassiveGraphLink>e;for(std::size_t j=1;j<6;++j)e.push_back({0,j,1});
 std::vector<std::size_t> keep{1,2,3,4,5};KronOptions o;o.maximum_edges=5;
 auto r=reduce_passive_graph(s,e,q,keep,o);TOXAL_REQUIRE(r.status==KronStatus::FillBudget&&r.links.empty()&&r.reverse_recipe.empty());
 o.maximum_work=1;r=reduce_passive_graph(s,e,q,keep,o);TOXAL_REQUIRE(r.status==KronStatus::WorkBudget&&r.links.empty());
 r=reduce_passive_graph(std::vector<double>{1e-300,0},std::vector<PassiveGraphLink>{{0,1,1e-300}},std::vector<double>{0,0},std::vector<std::size_t>{1});
 TOXAL_REQUIRE(r.status==KronStatus::Reduced);
 r=reduce_passive_graph(std::vector<double>{1e-300,0,0},std::vector<PassiveGraphLink>{{0,1,1e-300},{0,2,1e300}},std::vector<double>{0,0,0},std::vector<std::size_t>{1,2});
 TOXAL_REQUIRE(r.status==KronStatus::Unrepresentable&&r.links.empty());
}
TOXAL_TEST(kron_invalid_inputs_and_reconstruction){
 bool bad=false;try{(void)reduce_passive_graph(std::vector<double>{1},{},std::vector<double>{0},std::vector<std::size_t>{0,0});}catch(const std::invalid_argument&){bad=true;}
 TOXAL_REQUIRE(bad);
 auto r=reduce_passive_graph(std::vector<double>{1},{},std::vector<double>{0},std::vector<std::size_t>{0});
 bad=false;try{(void)reconstruct_passive_graph(r,{});}catch(const std::invalid_argument&){bad=true;}
 TOXAL_REQUIRE(bad&&r.status==KronStatus::Reduced);
}
