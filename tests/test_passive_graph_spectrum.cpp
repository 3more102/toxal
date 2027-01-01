#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_spectrum.hpp"
#include <cfenv>
#include <limits>
using namespace toxal::linalg;
TOXAL_TEST(graph_spectrum_indefinite_pair){
 auto r=certify_graph_inertia(std::vector<double>{1,1},std::vector<double>{0,0},std::vector<PassiveGraphLink>{{0,1,1}},1);
 TOXAL_REQUIRE(r.status==GraphSpectrumStatus::Certified&&r.negative==1&&r.positive==1&&r.pivots.size()==1&&r.pivots[0].pair);
}
TOXAL_TEST(graph_spectrum_exact_eigen_shift_abstains){
 auto r=certify_graph_inertia(std::vector<double>{1,1},std::vector<double>{0,0},std::vector<PassiveGraphLink>{{0,1,1}},0);
 TOXAL_REQUIRE(r.status==GraphSpectrumStatus::Indeterminate);
}
TOXAL_TEST(graph_spectrum_graph_path_all_modes){
 std::vector<double> c{1,1,1},s{1,0,1};std::vector<PassiveGraphLink>e{{0,1,1},{1,2,1}};double exact[]={2-std::sqrt(2.),2,2+std::sqrt(2.)};
 for(std::size_t i=0;i<3;++i){auto r=enclose_graph_eigenvalue(c,s,e,i);TOXAL_REQUIRE(r.status==GraphSpectrumStatus::Certified&&r.lower<=exact[i]&&r.upper>=exact[i]);}
}
TOXAL_TEST(graph_spectrum_multiplicity_and_zero){
 std::vector<double> c{1,1,1,1},s{0,1,1,2};double exact[]={0,1,1,2};for(std::size_t i=0;i<4;++i){auto r=enclose_graph_eigenvalue(c,s,{},i);TOXAL_REQUIRE(r.status==GraphSpectrumStatus::Certified&&r.lower<=exact[i]&&r.upper>=exact[i]);}
}
TOXAL_TEST(graph_spectrum_limited_budget_and_range){
 GraphSpectrumOptions o;o.maximum_work=2;auto r=enclose_graph_eigenvalue(std::vector<double>{1,1},std::vector<double>{1,2},{},0,o);TOXAL_REQUIRE(r.status==GraphSpectrumStatus::WideCertified&&r.lower==0&&r.upper>=2);
 o.maximum_nodes=1;r=enclose_graph_eigenvalue(std::vector<double>{1,1},std::vector<double>{1,2},{},0,o);TOXAL_REQUIRE(r.status==GraphSpectrumStatus::WorkBudget);
 r=enclose_graph_eigenvalue(std::vector<double>{std::numeric_limits<double>::denorm_min()},std::vector<double>{1},{},0);TOXAL_REQUIRE(r.status==GraphSpectrumStatus::ArithmeticRange);
}
TOXAL_TEST(graph_spectrum_non_nearest_abstains){auto old=std::fegetround();std::fesetround(FE_UPWARD);auto r=certify_graph_inertia(std::vector<double>{1},std::vector<double>{1},{},0);std::fesetround(old);TOXAL_REQUIRE(r.status==GraphSpectrumStatus::ArithmeticRange);}
TOXAL_TEST(graph_spectrum_invalid_input){bool threw=false;try{(void)certify_graph_inertia(std::vector<double>{0},std::vector<double>{1},{},0);}catch(std::invalid_argument const&){threw=true;}TOXAL_REQUIRE(threw);}
TOXAL_TEST(graph_spectrum_parallel_edge_and_capacity){std::vector<double>c{2,4},s{0,0};std::vector<PassiveGraphLink>e{{0,1,1},{0,1,3}};auto r=enclose_graph_eigenvalue(c,s,e,1);TOXAL_REQUIRE(r.status==GraphSpectrumStatus::Certified&&r.lower<=3&&r.upper>=3);}
