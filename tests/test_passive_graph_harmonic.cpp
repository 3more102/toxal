#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_harmonic.hpp"
#include <limits>
using namespace toxal::linalg;
using C=std::complex<double>;
TOXAL_TEST(graph_harmonic_scalar){auto r=solve_graph_harmonic(std::vector<double>{2},std::vector<double>{3},{},std::vector<C>{{1,2}},4);auto ref=C(1,2)/C(3,8);TOXAL_REQUIRE(r.status==GraphHarmonicStatus::Certified&&std::abs(r.field[0]-ref)<=r.component_error_upper[0]+1e-16&&r.singular_value_lower==4);}
TOXAL_TEST(graph_harmonic_ungrounded_ac_and_dc){std::vector<double>c{1,2},s{0,0};std::vector<PassiveGraphLink>e{{0,1,3}};std::vector<C>f{{1,0},{0,1}};auto r=solve_graph_harmonic(c,s,e,f,.1);TOXAL_REQUIRE(r.status==GraphHarmonicStatus::Certified&&r.spectral_rate_lower==0&&r.singular_value_lower==.1);r=solve_graph_harmonic(c,s,e,f,0);TOXAL_REQUIRE(r.status==GraphHarmonicStatus::Uncertified&&r.field.empty());}
TOXAL_TEST(graph_harmonic_grounded_dc){std::vector<double>c{1,1},s{1,0};std::vector<PassiveGraphLink>e{{0,1,1}};auto r=solve_graph_harmonic(c,s,e,std::vector<C>{{1,0},{0,0}},0);TOXAL_REQUIRE(r.status==GraphHarmonicStatus::Certified&&r.spectral_rate_lower>0&&r.field[0]==C(1,0)&&r.field[1]==C(1,0)&&r.field_weighted_error_upper==0);}
TOXAL_TEST(graph_harmonic_conjugate_frequency){std::vector<double>c{.5,4},s{1,2};std::vector<PassiveGraphLink>e{{0,1,1},{0,1,.125}};auto a=solve_graph_harmonic(c,s,e,std::vector<C>{{1,2},{-1,3}},2),b=solve_graph_harmonic(c,s,e,std::vector<C>{{1,-2},{-1,-3}},-2);TOXAL_REQUIRE(a.status==GraphHarmonicStatus::Certified&&b.status==GraphHarmonicStatus::Certified&&a.field[0]==std::conj(b.field[0])&&a.field[1]==std::conj(b.field[1]));}
TOXAL_TEST(graph_harmonic_budget_abstains){GraphHarmonicOptions o;o.maximum_work=1;auto r=solve_graph_harmonic(std::vector<double>{1,1},std::vector<double>{1,1},{},std::vector<C>{{1,0},{0,1}},1,o);TOXAL_REQUIRE(r.status==GraphHarmonicStatus::WorkBudget&&r.field.empty());}
TOXAL_TEST(graph_harmonic_invalid_mass){bool caught=false;try{(void)solve_graph_harmonic(std::vector<double>{0},std::vector<double>{1},{},std::vector<C>{{1,0}},1);}catch(std::invalid_argument const&){caught=true;}TOXAL_REQUIRE(caught);}
TOXAL_TEST(graph_harmonic_overflow_abstains){auto r=solve_graph_harmonic(std::vector<double>{1e308},std::vector<double>{1},{},std::vector<C>{{1,0}},1e308);TOXAL_REQUIRE(r.status==GraphHarmonicStatus::ArithmeticRange&&r.field.empty());}
