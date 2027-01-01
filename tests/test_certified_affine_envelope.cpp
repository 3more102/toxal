#include "test_framework.hpp"
#include "toxal/linalg/certified_affine_envelope.hpp"
#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
using namespace toxal::linalg;
TOXAL_TEST(certified_envelope_cusp_dyadic_converges){
 auto r=enclose_affine_absolute_envelope(std::array<Binary64AffineLine,1>{{{-1,1}}});
 TOXAL_REQUIRE(r.status==CertifiedEnvelopeStatus::Enclosed&&r.lower<=.5&&r.upper>=.5);
 TOXAL_REQUIRE(r.upper-r.lower<1e-12&&r.splits==1);
}
TOXAL_TEST(certified_envelope_nondyadic_switch_and_budget_partial){
 const std::array<Binary64AffineLine,2> lines{{{1,0},{0,2}}};
 // x=1/3 switch; integral = 7/6 exactly.
 const long double exact=7.L/6;
 auto r=enclose_affine_absolute_envelope(lines);
 TOXAL_REQUIRE(r.status==CertifiedEnvelopeStatus::Enclosed&&r.lower<=exact&&r.upper>=exact);
 CertifiedEnvelopeOptions o;o.maximum_leaves=1;o.absolute_tolerance=0;o.relative_tolerance=0;
 r=enclose_affine_absolute_envelope(lines,o);
 TOXAL_REQUIRE(r.status==CertifiedEnvelopeStatus::BudgetLimited&&r.lower<=exact&&r.upper>=exact&&r.leaves==1);
 o.maximum_lines=1;r=enclose_affine_absolute_envelope(lines,o);
 TOXAL_REQUIRE(r.status==CertifiedEnvelopeStatus::BudgetLimited&&r.lower==0&&r.upper==2);
}
TOXAL_TEST(certified_envelope_constant_and_subnormal_sound){
 const auto tiny=std::numeric_limits<double>::denorm_min();
 auto r=enclose_affine_absolute_envelope(std::array<Binary64AffineLine,1>{{{tiny,tiny}}});
 TOXAL_REQUIRE(r.status==CertifiedEnvelopeStatus::Enclosed&&r.lower==tiny&&r.upper==tiny);
 r=enclose_affine_absolute_envelope(std::array<Binary64AffineLine,1>{{{-tiny,tiny}}});
 TOXAL_REQUIRE((r.status==CertifiedEnvelopeStatus::Enclosed||r.status==CertifiedEnvelopeStatus::BudgetLimited)&&r.lower<=static_cast<long double>(tiny)/2&&r.upper>=static_cast<long double>(tiny)/2);
 r=enclose_affine_absolute_envelope(std::array<Binary64AffineLine,1>{{{1e308,1e308}}});
 TOXAL_REQUIRE(r.status==CertifiedEnvelopeStatus::Enclosed&&r.lower==1e308&&r.upper==1e308);
}
TOXAL_TEST(certified_envelope_unsupported_rounding_mode){
 const int initial=std::fegetround();
 if(std::fesetround(FE_UPWARD)==0){
  const auto r=enclose_affine_absolute_envelope(std::array<Binary64AffineLine,1>{{{1,2}}});
  std::fesetround(initial);
  TOXAL_REQUIRE(r.status==CertifiedEnvelopeStatus::ArithmeticUnsupported);
 }
}
TOXAL_TEST(certified_envelope_many_dominant_lines_and_zero){
 const std::array<Binary64AffineLine,4> lines{{{3,4},{1,2},{-1,-2},{0,0}}};
 auto r=enclose_affine_absolute_envelope(lines);
 TOXAL_REQUIRE(r.status==CertifiedEnvelopeStatus::Enclosed&&r.linear_leaves==1&&r.lower<=3.5&&r.upper>=3.5);
 r=enclose_affine_absolute_envelope(std::array<Binary64AffineLine,3>{});
 TOXAL_REQUIRE(r.status==CertifiedEnvelopeStatus::Enclosed&&r.lower==0&&r.upper==0);
}
