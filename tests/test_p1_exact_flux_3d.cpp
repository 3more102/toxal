#include "test_framework.hpp"
#include "toxal/fem/p1_flux_3d.hpp"
#include <cfenv>
#include <limits>
using namespace toxal::fem;
namespace {
ScalarDiffusion3DProblem unit(){
    ScalarDiffusion3DProblem p;
    p.mesh={{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}};
    return p;
}
}
TOXAL_TEST(p1_exact_flux_cancels_overflowing_tensor_terms){
    auto p=unit();
    p.cell_diffusivity_tensors={{std::ldexp(1.,1023),1.5,1.,std::ldexp(1.,511),0.,0.}};
    const auto q=evaluate_p1_tetrahedral_flux_3d(p,std::array{0.,2.,-std::ldexp(1.,513),0.})[0];
    TOXAL_REQUIRE(q.flux.x==0);
    TOXAL_REQUIRE(q.flux.y==std::ldexp(1.,513));
}
TOXAL_TEST(p1_exact_flux_cancels_overflowing_gradient_terms){
    auto p=unit();
    p.mesh.nodes[2].x=2;
    p.cell_diffusivity={std::ldexp(1.,-1022)};
    const auto q=evaluate_p1_tetrahedral_flux_3d(p,std::array{0.,1e308,1e308,0.})[0];
    TOXAL_REQUIRE(q.gradient.x==1e308);
    TOXAL_REQUIRE(q.gradient.y==-1e308);
    TOXAL_REQUIRE(q.flux.x==-std::ldexp(1e308,-1022));
    TOXAL_REQUIRE(q.flux.y==std::ldexp(1e308,-1022));
}
TOXAL_TEST(p1_exact_flux_mean_before_rounding_overflow){
    auto p=unit(); unsigned callbacks=0;
    p.diffusivity=[&](double x,double,double){++callbacks;return x>0.5?std::ldexp(1.,1023):1.;};
    const auto q=evaluate_p1_tetrahedral_flux_3d(p,std::array{0.,2.,0.,0.})[0];
    TOXAL_REQUIRE(callbacks==4);
    TOXAL_REQUIRE(q.flux.x==-std::ldexp(1.,1022));
}
TOXAL_TEST(p1_exact_flux_mean_before_rounding_subnormal){
    auto p=unit(); unsigned callbacks=0;
    p.diffusivity=[&](double x,double,double){++callbacks;return x>0.5?1.:0.5;};
    const auto tiny=std::numeric_limits<double>::denorm_min();
    const auto q=evaluate_p1_tetrahedral_flux_3d(p,std::array{0.,tiny,0.,0.})[0];
    TOXAL_REQUIRE(callbacks==4);
    TOXAL_REQUIRE(q.flux.x==-tiny);
}
TOXAL_TEST(p1_exact_flux_true_overflow_still_rejected){
    auto p=unit(); p.cell_diffusivity={std::ldexp(1.,1023)};
    bool rejected=false;
    try{(void)evaluate_p1_tetrahedral_flux_3d(p,std::array{0.,2.,0.,0.});}
    catch(const std::overflow_error&){rejected=true;}
    TOXAL_REQUIRE(rejected);
}
TOXAL_TEST(p1_exact_flux_rejects_non_nearest_mode){
    auto p=unit();p.cell_diffusivity={1.};
    const int old=std::fegetround();
    TOXAL_REQUIRE(std::fesetround(FE_UPWARD)==0);
    bool rejected=false;
    try{(void)evaluate_p1_tetrahedral_flux_3d(p,std::array{0.,1.,0.,0.});}
    catch(const std::invalid_argument&){rejected=true;}
    (void)std::fesetround(old);
    TOXAL_REQUIRE(rejected);
}
TOXAL_TEST(p1_exact_flux_recovers_unit_after_large_cancellation){
    auto p=unit();
    p.cell_diffusivity_tensors={{4.,4.,4.,1.,1.,0.}};
    const auto q=evaluate_p1_tetrahedral_flux_3d(p,std::array{0.,std::ldexp(1.,100),-std::ldexp(1.,102),1.})[0];
    TOXAL_REQUIRE(q.flux.x==-1.);
}
TOXAL_TEST(p1_exact_flux_preserves_difference_cancellation){
    auto p=unit();p.mesh.nodes[2].x=1.;p.cell_diffusivity={1.};
    const auto q=evaluate_p1_tetrahedral_flux_3d(p,std::array{std::ldexp(1.,100),1.,0.,std::ldexp(1.,100)})[0];
    TOXAL_REQUIRE(q.gradient.y==-1.);
    TOXAL_REQUIRE(q.flux.y==1.);
}
