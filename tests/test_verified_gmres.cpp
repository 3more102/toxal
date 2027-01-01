#include "test_framework.hpp"
#include "toxal/linalg/verified_gmres.hpp"
#include <array>
#include <cfenv>
#include <limits>
#if defined(__SSE__)
#include <xmmintrin.h>
#endif
using namespace toxal::linalg;

TOXAL_TEST(verified_gmres_rejects_scalar_rounded_false_zero){
    auto a=CsrMatrix::from_triplets(1,1,{{0,0,3}});
    std::array<double,1>b{1},x{1./3};
    const auto old=solve_gmres(a,b,{{10,0,1e-20,PreconditionerType::None},1},x);
    TOXAL_REQUIRE(old.converged && old.residual_norm==0);
    VerifiedGmresOptions o;o.absolute_tolerance=1e-20;o.relative_tolerance=0;
    const auto r=solve_verified_gmres(a,b,o,x);
    TOXAL_REQUIRE(!r.converged);
    TOXAL_REQUIRE(r.status==VerifiedGmresStatus::RepresentableStagnation);
    TOXAL_REQUIRE(r.final_residual.lower==0x1p-54 && r.final_residual.upper==0x1p-54);
}
TOXAL_TEST(verified_gmres_recovers_nonsymmetric_hidden_direction){
    const double d=0x1p52;
    auto a=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,d},{1,1,d}});
    std::array<double,2>b{d,d},x{.25,1};
    const auto old=solve_gmres(a,b,{{10,0,1e-20,PreconditionerType::None},2},x);
    TOXAL_REQUIRE(old.converged && old.residual_norm==0);
    VerifiedGmresOptions o;o.absolute_tolerance=1e-20;o.relative_tolerance=0;
    o.preconditioner=PreconditionerType::None;
    const auto r=solve_verified_gmres(a,b,o,x);
    TOXAL_REQUIRE(r.converged && r.final_residual.upper==0);
    TOXAL_REQUIRE(r.initial_residual.lower==.25);
    TOXAL_REQUIRE(r.solution[0]==0 && r.solution[1]==1);
}
TOXAL_TEST(verified_gmres_detects_exact_residual_below_min_subnormal){
    const double d=std::numeric_limits<double>::denorm_min();
    auto a=CsrMatrix::from_triplets(1,1,{{0,0,.25}});
    std::array<double,1>b{0},x{d};
    VerifiedGmresOptions o;o.absolute_tolerance=0;o.relative_tolerance=.25;
    const auto r=solve_verified_gmres(a,b,o,x);
    TOXAL_REQUIRE(!r.converged);
    TOXAL_REQUIRE(r.status==VerifiedGmresStatus::DefectOutsideBinary64);
    TOXAL_REQUIRE(r.final_residual.lower==0 && r.final_residual.upper==d);
    TOXAL_REQUIRE(r.target.upper==0 && r.solution[0]==d);
}
TOXAL_TEST(verified_gmres_target_is_exact_unrounded_product){
    const double d=std::numeric_limits<double>::denorm_min();
    auto a=CsrMatrix::from_triplets(1,1,{{0,0,.5}});
    std::array<double,1>b{d},x{d};
    VerifiedGmresOptions o;o.absolute_tolerance=0;o.relative_tolerance=.5;
    const auto r=solve_verified_gmres(a,b,o,x);
    TOXAL_REQUIRE(r.converged && r.residual_evaluations==1);
    TOXAL_REQUIRE(r.final_residual.lower==0 && r.final_residual.upper==d);
    TOXAL_REQUIRE(r.target.lower==0 && r.target.upper==d);
    o.relative_tolerance=.25;
    const auto s=solve_verified_gmres(a,b,o,x);
    TOXAL_REQUIRE(!s.converged && s.status==VerifiedGmresStatus::DefectOutsideBinary64);
}
TOXAL_TEST(verified_gmres_overflowing_exact_residual_is_withheld){
    const double m=std::numeric_limits<double>::max();
    auto a=CsrMatrix::from_triplets(1,1,{{0,0,m}});
    std::array<double,1>b{0},x{2};
    VerifiedGmresOptions o;o.absolute_tolerance=1;
    const auto r=solve_verified_gmres(a,b,o,x);
    TOXAL_REQUIRE(!r.converged && r.status==VerifiedGmresStatus::DefectOutsideBinary64);
    TOXAL_REQUIRE(r.final_residual.lower==m && std::isinf(r.final_residual.upper));
}
TOXAL_TEST(verified_gmres_monotone_and_usable_partial_iterate){
    auto a=CsrMatrix::from_triplets(3,3,{{0,0,4},{0,1,1},{1,0,-1},{1,1,3},{1,2,2},{2,1,-1},{2,2,3}});
    std::array<double,3>b{1,2,3};
    VerifiedGmresOptions o;o.relative_tolerance=1e-15;o.absolute_tolerance=1e-15;
    o.inner_limit=1;o.restart=1;o.outer_limit=2;
    const auto r=solve_verified_gmres(a,b,o);
    TOXAL_REQUIRE(!r.converged && r.status==VerifiedGmresStatus::OuterLimit);
    TOXAL_REQUIRE(r.steps.size()==2 && r.steps[0].accepted && r.steps[1].accepted);
    TOXAL_REQUIRE(r.steps[1].residual.upper<r.steps[0].residual.lower);
    TOXAL_REQUIRE(r.total_inner_iterations==2);
}
TOXAL_TEST(verified_gmres_inner_breakdown_retains_audited_iterate){
    auto a=CsrMatrix::from_triplets(2,2,{});
    std::array<double,2>b{1,2},x{3,4};
    VerifiedGmresOptions o;o.preconditioner=PreconditionerType::None;
    const auto r=solve_verified_gmres(a,b,o,x);
    TOXAL_REQUIRE(!r.converged && r.status==VerifiedGmresStatus::InnerBreakdown);
    TOXAL_REQUIRE(r.solution[0]==3 && r.solution[1]==4);
    TOXAL_REQUIRE(r.final_residual.lower==2 && r.final_residual.upper==2);
}
TOXAL_TEST(verified_gmres_validation){
    auto a=CsrMatrix::from_triplets(1,1,{{0,0,1}});
    std::array<double,1>b{1};
    const auto rejected=[&](const VerifiedGmresOptions& o){
        try{(void)solve_verified_gmres(a,b,o);}catch(const std::invalid_argument&){return true;}
        return false;
    };
    VerifiedGmresOptions o;o.restart=0;TOXAL_REQUIRE(rejected(o));
    o={};o.relative_tolerance=1;TOXAL_REQUIRE(rejected(o));
    o={};o.preconditioner=PreconditionerType::IncompleteCholesky0;TOXAL_REQUIRE(rejected(o));
    o={};o.inner_relative_tolerance=std::numeric_limits<double>::quiet_NaN();TOXAL_REQUIRE(rejected(o));
    o={};const int old=std::fegetround();
    if(std::fesetround(FE_UPWARD)==0){const bool bad=rejected(o);std::fesetround(old);TOXAL_REQUIRE(bad);}
}
TOXAL_TEST(verified_gmres_rejects_flush_to_zero_when_available){
#if defined(__SSE__)
    auto a=CsrMatrix::from_triplets(1,1,{{0,0,1}});
    std::array<double,1>b{1};
    const unsigned prior=_mm_getcsr();
    _mm_setcsr(prior|0x8000u);
    bool rejected=false;
    try{(void)solve_verified_gmres(a,b);}catch(const std::invalid_argument&){rejected=true;}
    _mm_setcsr(prior);
    TOXAL_REQUIRE(rejected);
#endif
}
TOXAL_TEST(verified_gmres_reports_strict_ilu_numerical_breakdown){
    auto a=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,1},{1,0,1},{1,1,1}});
    std::array<double,2>b{1,2};
    VerifiedGmresOptions o;o.preconditioner=PreconditionerType::IncompleteLu0;
    const auto r=solve_verified_gmres(a,b,o);
    TOXAL_REQUIRE(!r.converged && r.status==VerifiedGmresStatus::InnerBreakdown);
    TOXAL_REQUIRE(r.final_residual.lower==2 && r.solution[0]==0 && r.solution[1]==0);
}
