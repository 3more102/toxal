#include "test_framework.hpp"
#include "toxal/physics/optical_kerr_helmholtz_1d.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
using namespace toxal::optics;
namespace {
constexpr double wave=600e-9;
std::vector<double> mesh(unsigned n,double length=.8) {
    std::vector<double> x(n+1);
    for(unsigned i=0;i<=n;++i)x[i]=wave*length*i/n;
    return x;
}
template<class F> bool rejects(F f){try{f();}catch(const std::invalid_argument&){return true;}return false;}
}
TOXAL_TEST(kerr_helmholtz_linear_controls_identical_to_native) {
    for(unsigned n:{16u,32u,64u}) {
        auto x=mesh(n);
        std::vector<KerrHelmholtz1DCell> c(n);
        std::vector<Complex> eps(n);
        for(unsigned i=0;i<n;++i){c[i]={i<n/2?1.6:2.2,0.};eps[i]=c[i].linear_relative_permittivity;}
        const auto r=solve_kerr_helmholtz_1d(wave,1.,1.3,x,c);
        const auto linear=solve_helmholtz_1d(wave,1.,1.3,x,eps);
        TOXAL_REQUIRE(r.converged()&&r.accepted_fraction==1.&&r.attempts.empty());
        TOXAL_REQUIRE(r.electric_field==linear.electric_field);
        TOXAL_REQUIRE_NEAR(r.reflectance,linear.reflectance,0.);
        TOXAL_REQUIRE_NEAR(r.transmittance,linear.transmittance,0.);
        TOXAL_REQUIRE(std::abs(r.power_balance_residual)<1e-10);
    }
}
TOXAL_TEST(kerr_helmholtz_uniform_exact_plane_wave_refinement) {
    double previous=1.;
    for(unsigned n:{16u,32u,64u,128u}) {
        const auto x=mesh(n,.7);std::vector<KerrHelmholtz1DCell> c(n,{2.,.25});
        // Exact continuum solution E=exp(i*1.5*k0*x), since 2+.25=1.5^2.
        const auto r=solve_kerr_helmholtz_1d(wave,1.5,1.5,x,c);
        TOXAL_REQUIRE(r.converged());
        double error=0.;
        for(unsigned i=0;i<=n;++i)
            error=std::max(error,std::abs(r.electric_field[i]-std::polar(1.,3*std::numbers::pi*x[i]/wave)));
        TOXAL_REQUIRE(error<previous*.4);previous=error;
        TOXAL_REQUIRE(std::abs(r.power_balance_residual)<1e-8);
        TOXAL_REQUIRE(r.maximum_relative_constitutive_shift<.2);
    }
    TOXAL_REQUIRE(previous<.001);
}
TOXAL_TEST(kerr_helmholtz_nonlinear_continuation_and_power) {
    const auto x=mesh(64);std::vector<KerrHelmholtz1DCell> c(64,{2.,.8});
    const auto r=solve_kerr_helmholtz_1d(wave,1.,1.,x,c);
    TOXAL_REQUIRE(r.converged()&&r.accepted_fraction==1.);
    TOXAL_REQUIRE(r.attempts.size()>=2);
    TOXAL_REQUIRE(std::abs(r.power_balance_residual)<1e-8);
    TOXAL_REQUIRE(r.reflectance>.15&&r.reflectance<.17);
    TOXAL_REQUIRE(r.maximum_relative_constitutive_shift<.5);
    for(const auto& a:r.attempts)if(a.status==KerrHelmholtz1DStageStatus::Converged) {
        TOXAL_REQUIRE(a.final_residual<=a.initial_residual);
        TOXAL_REQUIRE(a.line_search_evaluations>=a.newton_iterations);
    }
}
TOXAL_TEST(kerr_helmholtz_failure_is_partial_not_target_and_guards) {
    const auto x=mesh(32);std::vector<KerrHelmholtz1DCell> c(32,{2.,.8});
    KerrHelmholtz1DOptions opt;opt.max_continuation_attempts=1;
    const auto partial=solve_kerr_helmholtz_1d(wave,1.,1.,x,c,opt);
    TOXAL_REQUIRE(!partial.converged()&&partial.accepted_fraction==.25&&partial.status==KerrHelmholtz1DStatus::ContinuationLimit);
    auto scaled=c;for(auto& z:scaled)z.effective_kerr*=.25;
    const auto exact=solve_kerr_helmholtz_1d(wave,1.,1.,x,scaled);
    for(std::size_t i=0;i<x.size();++i)
        TOXAL_REQUIRE(std::abs(partial.electric_field[i]-exact.electric_field[i])<1e-7);
    opt={};opt.max_relative_constitutive_shift=.05;
    const auto bounded=solve_kerr_helmholtz_1d(wave,1.,1.,x,c,opt);
    TOXAL_REQUIRE(!bounded.converged()&&bounded.accepted_fraction<1.&&bounded.maximum_relative_constitutive_shift<=.05);
    opt={};opt.max_newton_iterations=1;opt.minimum_increment=.1;
    const auto limited=solve_kerr_helmholtz_1d(wave,1.,1.,x,c,opt);
    TOXAL_REQUIRE(!limited.converged()&&limited.accepted_fraction<1.);
    auto bad=c;bad[0].effective_kerr=-.1;
    TOXAL_REQUIRE(rejects([&]{(void)solve_kerr_helmholtz_1d(wave,1.,1.,x,bad);}));
    bad=c;bad[0].linear_relative_permittivity=0.;
    TOXAL_REQUIRE(rejects([&]{(void)solve_kerr_helmholtz_1d(wave,1.,1.,x,bad);}));
    auto xx=x;xx[1]=xx[0];
    TOXAL_REQUIRE(rejects([&]{(void)solve_kerr_helmholtz_1d(wave,1.,1.,xx,c);}));
    opt={};opt.max_relative_constitutive_shift=2.;
    TOXAL_REQUIRE(rejects([&]{(void)solve_kerr_helmholtz_1d(wave,1.,1.,x,c,opt);}));
}
TOXAL_TEST(kerr_helmholtz_retries_failed_stages_without_publishing_them) {
    auto x=mesh(64);std::vector<KerrHelmholtz1DCell> c(64,{2.,.8});
    KerrHelmholtz1DOptions opt;opt.initial_increment=.9;opt.max_newton_iterations=3;opt.max_continuation_attempts=128;
    const auto a=solve_kerr_helmholtz_1d(wave,1.,1.,x,c,opt);
    const auto b=solve_kerr_helmholtz_1d(wave,1.,1.,x,c);
    TOXAL_REQUIRE(a.converged()&&b.converged());
    TOXAL_REQUIRE(std::count_if(a.attempts.begin(),a.attempts.end(),
        [](const auto& attempt){return attempt.status!=KerrHelmholtz1DStageStatus::Converged;})>=1);
    TOXAL_REQUIRE(a.attempts.back().attempted_fraction==1.);
    for(std::size_t i=0;i<x.size();++i)
        TOXAL_REQUIRE(std::abs(a.electric_field[i]-b.electric_field[i])<1e-7);
}
