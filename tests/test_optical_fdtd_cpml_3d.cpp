#include "test_framework.hpp"
#include "toxal/physics/optical_fdtd_cpml_3d.hpp"
#include "toxal/physics/optical_fdtd_1d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
using namespace toxal::optics;
namespace {
OpticalFdtd3DState field(std::size_t n) {
    OpticalFdtd3DState q;
    for(std::size_t a=0;a<3;++a) {
        q.electric[a].resize(n);q.scaled_magnetic_half[a].resize(n);
        for(std::size_t i=0;i<n;++i) {
            q.electric[a][i]=std::sin(.17*static_cast<double>(i)+.3*static_cast<double>(a));
            q.scaled_magnetic_half[a][i]=std::cos(.21*static_cast<double>(i)+.2*static_cast<double>(a));
        }
    }
    return q;
}
bool same(const OpticalCpml3DState& a,const OpticalCpml3DState& b) {
    return a.field.electric==b.field.electric&&a.field.scaled_magnetic_half==b.field.scaled_magnetic_half&&
           a.electric_memory==b.electric_memory&&a.magnetic_memory_half==b.magnetic_memory_half;
}
template<class F>bool rejects(F f){try{f();}catch(const std::invalid_argument&){return true;}return false;}
}
TOXAL_TEST(optical_cpml_undamped_exact_yee_and_restart) {
    for(auto shape:{std::array<std::size_t,3>{4,5,6},std::array<std::size_t,3>{6,4,5}})
        for(double eps:{1.,2.25,4.})for(double C:{.25,.7,.95}) {
            const std::array<double,3> dx{10e-9,14e-9,18e-9};
            const double dt=C*std::sqrt(eps)/(optical_speed_of_light*std::hypot(1/dx[0],1/dx[1],1/dx[2]));
            const OpticalFdtd3DGrid g{shape,dx,eps};
            const auto input=field(shape[0]*shape[1]*shape[2]);
            const auto q=initialize_optical_cpml_3d(input);
            const auto zero=solve_optical_fdtd_cpml_3d(g,dt,{},q,31);
            const auto ref=solve_optical_fdtd_3d_periodic(g,dt,input,31);
            TOXAL_REQUIRE(zero.state.field.electric==ref.state.electric);
            TOXAL_REQUIRE(zero.state.field.scaled_magnetic_half==ref.state.scaled_magnetic_half);
            TOXAL_REQUIRE_NEAR(zero.peak_memory,0.,0.);
            const OpticalCpml3DProfile p{{1,1,1},{.2/dt,.35/dt,.5/dt},{.04/dt,.06/dt,.1/dt},{1.,2.,3.},3};
            const auto whole=solve_optical_fdtd_cpml_3d(g,dt,p,q,51);
            const auto a=solve_optical_fdtd_cpml_3d(g,dt,p,q,20);
            const auto b=solve_optical_fdtd_cpml_3d(g,dt,p,a.state,31);
            TOXAL_REQUIRE(same(whole.state,b.state));
            TOXAL_REQUIRE_NEAR(whole.peak_field,std::max(a.peak_field,b.peak_field),0.);
            TOXAL_REQUIRE_NEAR(whole.peak_memory,std::max(a.peak_memory,b.peak_memory),0.);
            TOXAL_REQUIRE(whole.final_energy_proxy<5*whole.initial_energy_proxy);
        }
}
TOXAL_TEST(optical_cpml_staggered_recursion_one_step) {
    const OpticalFdtd3DGrid g{{4,4,4},{10e-9,10e-9,10e-9},2.25};
    const double dt=.5*std::sqrt(g.relative_permittivity)*g.spacing_m[0]/(optical_speed_of_light*std::sqrt(3.));
    OpticalCpml3DProfile p{{1,0,0},{.6/dt,0,0},{.1/dt,0,0},{3,1,1},3};
    auto q=initialize_optical_cpml_3d(field(64));
    // Hy derivative in x uses index 1 and a half-position x=.5:
    // polynomial grade=.125; sigma=.075, kappa=1.25, alpha=.05.
    q.magnetic_memory_half[1][1][0]=.125;
    const double sigma=.075,kappa=1.25,alpha=.05;
    const double b=std::exp(-(sigma/kappa+alpha)),a=sigma*(b-1)/(kappa*(sigma+kappa*alpha));
    const double dx=q.field.electric[2][1]-q.field.electric[2][0];
    const double mem=b*.125+a*dx;
    const double dy=q.field.electric[0][16]-q.field.electric[0][0];
    const double s=optical_speed_of_light*dt/g.spacing_m[0];
    const double h=q.field.scaled_magnetic_half[1][0]-s*(dy-(dx/kappa+mem));
    const auto r=solve_optical_fdtd_cpml_3d(g,dt,p,q,1);
    TOXAL_REQUIRE_NEAR(r.state.magnetic_memory_half[1][1][0],mem,2e-16);
    TOXAL_REQUIRE_NEAR(r.state.field.scaled_magnetic_half[1][0],h,2e-16);
}
TOXAL_TEST(optical_cpml_input_guards_and_dark_field) {
    const OpticalFdtd3DGrid g{{4,4,4},{10e-9,10e-9,10e-9},1.};
    const double dt=.5*g.spacing_m[0]/(optical_speed_of_light*std::sqrt(3.));
    OpticalCpml3DProfile p{{1,1,1},{.6/dt,.6/dt,.6/dt},{.1/dt,.1/dt,.1/dt},{3,3,3},3};
    auto f=field(64);for(auto& a:f.electric)std::fill(a.begin(),a.end(),0.);
    for(auto& a:f.scaled_magnetic_half)std::fill(a.begin(),a.end(),0.);
    auto q=initialize_optical_cpml_3d(f);
    const auto dark=solve_optical_fdtd_cpml_3d(g,dt,p,q,100);
    TOXAL_REQUIRE(dark.final_energy_proxy==0&&dark.peak_field==0&&dark.peak_memory==0);
    TOXAL_REQUIRE(same(q,dark.state));
    auto bad=p;bad.thickness_cells[0]=2;TOXAL_REQUIRE(rejects([&]{(void)solve_optical_fdtd_cpml_3d(g,dt,bad,q,1);}));
    bad=p;bad.peak_kappa[1]=.9;TOXAL_REQUIRE(rejects([&]{(void)solve_optical_fdtd_cpml_3d(g,dt,bad,q,1);}));
    bad=p;bad.peak_kappa[1]=9.;TOXAL_REQUIRE(rejects([&]{(void)solve_optical_fdtd_cpml_3d(g,dt,bad,q,1);}));
    bad=p;bad.alpha_rate_per_s[0]=-1.;TOXAL_REQUIRE(rejects([&]{(void)solve_optical_fdtd_cpml_3d(g,dt,bad,q,1);}));
    bad=p;bad.peak_rate_per_s[0]=2.1/dt;TOXAL_REQUIRE(rejects([&]{(void)solve_optical_fdtd_cpml_3d(g,dt,bad,q,1);}));
    bad=p;bad.alpha_rate_per_s[0]=2.1/dt;TOXAL_REQUIRE(rejects([&]{(void)solve_optical_fdtd_cpml_3d(g,dt,bad,q,1);}));
    bad=p;bad.thickness_cells[0]=0;TOXAL_REQUIRE(rejects([&]{(void)solve_optical_fdtd_cpml_3d(g,dt,bad,q,1);}));
    bad=p;bad.grading_order=0;TOXAL_REQUIRE(rejects([&]{(void)solve_optical_fdtd_cpml_3d(g,dt,bad,q,1);}));
    TOXAL_REQUIRE(rejects([&]{(void)solve_optical_fdtd_cpml_3d(g,3*dt,{},q,1);}));
    auto malformed=q;malformed.electric_memory[0][0].pop_back();
    TOXAL_REQUIRE(rejects([&]{(void)solve_optical_fdtd_cpml_3d(g,dt,p,malformed,1);}));
    malformed=q;malformed.electric_memory[0][0][1+4]=.1; // y=1: no sigma support
    TOXAL_REQUIRE(rejects([&]{(void)solve_optical_fdtd_cpml_3d(g,dt,p,malformed,1);}));
    malformed=q;malformed.magnetic_memory_half[0][0][0]=std::numeric_limits<double>::infinity();
    TOXAL_REQUIRE(rejects([&]{(void)solve_optical_fdtd_cpml_3d(g,dt,p,malformed,1);}));
}
