#include "test_framework.hpp"
#include "toxal/fvm/steady_heat_2d.hpp"
#include "../src/fvm/cartesian_heat_multigrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace {
using namespace toxal::fvm;
using toxal::linalg::PreconditionerType;
const toxal::linalg::SolverOptions tight{4000,2e-13,1e-15,PreconditionerType::IncompleteCholesky0};

HeatBoundary2D fixed(double t) {
    return {HeatBoundaryKind::Temperature,[=](double,double){return t;},0};
}

SteadyHeat2DProblem square(std::size_t n) {
    SteadyHeat2DProblem p;
    p.nx=p.ny=n;
    p.width_m=p.height_m=1;
    p.depth_m=0.2;
    p.conductivity_W_m_K.assign(n*n,1);
    return p;
}
} // namespace

TOXAL_TEST(fvm_series_conductivity_and_film_recover_exact_heat_flux) {
    auto p=square(16);
    p.ny=9;
    p.height_m=0.7;
    p.depth_m=1.2;
    p.conductivity_W_m_K.resize(p.nx*p.ny);
    for (std::size_t c=0;c<p.conductivity_W_m_K.size();++c)
        p.conductivity_W_m_K[c] = c%p.nx<p.nx/2 ? 1 : 10;
    p.boundary[0]=fixed(310);
    p.boundary[1]={HeatBoundaryKind::Convection,[](double,double){return 290.0;},4.0};
    const auto r=solve_steady_heat_2d(p,tight);
    TOXAL_REQUIRE(r.linear_solver.converged);
    const double q=(310.0-290.0)/(0.5/1+0.5/10+1.0/4);
    for (std::size_t j=0;j<p.ny;++j) {
        for (std::size_t i=0;i<p.nx;++i) {
            const double x=(static_cast<double>(i)+0.5)/static_cast<double>(p.nx);
            const double t=310-q*(std::min(x,0.5)+std::max(x-0.5,0.0)/10);
            TOXAL_REQUIRE_NEAR(r.linear_solver.solution[i+p.nx*j],t,1e-9);
        }
        for (std::size_t i=0;i<=p.nx;++i) {
            TOXAL_REQUIRE_NEAR(r.x_face_heat_W[i+(p.nx+1)*j],
                              q*p.height_m*p.depth_m/static_cast<double>(p.ny),1e-9);
        }
    }
    TOXAL_REQUIRE_NEAR(r.outward_heat_W,0,1e-9);
    TOXAL_REQUIRE(r.max_cell_balance_defect_W<1e-9);
}

TOXAL_TEST(fvm_sine_manufactured_solution_is_second_order_and_conservative) {
    constexpr double pi=std::numbers::pi_v<double>;
    const auto verify=[&](bool multigrid) {
        auto options=tight;
        if (multigrid) options.preconditioner=PreconditionerType::None;
        double previous=0;
        for (const auto n : {16u,32u,64u}) {
            auto p=square(n);
            p.boundary.fill(fixed(0));
            p.geometric_multigrid=multigrid;
            p.source_W_m3.resize(p.nx*p.ny);
            const double h=1.0/n;
            const double mean_factor=std::sin(pi*h/2)/(pi*h/2);
            const double mean_factor2=std::sin(pi*h)/(pi*h);
            std::vector<double> exact;
            for (std::size_t j=0;j<p.ny;++j) {
                for (std::size_t i=0;i<p.nx;++i) {
                    const auto sx=std::sin(pi*(static_cast<double>(i)+0.5)*h);
                    const auto y=pi*(static_cast<double>(j)+0.5)*h;
                    const auto first=sx*std::sin(y), second=0.5*sx*std::sin(2*y);
                    exact.push_back(first+second);
                    p.source_W_m3[i+p.nx*j]=2*pi*pi*first*mean_factor*mean_factor+
                                            5*pi*pi*second*mean_factor*mean_factor2;
                }
            }
            const auto r=solve_steady_heat_2d(p,options);
            TOXAL_REQUIRE(r.linear_solver.converged);
            long double square_error=0;
            for (std::size_t i=0;i<exact.size();++i) {
                const auto e=r.linear_solver.solution[i]-exact[i];
                square_error+=e*e;
            }
            const double l2=std::sqrt(static_cast<double>(square_error/exact.size()));
            TOXAL_REQUIRE_NEAR(r.generated_heat_W,8*p.depth_m,2e-13);
            TOXAL_REQUIRE_NEAR(r.outward_heat_W,8*p.depth_m,2e-11);
            TOXAL_REQUIRE(r.max_cell_balance_defect_W<1e-12);
            if (previous>0) TOXAL_REQUIRE(previous/l2>3.9 && previous/l2<4.1);
            previous=l2;
            std::cout << std::setprecision(12) << "FVM_SINE multigrid=" << multigrid << " n=" << n << " unknowns=" << exact.size()
                      << " l2_K=" << l2 << " global_W=" << r.signed_balance_defect_W
                      << " local_W=" << r.max_cell_balance_defect_W << '\n';
        }
    };
    verify(false);
    verify(true);
}

TOXAL_TEST(fvm_outward_flux_sign_and_failure_states_are_explicit) {
    auto p=square(7);
    p.depth_m=1;
    p.conductivity_W_m_K.assign(p.nx*p.ny,2);
    p.boundary[0]=fixed(100);
    p.boundary[1]={HeatBoundaryKind::OutwardFlux,[](double,double){return 4.0;},0};
    const auto r=solve_steady_heat_2d(p,tight);
    TOXAL_REQUIRE(r.linear_solver.converged);
    for (std::size_t j=0;j<p.ny;++j) {
        for (std::size_t i=0;i<p.nx;++i)
            TOXAL_REQUIRE_NEAR(r.linear_solver.solution[i+p.nx*j],
                              100-2*(static_cast<double>(i)+0.5)/7,2e-10);
        TOXAL_REQUIRE_NEAR(r.x_face_heat_W[(p.nx+1)*j],4.0/7,2e-10);
        TOXAL_REQUIRE_NEAR(r.x_face_heat_W[p.nx+(p.nx+1)*j],4.0/7,2e-10);
    }
    TOXAL_REQUIRE_NEAR(r.outward_heat_W,0,2e-10);
    auto limited=tight;
    limited.max_iterations=1;
    limited.preconditioner=PreconditionerType::None;
    const auto capped=solve_steady_heat_2d(p,limited);
    TOXAL_REQUIRE(!capped.linear_solver.converged);
    TOXAL_REQUIRE(capped.x_face_heat_W.empty() && capped.y_face_heat_W.empty());
    p.boundary[0]={};
    bool rejected=false;
    try { (void)solve_steady_heat_2d(p); } catch (const std::invalid_argument&) { rejected=true; }
    TOXAL_REQUIRE(rejected);
    p.boundary[0]=fixed(100);
    p.conductivity_W_m_K[0]=0;
    rejected=false;
    try { (void)solve_steady_heat_2d(p); } catch (const std::invalid_argument&) { rejected=true; }
    TOXAL_REQUIRE(rejected);
    p.conductivity_W_m_K[0]=2;
    p.boundary[1]={HeatBoundaryKind::Convection,[](double,double){return 0.0;},0};
    rejected=false;
    try { (void)solve_steady_heat_2d(p); } catch (const std::invalid_argument&) { rejected=true; }
    TOXAL_REQUIRE(rejected);
}

TOXAL_TEST(fvm_single_cell_resolves_anchors_and_generation_on_both_axes) {
    auto p=square(1);
    p.depth_m=1;
    p.source_W_m3={12};
    p.boundary[0]=fixed(10);
    p.boundary[2]=fixed(12);
    const auto r=solve_steady_heat_2d(p,tight);
    TOXAL_REQUIRE(r.linear_solver.converged);
    TOXAL_REQUIRE_NEAR(r.linear_solver.solution[0],14,1e-13);
    TOXAL_REQUIRE(r.x_face_heat_W.size()==2 && r.y_face_heat_W.size()==2);
    TOXAL_REQUIRE_NEAR(r.x_face_heat_W[0],-8,1e-13);
    TOXAL_REQUIRE_NEAR(r.x_face_heat_W[1],0,0);
    TOXAL_REQUIRE_NEAR(r.y_face_heat_W[0],-4,1e-13);
    TOXAL_REQUIRE_NEAR(r.y_face_heat_W[1],0,0);
    TOXAL_REQUIRE_NEAR(r.outward_heat_W,12,1e-13);
    TOXAL_REQUIRE_NEAR(r.max_cell_balance_defect_W,0,1e-13);
}

TOXAL_TEST(fvm_multigrid_conserves_layered_heat_on_odd_rectangles_and_strips) {
    for (const auto ny : {1u,19u}) {
        auto p=square(13);
        p.ny=ny;
        p.height_m=0.7;
        p.depth_m=0.25;
        p.conductivity_W_m_K.resize(p.nx*p.ny);
        for (std::size_t c=0;c<p.conductivity_W_m_K.size();++c)
            p.conductivity_W_m_K[c]=c%p.nx<6?0.5:50;
        p.boundary[0]=fixed(310);
        p.boundary[1]={HeatBoundaryKind::Convection,[](double,double){return 290.;},4};
        p.geometric_multigrid=true;
        auto mg=tight;
        mg.preconditioner=PreconditionerType::None;
        const auto r=solve_steady_heat_2d(p,mg);
        TOXAL_REQUIRE(r.linear_solver.converged);
        const auto split=6./13;
        const auto q=20/(split/.5+(1-split)/50+.25);
        for (std::size_t c=0;c<p.nx*p.ny;++c) {
            const auto x=(.5+static_cast<double>(c%p.nx))/13;
            const auto exact=310-q*(std::min(split,x)/.5+std::max(x-split,0.)/50);
            TOXAL_REQUIRE_NEAR(r.linear_solver.solution[c],exact,8e-9);
        }
        for (const auto heat:r.x_face_heat_W)
            TOXAL_REQUIRE_NEAR(heat,q*p.height_m*p.depth_m/ny,1e-8);
        TOXAL_REQUIRE_NEAR(r.outward_heat_W,0,1e-8);
        TOXAL_REQUIRE(r.max_cell_balance_defect_W<1e-9);

        mg.max_iterations=1;
        const auto failed=solve_steady_heat_2d(p,mg);
        TOXAL_REQUIRE(!failed.linear_solver.converged && failed.x_face_heat_W.empty());
        bool threw=false;
        try { (void)solve_steady_heat_2d(p,tight); }
        catch (const std::invalid_argument&) { threw=true; }
        TOXAL_REQUIRE(threw);
    }
}

TOXAL_TEST(fvm_multigrid_inverse_action_is_symmetric_positive_and_reuses_scratch) {
    using toxal::linalg::CsrMatrix;
    using toxal::linalg::Triplet;
    constexpr std::size_t nx=9,ny=7,n=nx*ny;
    std::vector<Triplet> entries;
    std::vector<double> diagonal(n,.25),u(n),v(n),mu(n),mv(n),mu_again(n),sum(n),ms(n);
    const auto add_edge=[&](std::size_t a,std::size_t b,double g) {
        entries.push_back({a,b,-g}); entries.push_back({b,a,-g});
        diagonal[a]+=g; diagonal[b]+=g;
    };
    for (std::size_t j=0;j<ny;++j)
        for (std::size_t i=0;i<nx;++i) {
            const auto c=i+nx*j;
            if (i+1<nx) add_edge(c,c+1,1+static_cast<double>(c%7));
            if (j+1<ny) add_edge(c,c+nx,1+static_cast<double>(c%11));
        }
    for (std::size_t i=0;i<n;++i) {
        entries.push_back({i,i,diagonal[i]});
        u[i]=std::sin(static_cast<double>(i));
        v[i]=std::cos(static_cast<double>(i)*.37)+.1;
        sum[i]=u[i]+v[i];
    }
    toxal::fvm::detail::CartesianHeatMultigrid hierarchy(CsrMatrix::from_triplets(n,n,entries),{nx,ny});
    const auto a=hierarchy.action();
    a.apply(a.context,u,mu);
    a.apply(a.context,v,mv);
    a.apply(a.context,sum,ms);
    a.apply(a.context,u,mu_again);
    double uv=0,vu=0,uu=0,vv=0;
    for (std::size_t i=0;i<n;++i) {
        uv+=u[i]*mv[i]; vu+=v[i]*mu[i];
        uu+=u[i]*mu[i]; vv+=v[i]*mv[i];
        TOXAL_REQUIRE_NEAR(ms[i],mu[i]+mv[i],2e-15);
    }
    TOXAL_REQUIRE(mu==mu_again);
    TOXAL_REQUIRE(uu>0 && vv>0);
    TOXAL_REQUIRE_NEAR(uv,vu,2e-13);
}

TOXAL_TEST(fvm_steady_2d_signed_boundary_cancellation_keeps_small_generation) {
    constexpr unsigned faces=4;
    for (unsigned a=0;a<faces;++a) for (unsigned i=0;i<faces;++i)
        for (unsigned j=0;j<faces;++j) {
            if (a==i || a==j || i==j) continue;
            auto p=square(1); p.depth_m=1;
            p.source_W_m3={1};
            p.boundary[a]=fixed(300);
            p.boundary[i]={HeatBoundaryKind::OutwardFlux,[](double,double){return 0x1p100;},0};
            p.boundary[j]={HeatBoundaryKind::OutwardFlux,[](double,double){return -0x1p100;},0};
            const auto r=solve_steady_heat_2d(p,tight);
            TOXAL_REQUIRE(r.linear_solver.converged);
            TOXAL_REQUIRE_NEAR(r.linear_solver.solution[0],300.5,1e-13);
            TOXAL_REQUIRE_NEAR(r.generated_heat_W,1,0);
            TOXAL_REQUIRE_NEAR(r.outward_heat_W,1,1e-13);
            TOXAL_REQUIRE_NEAR(r.signed_balance_defect_W,0,1e-13);
            TOXAL_REQUIRE_NEAR(r.max_cell_balance_defect_W,0,1e-13);
        }
}
