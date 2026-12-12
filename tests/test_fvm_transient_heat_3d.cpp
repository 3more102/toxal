#include "test_framework.hpp"

#include "toxal/fvm/transient_heat_3d.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <utility>
#include <numbers>
#include <stdexcept>

namespace {
using namespace toxal::fvm;
using toxal::linalg::PreconditionerType;
const toxal::linalg::SolverOptions ic0{3000,2e-13,1e-17,PreconditionerType::IncompleteCholesky0};
const toxal::linalg::SolverOptions mg{3000,2e-13,1e-17,PreconditionerType::None};
TransientHeat3DProblem box(std::size_t nx,std::size_t ny,std::size_t nz) {
    TransientHeat3DProblem p;
    p.spatial.nx=nx; p.spatial.ny=ny; p.spatial.nz=nz;
    p.spatial.width_m=p.spatial.height_m=p.spatial.depth_m=1;
    const auto n=nx*ny*nz;
    p.spatial.conductivity_W_m_K.assign(n,1);
    p.volumetric_capacity_J_m3_K.assign(n,1);
    p.initial_temperature_K.assign(n,300);
    p.dt_s=.1;
    p.steps=4;
    return p;
}
} // namespace

TOXAL_TEST(fvm_transient_3d_insulated_heterogeneous_storage_has_exact_uniform_ramp) {
    auto p=box(7,5,9);
    const auto n=p.initial_temperature_K.size();
    p.spatial.source_W_m3.resize(n);
    long double capacity=0;
    for (std::size_t c=0;c<n;++c) {
        p.volumetric_capacity_J_m3_K[c]=1+static_cast<double>(c%7);
        p.spatial.conductivity_W_m_K[c]=1+static_cast<double>(c%11);
        p.spatial.source_W_m3[c]=3.5*p.volumetric_capacity_J_m3_K[c];
        capacity+=p.volumetric_capacity_J_m3_K[c]/static_cast<long double>(n);
    }
    p.energy_limit_J=1e-10;
    for (const auto method:{HeatTimeScheme::BackwardEuler,HeatTimeScheme::CrankNicolson}) {
        p.scheme=method;
        const auto r=solve_transient_heat_3d(p,ic0);
        TOXAL_REQUIRE(r.state==HeatRunState::Complete && r.accepted.size()==p.steps);
        TOXAL_REQUIRE(r.factor_builds==1 && r.multigrid_hierarchy_builds==0);
        for (double t:r.temperature_K) TOXAL_REQUIRE_NEAR(t,301.4,3e-12);
        for (const auto& a:r.accepted) {
            TOXAL_REQUIRE_NEAR(a.source_J,3.5*p.dt_s*capacity,3e-15);
            TOXAL_REQUIRE_NEAR(a.stored_J,a.source_J,2e-12);
            TOXAL_REQUIRE_NEAR(a.outward_J,0,0);
            TOXAL_REQUIRE(a.max_cell_balance_defect_J<1e-12);
        }
    }
}

TOXAL_TEST(fvm_transient_3d_neumann_mode_shows_first_and_second_order_in_time) {
    constexpr double pi=std::numbers::pi_v<double>,end=.03;
    constexpr std::size_t nx=13,ny=7,nz=9;
    auto p=box(nx,ny,nz);
    p.spatial.geometric_multigrid=true;
    const auto eigen=[](double n){return 4*n*n*std::pow(std::sin(pi/(2*n)),2);};
    const auto lambda=eigen(nx)+eigen(ny)+eigen(nz);
    std::vector<double> exact(nx*ny*nz);
    for (std::size_t k=0;k<nz;++k) for (std::size_t j=0;j<ny;++j) for (std::size_t i=0;i<nx;++i) {
        const auto cos_at=[](std::size_t cell,double n) {
            return std::cos(pi*(.5+static_cast<double>(cell))/n);
        };
        const auto mode=cos_at(i,nx)*cos_at(j,ny)*cos_at(k,nz);
        const auto c=i+nx*(j+ny*k);
        p.initial_temperature_K[c]=300+mode;
        exact[c]=300+std::exp(-lambda*end)*mode;
    }
    p.energy_limit_J=1e-10;
    for (const auto method:{HeatTimeScheme::BackwardEuler,HeatTimeScheme::CrankNicolson}) {
        double previous=0;
        p.scheme=method;
        for (auto count:{8u,16u,32u}) {
            p.steps=count;
            p.dt_s=end/count;
            const auto r=solve_transient_heat_3d(p,mg);
            TOXAL_REQUIRE(r.state==HeatRunState::Complete && r.accepted.size()==count);
            TOXAL_REQUIRE(r.multigrid_hierarchy_builds==1 && r.factor_builds==0);
            double e=0,defect=0;
            for (std::size_t c=0;c<exact.size();++c)
                e=std::max(e,std::abs(r.temperature_K[c]-exact[c]));
            for (const auto& a:r.accepted)
                defect=std::max(defect,std::abs(a.signed_balance_defect_J));
            if (previous>0) {
                const auto ratio=previous/e;
                if (method==HeatTimeScheme::BackwardEuler) TOXAL_REQUIRE(ratio>1.85 && ratio<2.05);
                else TOXAL_REQUIRE(ratio>3.9 && ratio<4.1);
            }
            previous=e;
            std::cout<<std::setprecision(12)<<"FVM_3D_TIME scheme="<<static_cast<int>(method)
                     <<" steps="<<count<<" T_max_K="<<e<<" global_J="<<defect<<'\n';
        }
    }
}

TOXAL_TEST(fvm_transient_3d_film_and_rejected_energy_do_not_commit_the_trial) {
    auto p=box(1,1,1);
    p.spatial.boundary[5]={HeatBoundaryKind::Convection,[](double,double,double){return 290.;},2};
    p.scheme=HeatTimeScheme::CrankNicolson;
    p.steps=1;
    const auto r=solve_transient_heat_3d(p,ic0);
    TOXAL_REQUIRE(r.state==HeatRunState::Complete && r.accepted.size()==1);
    // G=1 W/K, C=1 J/K. Crank–Nicolson averages both endpoint rates.
    const auto expected=290+(.95/1.05)*10;
    TOXAL_REQUIRE_NEAR(r.temperature_K.front(),expected,1e-12);
    TOXAL_REQUIRE_NEAR(r.accepted[0].outward_J,.05*(10+expected-290),2e-13);
    TOXAL_REQUIRE_NEAR(r.accepted[0].outward_J,-r.accepted[0].stored_J,2e-13);
    p=box(1,1,1);
    p.spatial.source_W_m3={1};
    p.energy_limit_J=1e-18;
    const auto rejected=solve_transient_heat_3d(p,ic0);
    TOXAL_REQUIRE(rejected.state==HeatRunState::EnergyLimit && rejected.rejected_energy);
    TOXAL_REQUIRE(rejected.accepted.empty() && rejected.temperature_K==p.initial_temperature_K);

    // A representable half-degree increment crosses the binary64 binade
    // boundary on the first step; the next identical increment rounds
    // away. This artificial large offset checks the nonempty accepted
    // prefix and last field, not an engineering temperature prediction.
    const auto threshold=std::ldexp(1.,52);
    p.initial_temperature_K={threshold-.5};
    p.spatial.source_W_m3={.5};
    p.dt_s=1;
    p.steps=3;
    p.energy_limit_J=.125;
    const auto prefix=solve_transient_heat_3d(p,ic0);
    TOXAL_REQUIRE(prefix.state==HeatRunState::EnergyLimit && prefix.rejected_energy);
    TOXAL_REQUIRE(prefix.accepted.size()==1);
    TOXAL_REQUIRE_NEAR(prefix.temperature_K[0],threshold,0);
    TOXAL_REQUIRE_NEAR(prefix.accepted.front().stored_J,.5,0);
    TOXAL_REQUIRE_NEAR(prefix.rejected_energy->time_s,2,0);
    TOXAL_REQUIRE_NEAR(prefix.rejected_energy->signed_balance_defect_J,.5,0);

}

TOXAL_TEST(fvm_transient_3d_linear_cap_and_unresolved_or_invalid_capacity_are_rejected) {
    auto p=box(4,3,5);
    p.spatial.geometric_multigrid=true;
    p.spatial.boundary[4]={HeatBoundaryKind::Temperature,[](double,double,double){return 310.;},0};
    auto cap=mg;
    cap.max_iterations=1;
    const auto failed=solve_transient_heat_3d(p,cap);
    TOXAL_REQUIRE(failed.state==HeatRunState::LinearNonconvergence);
    TOXAL_REQUIRE(failed.accepted.empty() && !failed.rejected_energy);
    TOXAL_REQUIRE(failed.temperature_K==p.initial_temperature_K);
    const auto rejects=[&]<class Exception>() {
        try { (void)solve_transient_heat_3d(p,mg); }
        catch (const Exception&) { return true; }
        return false;
    };
    p.volumetric_capacity_J_m3_K[0]=0;
    TOXAL_REQUIRE(rejects.operator()<std::invalid_argument>());
    p.volumetric_capacity_J_m3_K[0]=1e-80;
    TOXAL_REQUIRE(rejects.operator()<std::range_error>());
    p.volumetric_capacity_J_m3_K[0]=1;
    p.dt_s=0;
    TOXAL_REQUIRE(rejects.operator()<std::invalid_argument>());
}

namespace {
AdaptiveTransientHeat3DProblem adaptive_box(std::size_t nx,std::size_t ny,std::size_t nz) {
    auto fixed=box(nx,ny,nz);
    AdaptiveTransientHeat3DProblem p;
    p.spatial=std::move(fixed.spatial);
    p.volumetric_capacity_J_m3_K=std::move(fixed.volumetric_capacity_J_m3_K);
    p.initial_temperature_K=std::move(fixed.initial_temperature_K);
    p.end_time_s=.037123;
    p.initial_step_s=.03;
    p.min_step_s=1e-6;
    p.max_step_s=.04;
    p.local_error_limit_K=1e-4;
    return p;
}
}

TOXAL_TEST(fvm_transient_3d_adaptive_modes_reduce_error_and_conserve_on_retained_substeps) {
    auto p=adaptive_box(9,7,5);
    p.spatial.geometric_multigrid=true;
    std::size_t boundary_evaluations=0;
    p.spatial.boundary[5]={HeatBoundaryKind::OutwardFlux,
        [&](double,double,double){++boundary_evaluations; return 0.;},0};
    p.energy_limit_J=1e-10;
    constexpr auto pi=std::numbers::pi_v<double>;
    const auto nx=static_cast<double>(p.spatial.nx);
    const auto eigen=4*nx*nx*std::pow(std::sin(3*pi/(2*nx)),2);
    for (std::size_t i=0;i<p.initial_temperature_K.size();++i)
        p.initial_temperature_K[i]=300+std::cos(3*pi*(.5+static_cast<double>(i%p.spatial.nx))/nx);
    for (const auto scheme:{HeatTimeScheme::BackwardEuler,HeatTimeScheme::CrankNicolson}) {
        p.scheme=scheme;
        double previous=0;
        for (const auto tol:{.002,.0001}) {
            p.local_error_limit_K=tol;
            boundary_evaluations=0;
            const auto r=solve_adaptive_transient_heat_3d(p,mg);
            TOXAL_REQUIRE(boundary_evaluations==p.spatial.nx*p.spatial.ny);
            TOXAL_REQUIRE(r.state==AdaptiveHeatStop3D::Complete && r.time_s==p.end_time_s);
            TOXAL_REQUIRE(r.attempts.front().decision==AdaptiveHeatDecision3D::TemperatureError);
            TOXAL_REQUIRE(r.factor_builds==0 && r.multigrid_hierarchy_builds==2*r.attempts.size());
            std::size_t kept=0;
            long double discrete=1;
            for (const auto& a:r.attempts) {
                if (a.decision!=AdaptiveHeatDecision3D::Accepted) continue;
                TOXAL_REQUIRE(a.estimated_error_K && *a.estimated_error_K<=tol);
                const auto z=eigen*a.duration_s/2;
                const auto gain=scheme==HeatTimeScheme::CrankNicolson?(1-z/2)/(1+z/2):1/(1+z);
                discrete*=static_cast<long double>(gain)*gain;
                kept+=2;
            }
            TOXAL_REQUIRE(kept==r.accepted_substeps.size());
            TOXAL_REQUIRE(r.accepted_substeps.back().time_s==p.end_time_s);
            double prior_time=0,error=0;
            for (const auto& e:r.accepted_substeps) {
                TOXAL_REQUIRE(e.time_s>prior_time && e.source_J==0 && e.outward_J==0);
                TOXAL_REQUIRE(std::abs(e.signed_balance_defect_J)<1e-12 && e.max_cell_balance_defect_J<1e-12);
                prior_time=e.time_s;
            }
            for (std::size_t c=0;c<r.temperature_K.size();++c) {
                const auto mode=p.initial_temperature_K[c]-300;
                TOXAL_REQUIRE_NEAR(r.temperature_K[c],300+discrete*mode,4e-12);
                error=std::max(error,std::abs(r.temperature_K[c]-(300+std::exp(-eigen*p.end_time_s)*mode)));
            }
            if (previous>0) TOXAL_REQUIRE(error<previous*.56);
            previous=error;
            std::cout<<"FVM_3D_ADAPTIVE scheme="<<static_cast<int>(scheme)<<" tol="<<tol<<" substeps="<<kept
                     <<" attempts="<<r.attempts.size()<<" semi_discrete_error_K="<<error<<'\n';
        }
    }
}

TOXAL_TEST(fvm_transient_3d_adaptive_rejects_second_half_atomically_and_checks_controls) {
    auto p=adaptive_box(1,1,1);
    const auto threshold=std::ldexp(1.,52);
    p.initial_temperature_K={threshold-.5};
    p.spatial.source_W_m3={.5};
    p.end_time_s=p.initial_step_s=p.min_step_s=p.max_step_s=2.;
    p.energy_limit_J=.125;
    const auto stopped=solve_adaptive_transient_heat_3d(p,ic0);
    TOXAL_REQUIRE(stopped.state==AdaptiveHeatStop3D::MinimumStep);
    TOXAL_REQUIRE(stopped.attempts.size()==1 && stopped.attempts.front().decision==AdaptiveHeatDecision3D::EnergyLimit);
    TOXAL_REQUIRE(stopped.accepted_substeps.empty() && stopped.time_s==0);
    TOXAL_REQUIRE(stopped.temperature_K==p.initial_temperature_K && stopped.factor_builds==2);

    p=adaptive_box(1,1,1);
    p.initial_step_s=.01;
    p.max_attempts=1;
    const auto prefix=solve_adaptive_transient_heat_3d(p,ic0);
    TOXAL_REQUIRE(prefix.state==AdaptiveHeatStop3D::AttemptLimit && prefix.time_s==.01);
    TOXAL_REQUIRE(prefix.accepted_substeps.size()==2);
    p.initial_step_s=p.min_step_s=p.max_step_s=.01;
    p.end_time_s=.0105;
    p.max_attempts=4;
    p.spatial.source_W_m3={2};
    p.energy_limit_J=1e-11;
    const auto clipped=solve_adaptive_transient_heat_3d(p,ic0);
    TOXAL_REQUIRE(clipped.state==AdaptiveHeatStop3D::Complete && clipped.time_s==p.end_time_s);
    TOXAL_REQUIRE(clipped.attempts.size()==2 && clipped.accepted_substeps.size()==4);
    TOXAL_REQUIRE(clipped.attempts.back().duration_s<p.min_step_s);
    TOXAL_REQUIRE_NEAR(clipped.temperature_K[0],300+2*p.end_time_s,2e-13);
    double supplied=0;
    for (const auto& step:clipped.accepted_substeps) supplied+=step.source_J;
    TOXAL_REQUIRE_NEAR(supplied,2*p.end_time_s,1e-16);
    p.initial_step_s=p.end_time_s=p.min_step_s=p.max_step_s=std::numeric_limits<double>::denorm_min();
    const auto resolution=solve_adaptive_transient_heat_3d(p,ic0);
    TOXAL_REQUIRE(resolution.state==AdaptiveHeatStop3D::TimeResolution && resolution.attempts.empty());
    p=adaptive_box(1,1,1);
    p.max_step_s=p.initial_step_s/2;
    bool rejected=false;
    try { (void)solve_adaptive_transient_heat_3d(p,ic0); } catch (const std::invalid_argument&) { rejected=true; }
    TOXAL_REQUIRE(rejected);
}

TOXAL_TEST(fvm_transient_3d_adaptive_linear_failure_keeps_original_field) {
    auto p=adaptive_box(7,5,3);
    p.spatial.geometric_multigrid=true;
    p.spatial.boundary[1]={HeatBoundaryKind::Temperature,[](double,double,double){return 380.;},0};
    p.max_attempts=1;
    auto cap=mg;
    cap.max_iterations=1;
    const auto r=solve_adaptive_transient_heat_3d(p,cap);
    TOXAL_REQUIRE(r.state==AdaptiveHeatStop3D::AttemptLimit && r.time_s==0.);
    TOXAL_REQUIRE(r.attempts.size()==1 && r.attempts.front().decision==AdaptiveHeatDecision3D::LinearNonconvergence);
    TOXAL_REQUIRE(r.accepted_substeps.empty() && r.temperature_K==p.initial_temperature_K);
}

TOXAL_TEST(fvm_transient_3d_adaptive_two_slot_setup_cache_preserves_results) {
    auto p=adaptive_box(5,4,3);
    p.initial_step_s=p.max_step_s=.015625;
    p.end_time_s=.125;
    p.local_error_limit_K=1e-4;
    p.energy_limit_J=1e-10;
    p.spatial.source_W_m3.assign(p.initial_temperature_K.size(),2);
    for (const auto use_mg:{false,true}) {
        p.spatial.geometric_multigrid=use_mg;
        const auto& options=use_mg?mg:ic0;
        p.reuse_step_operators=false;
        const auto raw=solve_adaptive_transient_heat_3d(p,options);
        p.reuse_step_operators=true;
        const auto fast=solve_adaptive_transient_heat_3d(p,options);
        TOXAL_REQUIRE(raw.state==AdaptiveHeatStop3D::Complete && fast.state==raw.state);
        TOXAL_REQUIRE(fast.temperature_K==raw.temperature_K && fast.time_s==raw.time_s);
        TOXAL_REQUIRE(fast.attempts.size()==8 && fast.accepted_substeps.size()==16);
        TOXAL_REQUIRE(raw.matrix_builds==16 && fast.matrix_builds==2);
        TOXAL_REQUIRE(fast.multigrid_hierarchy_builds==(use_mg?2:0));
        TOXAL_REQUIRE(fast.factor_builds==(use_mg?0:2));
        for (std::size_t i=0;i<fast.accepted_substeps.size();++i) {
            const auto& a=fast.accepted_substeps[i];
            const auto& b=raw.accepted_substeps[i];
            TOXAL_REQUIRE(a.time_s==b.time_s && a.source_J==b.source_J && a.outward_J==b.outward_J);
            TOXAL_REQUIRE(a.stored_J==b.stored_J && a.signed_balance_defect_J==b.signed_balance_defect_J);
            TOXAL_REQUIRE(a.max_cell_balance_defect_J==b.max_cell_balance_defect_J && a.linear_iterations==b.linear_iterations);
        }
    }

    // A clipped remainder creates two distinct keys after repeated steps.
    p.end_time_s=.122;
    p.reuse_step_operators=true;
    const auto clipped=solve_adaptive_transient_heat_3d(p,mg);
    TOXAL_REQUIRE(clipped.state==AdaptiveHeatStop3D::Complete && clipped.time_s==p.end_time_s);
    TOXAL_REQUIRE(clipped.matrix_builds==4);
    p.reuse_step_operators=false;
    TOXAL_REQUIRE(clipped.temperature_K==solve_adaptive_transient_heat_3d(p,mg).temperature_K);
}

TOXAL_TEST(fvm_transient_3d_implicit_zero_source_matches_explicit_zero_field) {
    auto p=box(9,5,3);
    p.spatial.boundary[1]={HeatBoundaryKind::Convection,[](double,double,double){return 285.;},1.5};
    p.spatial.boundary[4]={HeatBoundaryKind::OutwardFlux,[](double,double,double){return 2.;},0};
    p.scheme=HeatTimeScheme::CrankNicolson;
    p.energy_limit_J=1e-10;
    for (const bool use_mg:{false,true}) {
        p.spatial.geometric_multigrid=use_mg;
        p.spatial.source_W_m3.clear();
        const auto& options=use_mg?mg:ic0;
        const auto implicit=solve_transient_heat_3d(p,options);
        p.spatial.source_W_m3.assign(p.initial_temperature_K.size(),0.);
        const auto explicit_zero=solve_transient_heat_3d(p,options);
        TOXAL_REQUIRE(implicit.state==HeatRunState::Complete && explicit_zero.state==implicit.state);
        TOXAL_REQUIRE(implicit.temperature_K==explicit_zero.temperature_K && implicit.accepted.size()==p.steps);
        for (std::size_t i=0;i<p.steps;++i) {
            const auto& a=implicit.accepted[i];
            const auto& b=explicit_zero.accepted[i];
            TOXAL_REQUIRE(a.time_s==b.time_s && a.source_J==b.source_J && a.outward_J==b.outward_J);
            TOXAL_REQUIRE(a.stored_J==b.stored_J && a.signed_balance_defect_J==b.signed_balance_defect_J);
            TOXAL_REQUIRE(a.max_cell_balance_defect_J==b.max_cell_balance_defect_J && a.linear_iterations==b.linear_iterations);
        }
    }
}

TOXAL_TEST(fvm_transient_3d_diagonal_tensor_fixed_and_adaptive_match_discrete_eigenmode) {
    constexpr double pi=std::numbers::pi_v<double>, capacity=2.5;
    constexpr std::array<std::size_t,3> count{10,8,12};
    constexpr std::array<double,3> length{.7,1.3,.9}, k{.3,2.2,5.1};
    auto p=box(count[0],count[1],count[2]);
    p.spatial.width_m=length[0]; p.spatial.height_m=length[1]; p.spatial.depth_m=length[2];
    p.spatial.conductivity_W_m_K.clear();
    const auto n=p.initial_temperature_K.size();
    p.volumetric_capacity_J_m3_K.assign(n,capacity);
    double lambda=0;
    for (std::size_t d=0;d<3;++d) {
        p.spatial.diagonal_conductivity_W_m_K[d].assign(n,k[d]);
        const auto nd=static_cast<double>(count[d]);
        lambda+=4*k[d]/capacity*std::pow(nd/length[d]*std::sin(pi/(2*nd)),2);
    }
    for (std::size_t z=0;z<count[2];++z) for (std::size_t y=0;y<count[1];++y)
        for (std::size_t x=0;x<count[0];++x) {
            const std::array q{x,y,z};
            auto mode=1.;
            for (std::size_t d=0;d<3;++d)
                mode*=std::cos(pi*(static_cast<double>(q[d])+.5)/static_cast<double>(count[d]));
            p.initial_temperature_K[x+count[0]*(y+count[1]*z)]=300.+mode;
        }
    p.dt_s=.001; p.steps=7; p.energy_limit_J=2e-10;
    for (auto scheme:{HeatTimeScheme::BackwardEuler,HeatTimeScheme::CrankNicolson}) {
        p.scheme=scheme;
        const auto theta=scheme==HeatTimeScheme::BackwardEuler?1.:.5;
        const auto decay=[&](double dt){return (1-(1-theta)*dt*lambda)/(1+theta*dt*lambda);};
        const auto verify=[&](const auto& field,const auto& ledger,double factor) {
            for (std::size_t c=0;c<n;++c)
                TOXAL_REQUIRE_NEAR(field[c],300+factor*(p.initial_temperature_K[c]-300),2e-10);
            for (const auto& e:ledger) {
                TOXAL_REQUIRE(e.outward_J==0.);
                TOXAL_REQUIRE(std::abs(e.signed_balance_defect_J)<2e-10);
                TOXAL_REQUIRE(e.max_cell_balance_defect_J<2e-10);
            }
        };
        const auto fixed=solve_transient_heat_3d(p,ic0);
        TOXAL_REQUIRE(fixed.state==HeatRunState::Complete && fixed.accepted.size()==p.steps);
        verify(fixed.temperature_K,fixed.accepted,std::pow(decay(p.dt_s),static_cast<double>(p.steps)));

        AdaptiveTransientHeat3DProblem a;
        a.spatial=p.spatial;
        a.volumetric_capacity_J_m3_K=p.volumetric_capacity_J_m3_K;
        a.initial_temperature_K=p.initial_temperature_K;
        a.end_time_s=.012; a.initial_step_s=.006; a.min_step_s=1e-6; a.max_step_s=.006;
        a.local_error_limit_K=1e-5; a.scheme=scheme; a.energy_limit_J=p.energy_limit_J;
        a.reuse_step_operators=true;
        const auto r=solve_adaptive_transient_heat_3d(a,ic0);
        TOXAL_REQUIRE(r.state==AdaptiveHeatStop3D::Complete);
        TOXAL_REQUIRE_NEAR(r.time_s,a.end_time_s,0.);
        double factor=1.;
        std::size_t accepted=0,rejected=0;
        for (const auto& trial:r.attempts) {
            if (trial.decision==AdaptiveHeatDecision3D::Accepted) {
                factor*=std::pow(decay(trial.duration_s/2),2.);
                ++accepted;
            } else {
                TOXAL_REQUIRE(trial.decision==AdaptiveHeatDecision3D::TemperatureError);
                ++rejected;
            }
        }
        TOXAL_REQUIRE(rejected>0 && accepted>1 && r.accepted_substeps.size()==2*accepted);
        verify(r.temperature_K,r.accepted_substeps,factor);
    }
    p.initial_temperature_K.pop_back();
    try { (void)solve_transient_heat_3d(p,ic0); }
    catch (const std::invalid_argument&) { return; }
    TOXAL_REQUIRE(false);
}

TOXAL_TEST(fvm_transient_3d_rectilinear_uses_actual_area_volume_and_boundary_center) {
    auto p=box(4,3,2);
    p.spatial.axis_faces_m={{{0,.07,.29,.51,1},{0,.12,.71,1},{0,.33,1}}};
    const auto& x=p.spatial.axis_faces_m[0];
    const auto& y=p.spatial.axis_faces_m[1];
    const auto& z=p.spatial.axis_faces_m[2];
    const auto flux=[](double a,double b,double c) { return 1.+4.*a+2.*b+.7*c; };
    p.spatial.boundary[1]={HeatBoundaryKind::OutwardFlux,flux,0};
    p.spatial.boundary[2]={HeatBoundaryKind::OutwardFlux,flux,0};
    p.spatial.boundary[5]={HeatBoundaryKind::OutwardFlux,flux,0};
    const auto n=p.initial_temperature_K.size();
    p.spatial.source_W_m3.resize(n);
    double capacity=0.,net=0.;
    constexpr double ramp=2.5;
    for (std::size_t k=0;k<p.spatial.nz;++k) for (std::size_t j=0;j<p.spatial.ny;++j)
        for (std::size_t i=0;i<p.spatial.nx;++i) {
            const auto c=i+p.spatial.nx*(j+p.spatial.ny*k);
            const auto dx=x[i+1]-x[i],dy=y[j+1]-y[j],dz=z[k+1]-z[k];
            const auto cx=(x[i+1]+x[i])/2,cy=(y[j+1]+y[j])/2,cz=(z[k+1]+z[k])/2;
            auto q=0.;
            if (i+1==p.spatial.nx) q+=dy*dz*flux(1.,cy,cz);
            if (j==0) q+=dx*dz*flux(cx,0.,cz);
            if (k+1==p.spatial.nz) q+=dx*dy*flux(cx,cy,1.);
            const auto cv=1.+static_cast<double>(c%7);
            p.volumetric_capacity_J_m3_K[c]=cv;
            p.spatial.source_W_m3[c]=ramp*cv+q/(dx*dy*dz);
            capacity+=cv*dx*dy*dz;
            net+=q;
        }
    TOXAL_REQUIRE_NEAR(net,14.40,2e-14);
    p.dt_s=.08; p.steps=4; p.energy_limit_J=2e-11;
    for (auto scheme:{HeatTimeScheme::BackwardEuler,HeatTimeScheme::CrankNicolson}) {
        p.scheme=scheme;
        const auto r=solve_transient_heat_3d(p,ic0);
        TOXAL_REQUIRE(r.state==HeatRunState::Complete && r.accepted.size()==p.steps);
        for (double t:r.temperature_K) TOXAL_REQUIRE_NEAR(t,300.+ramp*.32,4e-11);
        for (const auto& e:r.accepted) {
            TOXAL_REQUIRE_NEAR(e.outward_J,net*p.dt_s,2e-14);
            TOXAL_REQUIRE_NEAR(e.stored_J,ramp*capacity*p.dt_s,2e-11);
            TOXAL_REQUIRE_NEAR(e.source_J,(net+ramp*capacity)*p.dt_s,2e-14);
            TOXAL_REQUIRE(e.max_cell_balance_defect_J<2e-11);
        }
    }
    AdaptiveTransientHeat3DProblem a;
    a.spatial=p.spatial;
    a.volumetric_capacity_J_m3_K=p.volumetric_capacity_J_m3_K;
    a.initial_temperature_K=p.initial_temperature_K;
    a.end_time_s=.32; a.initial_step_s=.08; a.min_step_s=1e-6; a.max_step_s=.2;
    a.local_error_limit_K=1e-7; a.energy_limit_J=p.energy_limit_J;
    const auto r=solve_adaptive_transient_heat_3d(a,ic0);
    TOXAL_REQUIRE(r.state==AdaptiveHeatStop3D::Complete && r.time_s==a.end_time_s);
    double stored=0.,outward=0.;
    for (const auto& e:r.accepted_substeps) {stored+=e.stored_J;outward+=e.outward_J;}
    TOXAL_REQUIRE_NEAR(stored,ramp*capacity*a.end_time_s,2e-11);
    TOXAL_REQUIRE_NEAR(outward,net*a.end_time_s,2e-14);
    for (double t:r.temperature_K) TOXAL_REQUIRE_NEAR(t,300.+ramp*.32,4e-11);
}

TOXAL_TEST(fvm_transient_3d_fixed_pulse_integrates_switches_inside_steps) {
    auto p=box(8,6,4);
    p.spatial.axis_faces_m[2]={0.,.04,.2,.8,1.};
    const auto n=p.initial_temperature_K.size();
    p.spatial.source_W_m3.resize(n);
    for (std::size_t c=0;c<n;++c) {
        const auto cap=1.+static_cast<double>(c%5);
        p.volumetric_capacity_J_m3_K[c]=cap;
        p.spatial.source_W_m3[c]=4.*cap;
    }
    // First step contains two switches. Last one lands on a grid endpoint.
    p.source_schedule={{0.,0.},{.025,2.},{.075,0.},{.125,3.},{.2,0.}};
    p.dt_s=.1; p.steps=3; p.energy_limit_J=1e-10;
    long double capacity=0;
    for (std::size_t c=0;c<n;++c) {
        const auto& z=p.spatial.axis_faces_m[2];
        const auto k=c/(p.spatial.nx*p.spatial.ny);
        capacity+=(z[k+1]-z[k])*p.volumetric_capacity_J_m3_K[c]/48.;
    }
    constexpr std::array equivalent_duration{.1,.225,0.};
    for (auto scheme:{HeatTimeScheme::BackwardEuler,HeatTimeScheme::CrankNicolson}) {
        p.scheme=scheme;
        const auto r=solve_transient_heat_3d(p,ic0);
        TOXAL_REQUIRE(r.state==HeatRunState::Complete && r.accepted.size()==3 && r.factor_builds==1);
        for (std::size_t j=0;j<r.accepted.size();++j) {
            const auto& e=r.accepted[j];
            TOXAL_REQUIRE_NEAR(e.source_J,4.*equivalent_duration[j]*capacity,3e-14);
            TOXAL_REQUIRE_NEAR(e.stored_J,e.source_J,4e-12);
            TOXAL_REQUIRE(e.outward_J==0. && e.max_cell_balance_defect_J<1e-10);
        }
        for (double t:r.temperature_K) TOXAL_REQUIRE_NEAR(t,301.3,5e-12);
    }
    p.source_schedule={{0.,1.}};
    const auto unit=solve_transient_heat_3d(p,ic0);
    p.source_schedule.clear();
    const auto legacy=solve_transient_heat_3d(p,ic0);
    TOXAL_REQUIRE(unit.temperature_K==legacy.temperature_K);
    for (std::size_t j=0;j<legacy.accepted.size();++j) {
        TOXAL_REQUIRE(unit.accepted[j].source_J==legacy.accepted[j].source_J);
        TOXAL_REQUIRE(unit.accepted[j].signed_balance_defect_J==legacy.accepted[j].signed_balance_defect_J);
    }
}

TOXAL_TEST(fvm_transient_3d_adaptive_pulse_is_event_aligned_and_conservative) {
    auto p=box(8,6,4);
    constexpr double pi=std::numbers::pi_v<double>;
    constexpr double n=8.;
    const auto lambda=4*n*n*std::pow(std::sin(pi/(2*n)),2);
    p.spatial.source_W_m3.resize(p.initial_temperature_K.size());
    for (std::size_t c=0;c<p.initial_temperature_K.size();++c)
        p.spatial.source_W_m3[c]=2.+std::cos(pi*(.5+static_cast<double>(c%8))/n);
    AdaptiveTransientHeat3DProblem a;
    a.spatial=p.spatial;
    a.volumetric_capacity_J_m3_K=p.volumetric_capacity_J_m3_K;
    a.initial_temperature_K=p.initial_temperature_K;
    a.end_time_s=.05; a.initial_step_s=.017; a.min_step_s=1e-5; a.max_step_s=.02;
    a.local_error_limit_K=1e-6; a.energy_limit_J=1e-11;
    a.scheme=HeatTimeScheme::CrankNicolson;
    a.source_schedule={{0.,2.},{.013,0.},{.021,3.},{.039,0.}};
    a.reuse_step_operators=true;
    const auto r=solve_adaptive_transient_heat_3d(a,ic0);
    TOXAL_REQUIRE(r.state==AdaptiveHeatStop3D::Complete && r.time_s==a.end_time_s);
    std::size_t sub=0, rejects=0;
    double time=0.,amp=0., energy=0.;
    for (const auto& attempt:r.attempts) {
        auto stop=a.end_time_s,scale=0.;
        for (const auto& s:a.source_schedule) {
            if (s.start_s>attempt.start_time_s) {stop=s.start_s; break;}
            scale=s.scale;
        }
        TOXAL_REQUIRE(attempt.start_time_s+attempt.duration_s<=std::nextafter(stop,1.));
        if (attempt.decision!=AdaptiveHeatDecision3D::Accepted) {
            TOXAL_REQUIRE(attempt.decision==AdaptiveHeatDecision3D::TemperatureError);
            ++rejects;
            continue;
        }
        const auto dt=attempt.duration_s/2;
        const auto alpha=(1-dt*lambda/2)/(1+dt*lambda/2);
        for (int i=0;i<2;++i) {
            TOXAL_REQUIRE(sub<r.accepted_substeps.size());
            const auto& e=r.accepted_substeps[sub++];
            TOXAL_REQUIRE(e.time_s>time);
            time=e.time_s;
            amp=scale/lambda+alpha*(amp-scale/lambda);
            energy+=e.source_J;
            TOXAL_REQUIRE_NEAR(e.source_J,2*scale*dt,2e-15);
            TOXAL_REQUIRE(e.outward_J==0. && std::abs(e.signed_balance_defect_J)<1e-11);
        }
    }
    TOXAL_REQUIRE(rejects>0 && sub==r.accepted_substeps.size());
    for (std::size_t i=1;i<a.source_schedule.size();++i)
        TOXAL_REQUIRE(std::any_of(r.accepted_substeps.begin(),r.accepted_substeps.end(),[&](const auto& e) {
            return e.time_s==a.source_schedule[i].start_s;
        }));
    TOXAL_REQUIRE_NEAR(energy,2*(2*.013+3*(.039-.021)),1e-14);
    for (std::size_t c=0;c<r.temperature_K.size();++c) {
        const auto mode=std::cos(pi*(.5+static_cast<double>(c%8))/n);
        TOXAL_REQUIRE_NEAR(r.temperature_K[c],300.+energy+amp*mode,2e-10);
    }
    a.max_attempts=1; // force the first temperature-error rejection to be terminal
    const auto rejected=solve_adaptive_transient_heat_3d(a,ic0);
    TOXAL_REQUIRE(rejected.state==AdaptiveHeatStop3D::AttemptLimit &&
                 rejected.attempts.front().decision==AdaptiveHeatDecision3D::TemperatureError);
    TOXAL_REQUIRE(rejected.accepted_substeps.empty() && rejected.time_s==0.);
    TOXAL_REQUIRE(rejected.temperature_K==a.initial_temperature_K);
}

TOXAL_TEST(fvm_transient_3d_source_schedule_rejects_bad_inputs_before_callbacks) {
    auto p=box(2,2,2);
    std::size_t calls=0;
    p.spatial.boundary[0]={HeatBoundaryKind::OutwardFlux,[&](double,double,double){++calls;return 0.;},0.};
    const auto invalid=std::array{
        std::vector<HeatSourceSegment3D>{{.1,1.}},
        std::vector<HeatSourceSegment3D>{{0.,1.},{0.,2.}},
        std::vector<HeatSourceSegment3D>{{0.,1.},{.4,2.}},
        std::vector<HeatSourceSegment3D>{{0.,-1.}},
        std::vector<HeatSourceSegment3D>{{0.,std::numeric_limits<double>::infinity()}},
        std::vector<HeatSourceSegment3D>{{0.,1.},{std::numeric_limits<double>::quiet_NaN(),0.}}};
    AdaptiveTransientHeat3DProblem a;
    a.spatial=p.spatial;
    a.volumetric_capacity_J_m3_K=p.volumetric_capacity_J_m3_K;
    a.initial_temperature_K=p.initial_temperature_K;
    a.end_time_s=.4; a.initial_step_s=.05; a.min_step_s=1e-5; a.max_step_s=.1;
    a.local_error_limit_K=1e-5;
    for (const auto& schedule:invalid) {
        p.source_schedule=schedule; a.source_schedule=schedule;
        bool fixed=false,adaptive=false;
        try { (void)solve_transient_heat_3d(p,ic0); }
        catch (const std::invalid_argument&) { fixed=true; }
        try { (void)solve_adaptive_transient_heat_3d(a,ic0); }
        catch (const std::invalid_argument&) { adaptive=true; }
        TOXAL_REQUIRE(fixed && adaptive && calls==0);
    }
}

namespace {
TransientHeat3DProblem wall_pulse_box() {
    auto p=box(2,1,1);
    auto constant_flux=[](double q) {
        return HeatBoundary3D{HeatBoundaryKind::OutwardFlux,
            [q](double,double,double){return q;},0.};
    };
    p.spatial.boundary[0]=constant_flux(-4.);
    p.spatial.boundary[1]=constant_flux(4.);
    p.spatial.boundary[2]=constant_flux(2.); // 1 W on each cell, shares corners
    p.spatial.source_W_m3={3.,3.};
    p.source_schedule={{0.,0.},{.125,2.},{.25,0.}};
    p.outward_flux_schedule={{0.,0.},{.025,1.},{.075,0.},{.15,2.},{.225,0.}};
    p.steps=3;
    p.energy_limit_J=1e-11;
    return p;
}
} // namespace

TOXAL_TEST(fvm_transient_3d_wall_pulse_fixed_two_cell_mode_and_signed_ledger) {
    auto p=wall_pulse_box();
    constexpr std::array volume_seconds{0.,.15,.1},wall_seconds{.05,.1,.05};
    for (auto scheme:{HeatTimeScheme::BackwardEuler,HeatTimeScheme::CrankNicolson}) {
        p.scheme=scheme;
        const auto r=solve_transient_heat_3d(p,ic0);
        TOXAL_REQUIRE(r.state==HeatRunState::Complete && r.accepted.size()==3 && r.factor_builds==1);
        auto mean=300.,amplitude=0.;
        const auto theta=scheme==HeatTimeScheme::BackwardEuler?1.:.5;
        for (std::size_t j=0;j<r.accepted.size();++j) {
            // M_i=0.5 J/K, intercell conductance=2 W/K, hence decay=8/s.
            // Two signed wall totals [-3,+5] W excite mean and odd mode.
            const auto& e=r.accepted[j];
            const auto input=3.*volume_seconds[j],out=2.*wall_seconds[j];
            mean+=input-out;
            amplitude+= (8.*wall_seconds[j]-.8*amplitude)/(1.+theta*.8);
            TOXAL_REQUIRE_NEAR(e.source_J,input,1e-14);
            TOXAL_REQUIRE_NEAR(e.outward_J,out,1e-14);
            TOXAL_REQUIRE_NEAR(e.stored_J,input-out,1e-12);
            TOXAL_REQUIRE(e.max_cell_balance_defect_J<1e-12);
        }
        TOXAL_REQUIRE_NEAR(r.temperature_K[0],mean+amplitude,1e-12);
        TOXAL_REQUIRE_NEAR(r.temperature_K[1],mean-amplitude,1e-12);
    }
    p.outward_flux_schedule={{0.,1.}};
    const auto one=solve_transient_heat_3d(p,ic0);
    p.outward_flux_schedule.clear();
    const auto legacy=solve_transient_heat_3d(p,ic0);
    TOXAL_REQUIRE(one.temperature_K==legacy.temperature_K);
    for (std::size_t j=0;j<legacy.accepted.size();++j) {
        TOXAL_REQUIRE(one.accepted[j].outward_J==legacy.accepted[j].outward_J);
        TOXAL_REQUIRE(one.accepted[j].signed_balance_defect_J==legacy.accepted[j].signed_balance_defect_J);
    }
}

TOXAL_TEST(fvm_transient_3d_wall_pulse_adaptive_ends_trials_at_both_schedules) {
    const auto p=wall_pulse_box();
    AdaptiveTransientHeat3DProblem a;
    a.spatial=p.spatial; a.volumetric_capacity_J_m3_K=p.volumetric_capacity_J_m3_K;
    a.initial_temperature_K=p.initial_temperature_K;
    a.source_schedule=p.source_schedule; a.outward_flux_schedule=p.outward_flux_schedule;
    a.end_time_s=.3; a.initial_step_s=.09; a.min_step_s=1e-5; a.max_step_s=.09;
    a.local_error_limit_K=1e-6; a.energy_limit_J=p.energy_limit_J;
    a.scheme=HeatTimeScheme::CrankNicolson; a.reuse_step_operators=true;
    const auto r=solve_adaptive_transient_heat_3d(a,ic0);
    TOXAL_REQUIRE(r.state==AdaptiveHeatStop3D::Complete && r.time_s==a.end_time_s);
    std::size_t row=0,rejected=0;
    auto mean=300.,amplitude=0.;
    for (const auto& trial:r.attempts) {
        auto stop=a.end_time_s;
        const auto scale_at=[&](const auto& schedule) {
            auto scale=1.;
            for (const auto& entry:schedule) {
                if (entry.start_s>trial.start_time_s) { stop=std::min(stop,entry.start_s); break; }
                scale=entry.scale;
            }
            return scale;
        };
        const auto source=scale_at(a.source_schedule),wall=scale_at(a.outward_flux_schedule);
        TOXAL_REQUIRE(trial.start_time_s+trial.duration_s<=std::nextafter(stop,1.));
        if (trial.decision!=AdaptiveHeatDecision3D::Accepted) {
            TOXAL_REQUIRE(trial.decision==AdaptiveHeatDecision3D::TemperatureError);
            ++rejected; continue;
        }
        const auto dt=trial.duration_s/2;
        for (int i=0;i<2;++i) {
            TOXAL_REQUIRE(row<r.accepted_substeps.size());
            const auto& e=r.accepted_substeps[row++];
            TOXAL_REQUIRE_NEAR(e.source_J,3.*source*dt,1e-14);
            TOXAL_REQUIRE_NEAR(e.outward_J,2.*wall*dt,1e-14);
            TOXAL_REQUIRE(e.max_cell_balance_defect_J<1e-12);
            mean+=(3.*source-2.*wall)*dt;
            amplitude+=(8.*wall-8.*amplitude)*dt/(1.+4.*dt);
        }
    }
    TOXAL_REQUIRE(row==r.accepted_substeps.size() && rejected>0);
    TOXAL_REQUIRE_NEAR(mean,300.35,3e-12);
    TOXAL_REQUIRE_NEAR(r.temperature_K[0],mean+amplitude,3e-12);
    TOXAL_REQUIRE_NEAR(r.temperature_K[1],mean-amplitude,3e-12);
}

TOXAL_TEST(fvm_transient_3d_wall_pulse_does_not_modulate_convection) {
    auto p=box(1,1,1);
    p.spatial.boundary[0]={HeatBoundaryKind::OutwardFlux,[](double,double,double){return -2.;},0.};
    p.spatial.boundary[1]={HeatBoundaryKind::Convection,[](double,double,double){return 298.;},2.};
    p.outward_flux_schedule={{0.,0.},{.05,2.}};
    p.steps=1;
    p.scheme=HeatTimeScheme::CrankNicolson;
    p.energy_limit_J=1e-12;
    const auto r=solve_transient_heat_3d(p,ic0);
    // Unit area and half-cell/film resistances of 0.5 K/W give h_eff=1 W/K.
    // Mean inward prescribed heat=2 W and convective loss remains 2 W.
    TOXAL_REQUIRE(r.state==HeatRunState::Complete && r.accepted.size()==1);
    TOXAL_REQUIRE_NEAR(r.temperature_K.front(),300.,1e-13);
    TOXAL_REQUIRE_NEAR(r.accepted.front().outward_J,0.,1e-13);
    p.outward_flux_schedule={{.001,0.}};
    bool rejected=false;
    try { (void)solve_transient_heat_3d(p,ic0); }
    catch (const std::invalid_argument&) { rejected=true; }
    TOXAL_REQUIRE(rejected);
}

TOXAL_TEST(fvm_transient_3d_independent_wall_override_preserves_corner_balance) {
    auto p=wall_pulse_box();
    p.face_outward_flux_schedule[1]={{0.,1.},{.05,0.},{.17,3.},{.24,0.}};
    constexpr std::array volume_seconds{0.,.15,.1},shared_seconds{.05,.1,.05},
                         right_seconds{.05,.09,.12};
    for (const auto scheme:{HeatTimeScheme::BackwardEuler,HeatTimeScheme::CrankNicolson}) {
        p.scheme=scheme;
        const auto theta=scheme==HeatTimeScheme::BackwardEuler?1.:.5;
        const auto r=solve_transient_heat_3d(p,ic0);
        TOXAL_REQUIRE(r.state==HeatRunState::Complete && r.accepted.size()==3 && r.factor_builds==1);
        auto mean=300.,odd=0.;
        for (std::size_t i=0;i<r.accepted.size();++i) {
            const auto source=3.*volume_seconds[i];
            const auto outward=-2.*shared_seconds[i]+4.*right_seconds[i];
            mean+=source-outward;
            odd+=(4.*(shared_seconds[i]+right_seconds[i])-.8*odd)/(1.+.8*theta);
            TOXAL_REQUIRE_NEAR(r.accepted[i].source_J,source,2e-14);
            TOXAL_REQUIRE_NEAR(r.accepted[i].outward_J,outward,2e-14);
            TOXAL_REQUIRE_NEAR(r.accepted[i].stored_J,source-outward,1e-12);
            TOXAL_REQUIRE(r.accepted[i].max_cell_balance_defect_J<1e-12);
        }
        TOXAL_REQUIRE_NEAR(r.temperature_K[0],mean+odd,1e-12);
        TOXAL_REQUIRE_NEAR(r.temperature_K[1],mean-odd,1e-12);
    }
    // Explicit scale one overrides a pulsed shared schedule and uses the
    // stationary boundary evaluation even when the shared multiplier is zero.
    p.face_outward_flux_schedule[1]={{0.,1.}};
    const auto unit=solve_transient_heat_3d(p,ic0);
    TOXAL_REQUIRE_NEAR(unit.accepted.front().outward_J,.3,1e-14);
}

TOXAL_TEST(fvm_transient_3d_adaptive_independent_faces_align_events) {
    const auto fixed=wall_pulse_box();
    AdaptiveTransientHeat3DProblem a;
    a.spatial=fixed.spatial;
    a.volumetric_capacity_J_m3_K=fixed.volumetric_capacity_J_m3_K;
    a.initial_temperature_K=fixed.initial_temperature_K;
    a.source_schedule=fixed.source_schedule;
    a.outward_flux_schedule=fixed.outward_flux_schedule;
    a.face_outward_flux_schedule[1]={{0.,1.},{.05,0.},{.17,3.},{.24,0.}};
    a.end_time_s=.3; a.initial_step_s=.09; a.min_step_s=1e-5; a.max_step_s=.09;
    a.local_error_limit_K=1e-6; a.energy_limit_J=fixed.energy_limit_J;
    a.scheme=HeatTimeScheme::CrankNicolson; a.reuse_step_operators=true;
    const auto r=solve_adaptive_transient_heat_3d(a,ic0);
    TOXAL_REQUIRE(r.state==AdaptiveHeatStop3D::Complete && r.time_s==a.end_time_s);
    for (const auto* schedule:{&a.source_schedule,&a.outward_flux_schedule,&a.face_outward_flux_schedule[1]})
        for (std::size_t i=1;i<schedule->size();++i)
            TOXAL_REQUIRE(std::any_of(r.accepted_substeps.begin(),r.accepted_substeps.end(),
                [&](const auto& row){return row.time_s==(*schedule)[i].start_s;}));
    double net_out=0.;
    for (const auto& row:r.accepted_substeps) {
        net_out+=row.outward_J;
        TOXAL_REQUIRE(row.max_cell_balance_defect_J<1e-12);
    }
    TOXAL_REQUIRE_NEAR(net_out,.64,1e-13);
    TOXAL_REQUIRE_NEAR((r.temperature_K[0]+r.temperature_K[1])/2,300.11,1e-12);
}

TOXAL_TEST(fvm_transient_3d_wall_overrides_validate_wall_kind_before_sampling) {
    auto p=wall_pulse_box();
    std::size_t calls=0;
    p.spatial.boundary[0]={HeatBoundaryKind::Temperature,
                           [&](double,double,double){++calls;return 300.;},0.};
    p.face_outward_flux_schedule[0]={{0.,0.}};
    bool rejected=false;
    try { (void)solve_transient_heat_3d(p,ic0); }
    catch (const std::invalid_argument&) { rejected=true; }
    TOXAL_REQUIRE(rejected && calls==0);
    p.face_outward_flux_schedule[0].clear();
    p.face_outward_flux_schedule[1]={{0.,0.},{.25,-1.}};
    rejected=false;
    try { (void)solve_transient_heat_3d(p,ic0); }
    catch (const std::invalid_argument&) { rejected=true; }
    TOXAL_REQUIRE(rejected && calls==0);
}

TOXAL_TEST(fvm_transient_3d_adaptive_exact_lru_reuses_nonadjacent_steps) {
    auto p=adaptive_box(5,4,3);
    p.initial_step_s=p.max_step_s=1./32.;
    p.end_time_s=1./8.;
    p.local_error_limit_K=1e-6;
    p.energy_limit_J=1e-10;
    p.source_schedule={{0.,1.},{3./128.,.25},{9./128.,1.5}};
    p.scheme=HeatTimeScheme::CrankNicolson;
    p.spatial.source_W_m3.assign(p.initial_temperature_K.size(),2.);
    for (const bool use_mg:{false,true}) {
        p.spatial.geometric_multigrid=use_mg;
        const auto& options=use_mg?mg:ic0;
        p.reuse_step_operators=false;
        const auto raw=solve_adaptive_transient_heat_3d(p,options);
        TOXAL_REQUIRE(raw.state==AdaptiveHeatStop3D::Complete && raw.time_s==p.end_time_s);
        TOXAL_REQUIRE(raw.attempts.size()==5 && raw.accepted_substeps.size()==10);
        TOXAL_REQUIRE(raw.matrix_builds==10);
        constexpr std::array<std::size_t,5> expected{9,9,7,7,5};
        p.reuse_step_operators=true;
        for (std::size_t slots=1;slots<=expected.size();++slots) {
            p.step_operator_cache_slots=slots;
            const auto cached=solve_adaptive_transient_heat_3d(p,options);
            TOXAL_REQUIRE(cached.state==raw.state && cached.time_s==raw.time_s);
            TOXAL_REQUIRE(cached.temperature_K==raw.temperature_K);
            TOXAL_REQUIRE(cached.matrix_builds==expected[slots-1]);
            TOXAL_REQUIRE(cached.factor_builds==(use_mg?0:cached.matrix_builds));
            TOXAL_REQUIRE(cached.multigrid_hierarchy_builds==(use_mg?cached.matrix_builds:0));
            TOXAL_REQUIRE(cached.attempts.size()==raw.attempts.size());
            for (std::size_t i=0;i<raw.attempts.size();++i) {
                const auto& a=raw.attempts[i];
                const auto& b=cached.attempts[i];
                TOXAL_REQUIRE(a.start_time_s==b.start_time_s && a.duration_s==b.duration_s);
                TOXAL_REQUIRE(a.decision==b.decision && a.estimated_error_K==b.estimated_error_K);
            }
            TOXAL_REQUIRE(cached.accepted_substeps.size()==raw.accepted_substeps.size());
            for (std::size_t i=0;i<raw.accepted_substeps.size();++i) {
                const auto& a=raw.accepted_substeps[i];
                const auto& b=cached.accepted_substeps[i];
                TOXAL_REQUIRE(a.time_s==b.time_s && a.source_J==b.source_J && a.outward_J==b.outward_J);
                TOXAL_REQUIRE(a.stored_J==b.stored_J && a.signed_balance_defect_J==b.signed_balance_defect_J);
                TOXAL_REQUIRE(a.max_cell_balance_defect_J==b.max_cell_balance_defect_J && a.linear_iterations==b.linear_iterations);
            }
        }
    }
    for (const auto slots:{0U,6U}) {
        p.step_operator_cache_slots=slots;
        bool rejected=false;
        try { (void)solve_adaptive_transient_heat_3d(p,mg); }
        catch (const std::invalid_argument&) { rejected=true; }
        TOXAL_REQUIRE(rejected);
    }
}

TOXAL_TEST(fvm_transient_3d_adaptive_ledger_conserves_each_represented_interval) {
    const double switch_time=std::ldexp(1.,53);
    auto p=adaptive_box(1,1,1);
    p.initial_step_s=p.max_step_s=switch_time;
    p.end_time_s=switch_time+6.;
    p.source_schedule={{0.,0.},{switch_time,1.}};
    p.spatial.source_W_m3={10.};
    p.energy_limit_J=1e-10;
    for (const auto scheme:{HeatTimeScheme::BackwardEuler,HeatTimeScheme::CrankNicolson}) {
        p.scheme=scheme;
        const auto result=solve_adaptive_transient_heat_3d(p,ic0);
        TOXAL_REQUIRE(result.state==AdaptiveHeatStop3D::Complete);
        TOXAL_REQUIRE(result.time_s==p.end_time_s);
        TOXAL_REQUIRE(result.attempts.size()==2);
        TOXAL_REQUIRE(result.accepted_substeps.size()==4);
        TOXAL_REQUIRE(result.accepted_substeps[1].time_s==switch_time);
        TOXAL_REQUIRE(result.accepted_substeps[1].source_J==0.);
        TOXAL_REQUIRE(result.accepted_substeps[2].time_s==switch_time+4.);
        TOXAL_REQUIRE(result.accepted_substeps[3].time_s==switch_time+6.);
        double prior=switch_time;
        for (std::size_t i=2;i<4;++i) {
            const auto& step=result.accepted_substeps[i];
            TOXAL_REQUIRE_NEAR(step.source_J,10.*(step.time_s-prior),1e-10);
            TOXAL_REQUIRE_NEAR(step.stored_J,step.source_J,1e-10);
            TOXAL_REQUIRE_NEAR(step.signed_balance_defect_J,0.,1e-10);
            prior=step.time_s;
        }
        TOXAL_REQUIRE_NEAR(result.temperature_K[0],360.,1e-10);
    }
}

TOXAL_TEST(fvm_transient_3d_adaptive_weights_unequal_step_error_by_actual_durations) {
    const double switch_time=std::ldexp(1.,40);
    const double tick=std::ldexp(1.,-12);
    auto p=adaptive_box(1,1,1);
    p.initial_step_s=p.max_step_s=switch_time;
    p.end_time_s=switch_time+3.*tick;
    p.source_schedule={{0.,0.},{switch_time,1.}};
    p.spatial.source_W_m3={10.};
    p.spatial.conductivity_W_m_K={.5};
    p.spatial.boundary[0]={HeatBoundaryKind::Temperature,
        [](double,double,double){return 300.;},0.};
    p.local_error_limit_K=1.e-5;
    p.energy_limit_J=1e-10;

    const auto result=solve_adaptive_transient_heat_3d(p,ic0);
    TOXAL_REQUIRE(result.state==AdaptiveHeatStop3D::Complete);
    TOXAL_REQUIRE(result.attempts.size()==2);
    TOXAL_REQUIRE(result.accepted_substeps.size()==4);
    TOXAL_REQUIRE(result.attempts.back().estimated_error_K.has_value());
    // One cell and one conducting wall give T'=10-(T-300). The
    // represented refined intervals are 2 ticks and 1 tick; the
    // full interval is 3 ticks. Both BE updates are scalar equations.
    const auto full=30.*tick/(1.+3.*tick);
    const auto first=20.*tick/(1.+2.*tick);
    const auto fine=(first+10.*tick)/(1.+tick);
    TOXAL_REQUIRE_NEAR(result.temperature_K[0],300.+fine,1e-12);
    TOXAL_REQUIRE_NEAR(*result.attempts.back().estimated_error_K,(fine-full)/.8,1e-12);
}
