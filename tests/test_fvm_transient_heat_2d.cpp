#include "test_framework.hpp"
#include "toxal/fvm/transient_heat_2d.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>

namespace {
using namespace toxal::fvm;
using toxal::linalg::PreconditionerType;
const toxal::linalg::SolverOptions controls{1000,1e-13,1e-16,PreconditionerType::IncompleteCholesky0};
TransientHeat2DProblem box(std::size_t nx,std::size_t ny) {
    TransientHeat2DProblem p;
    p.spatial.nx=nx; p.spatial.ny=ny;
    p.spatial.width_m=p.spatial.height_m=1;
    p.spatial.conductivity_W_m_K.assign(nx*ny,1);
    p.volumetric_capacity_J_m3_K.assign(nx*ny,1);
    p.initial_temperature_K.assign(nx*ny,300);
    p.dt_s=0.1; p.steps=4;
    return p;
}
} // namespace

TOXAL_TEST(fvm_transient_insulated_storage_with_heterogeneous_capacity) {
    auto p=box(8,5);
    const auto n=p.spatial.nx*p.spatial.ny;
    p.spatial.source_W_m3.resize(n);
    long double total_capacity=0;
    for (std::size_t i=0;i<n;++i) {
        const auto capacity=2.0+static_cast<double>(i%3);
        p.volumetric_capacity_J_m3_K[i]=capacity;
        p.spatial.source_W_m3[i]=7*capacity;
        total_capacity+=capacity/static_cast<long double>(n);
    }
    p.energy_limit_J=1e-9;
    for (const auto method : {HeatTimeScheme::BackwardEuler,HeatTimeScheme::CrankNicolson}) {
        p.scheme=method;
        const auto r=solve_transient_heat_2d(p,controls);
        TOXAL_REQUIRE(r.state==HeatRunState::Complete);
        TOXAL_REQUIRE(r.accepted.size()==p.steps && r.factor_builds==1);
        for (auto t:r.temperature_K) TOXAL_REQUIRE_NEAR(t,302.8,2e-11);
        for (const auto& row:r.accepted) {
            TOXAL_REQUIRE_NEAR(row.source_J,7*p.dt_s*total_capacity,3e-15);
            TOXAL_REQUIRE_NEAR(row.stored_J,row.source_J,8e-12);
            TOXAL_REQUIRE_NEAR(row.outward_J,0,0);
            TOXAL_REQUIRE(row.max_cell_balance_defect_J<1e-11);
        }
    }
}

TOXAL_TEST(fvm_transient_exact_discrete_neumann_mode_has_expected_time_convergence) {
    constexpr double pi=std::numbers::pi_v<double>;
    auto p=box(16,4);
    const auto nx=p.spatial.nx,ny=p.spatial.ny;
    const auto h=1.0/static_cast<double>(nx);
    // Exact spatially discretized Neumann eigenvalue; isolate time error
    // from the separate heat discretization and arbitrary solver settings.
    const double lambda=4*std::pow(std::sin(pi*h/2),2)/(h*h);
    constexpr double end=0.2;
    std::vector<double> exact(p.initial_temperature_K.size());
    for (std::size_t j=0;j<ny;++j) for (std::size_t i=0;i<nx;++i) {
        const double mode=std::cos(pi*(static_cast<double>(i)+0.5)*h);
        p.initial_temperature_K[i+nx*j]=300+mode;
        exact[i+nx*j]=300+std::exp(-lambda*end)*mode;
    }
    p.energy_limit_J=1e-10;
    for (const auto method : {HeatTimeScheme::BackwardEuler,HeatTimeScheme::CrankNicolson}) {
        p.scheme=method;
        double previous=0;
        for (const std::size_t steps : {10u,20u,40u}) {
            p.steps=steps; p.dt_s=end/static_cast<double>(steps);
            const auto r=solve_transient_heat_2d(p,controls);
            TOXAL_REQUIRE(r.state==HeatRunState::Complete && r.accepted.size()==steps);
            TOXAL_REQUIRE(r.factor_builds==1);
            double error=0, balance=0;
            for (std::size_t i=0;i<exact.size();++i)
                error=std::max(error,std::abs(r.temperature_K[i]-exact[i]));
            for (const auto& row:r.accepted)
                balance=std::max(balance,std::abs(row.signed_balance_defect_J));
            if (previous>0) {
                const auto ratio=previous/error;
                if (method==HeatTimeScheme::BackwardEuler) TOXAL_REQUIRE(ratio>1.8 && ratio<2.15);
                else TOXAL_REQUIRE(ratio>3.8 && ratio<4.2);
            }
            previous=error;
            std::cout<<std::setprecision(12)<<"FVM_TIME method="<<static_cast<int>(method)
                     <<" steps="<<steps<<" error_K="<<error<<" balance_J="<<balance<<'\n';
        }
    }
}

TOXAL_TEST(fvm_transient_endpoint_film_energy_and_atomic_step_rejection) {
    auto p=box(1,1);
    p.spatial.boundary[1]={HeatBoundaryKind::Convection,[](double,double){return 290.;},2};
    p.scheme=HeatTimeScheme::CrankNicolson;
    p.steps=1;
    // k=1, depth=1, half-width=.5, h=2: G=1 W/K, mass=1 J/K.
    const auto r=solve_transient_heat_2d(p,controls);
    TOXAL_REQUIRE(r.state==HeatRunState::Complete);
    const auto expected=290+(1-.05)/(1+.05)*10;
    TOXAL_REQUIRE_NEAR(r.temperature_K.front(),expected,1e-12);
    TOXAL_REQUIRE_NEAR(r.accepted[0].outward_J,0.1*(10+expected-290)/2,1e-13);
    TOXAL_REQUIRE_NEAR(r.accepted[0].outward_J,-r.accepted[0].stored_J,1e-13);

    p=box(1,1);
    p.spatial.source_W_m3={1};
    p.steps=1; p.energy_limit_J=1e-18;
    const auto rejected=solve_transient_heat_2d(p,controls);
    TOXAL_REQUIRE(rejected.state==HeatRunState::EnergyLimit);
    TOXAL_REQUIRE(rejected.accepted.empty() && rejected.rejected_energy.has_value());
    TOXAL_REQUIRE(rejected.temperature_K==p.initial_temperature_K);

    p=box(6,6);
    p.spatial.boundary[0]={HeatBoundaryKind::Temperature,[](double,double){return 310.0;},0};
    auto capped=controls;
    capped.max_iterations=1;
    capped.preconditioner=PreconditionerType::None;
    const auto unfinished=solve_transient_heat_2d(p,capped);
    TOXAL_REQUIRE(unfinished.state==HeatRunState::LinearNonconvergence);
    TOXAL_REQUIRE(unfinished.accepted.empty() && !unfinished.rejected_energy.has_value());
    TOXAL_REQUIRE(unfinished.temperature_K==p.initial_temperature_K);

    p.volumetric_capacity_J_m3_K[0]=0;
    bool threw=false;
    try { (void)solve_transient_heat_2d(p); } catch (const std::invalid_argument&) { threw=true; }
    TOXAL_REQUIRE(threw);
}

TOXAL_TEST(fvm_transient_multigrid_reuses_hierarchy_and_rejects_incomplete_increment) {
    auto p=box(29,13);
    p.spatial.geometric_multigrid=true;
    p.scheme=HeatTimeScheme::CrankNicolson;
    const auto nx=p.spatial.nx;
    const auto mode=[nx](std::size_t i) {
        return std::cos(std::numbers::pi_v<double>*(.5+static_cast<double>(i%nx))/static_cast<double>(nx));
    };
    for (std::size_t i=0;i<p.initial_temperature_K.size();++i)
        p.initial_temperature_K[i]+=mode(i);
    auto mg=controls;
    mg.preconditioner=PreconditionerType::None;
    p.energy_limit_J=1e-10;
    const auto r=solve_transient_heat_2d(p,mg);
    TOXAL_REQUIRE(r.state==HeatRunState::Complete && r.accepted.size()==p.steps);
    TOXAL_REQUIRE(r.factor_builds==0 && r.multigrid_hierarchy_builds==1);
    const auto a=2*p.dt_s*static_cast<double>(nx*nx)*
        std::pow(std::sin(std::numbers::pi_v<double>/(2*static_cast<double>(nx))),2);
    const auto expected_amplitude=std::pow((1-a)/(1+a),static_cast<double>(p.steps));
    for (std::size_t i=0;i<r.temperature_K.size();++i)
        TOXAL_REQUIRE_NEAR(r.temperature_K[i],300+expected_amplitude*mode(i),1e-11);
    for (const auto& e:r.accepted) {
        TOXAL_REQUIRE_NEAR(e.signed_balance_defect_J,0,1e-13);
        TOXAL_REQUIRE(e.max_cell_balance_defect_J<1e-13);
    }
    mg.max_iterations=1;
    const auto failed=solve_transient_heat_2d(p,mg);
    TOXAL_REQUIRE(failed.state==HeatRunState::LinearNonconvergence);
    TOXAL_REQUIRE(failed.accepted.empty() && failed.temperature_K==p.initial_temperature_K);
}
