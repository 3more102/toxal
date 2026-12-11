#include "toxal/fvm/transient_heat_3d.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>

int main(int argc,char** argv) {
    using namespace toxal::fvm;
    const bool reuse=argc==4 && std::string(argv[3])=="--reuse";
    if (argc!=3 && !reuse)
        throw std::invalid_argument("Usage: verify_fvm_adaptive_3d N tolerance_K|fixed:substeps [--reuse]");
    const auto n=static_cast<std::size_t>(std::stoull(argv[1]));
    if (n<8 || n>128) throw std::invalid_argument("Require N in [8,128].");
    const std::string control=argv[2];
    const bool fixed=control.starts_with("fixed:");
    constexpr double pi=std::numbers::pi_v<double>;
    constexpr double horizon=.087;
    const auto h=1/static_cast<double>(n);
    const auto eigen=[&](double mode){return 4*std::pow(std::sin(mode*pi*h/2)/h,2);};
    const auto low=eigen(1);
    const auto high=eigen(5)+eigen(3)+eigen(2);
    const auto cosine=[&](std::size_t i,double order){return std::cos(order*pi*h*(static_cast<double>(i)+.5));};
    const auto dofs=n*n*n;
    AdaptiveTransientHeat3DProblem p;
    p.spatial.nx=p.spatial.ny=p.spatial.nz=n;
    p.spatial.width_m=p.spatial.height_m=p.spatial.depth_m=1;
    p.spatial.geometric_multigrid=true;
    p.spatial.conductivity_W_m_K.assign(dofs,1);
    p.volumetric_capacity_J_m3_K.assign(dofs,1);
    p.initial_temperature_K.resize(dofs);
    auto modes=[&](std::size_t i){
        const auto x=i%n,y=(i/n)%n,z=i/(n*n);
        return std::pair{cosine(x,1),.5*cosine(x,5)*cosine(y,3)*cosine(z,2)};
    };
    for (std::size_t i=0;i<dofs;++i) {
        const auto [slow,fast]=modes(i);
        p.initial_temperature_K[i]=300+slow+fast;
    }
    p.scheme=HeatTimeScheme::CrankNicolson;
    p.end_time_s=horizon;
    p.initial_step_s=.025;
    p.max_step_s=.04;
    p.min_step_s=1e-7;
    p.energy_limit_J=1e-10;
    p.local_error_limit_K=fixed?0.:std::stod(control);
    p.reuse_step_operators=reuse;
    if (fixed && reuse) throw std::invalid_argument("--reuse selects adaptive caching only.");
    const toxal::linalg::SolverOptions opt{3000,2e-12,1e-17,toxal::linalg::PreconditionerType::None};

    const auto t0=std::chrono::steady_clock::now();
    std::vector<double> temperature;
    std::vector<HeatStepEnergy3D> ledger;
    std::size_t attempts=0,rejected=0,setups=0;
    double dt_min=std::numeric_limits<double>::infinity(),dt_max=0;
    long double low_amp=1,high_amp=1;
    const auto cn_pair=[](double dt,double lambda) {
        const auto x=dt*lambda/2;
        const auto gain=(1-x)/(1+x);
        return static_cast<long double>(gain);
    };
    if (fixed) {
        const auto count=static_cast<std::size_t>(std::stoull(control.substr(6)));
        if (!count) throw std::invalid_argument("Fixed substep count must be positive.");
        const auto dt=horizon/static_cast<double>(count);
        const TransientHeat3DProblem q{std::move(p.spatial),std::move(p.volumetric_capacity_J_m3_K),
            std::move(p.initial_temperature_K),dt,count,p.scheme,p.energy_limit_J};
        auto r=solve_transient_heat_3d(q,opt);
        if (r.state!=HeatRunState::Complete || r.accepted.size()!=count)
            throw std::runtime_error("Fixed benchmark not complete.");
        temperature=std::move(r.temperature_K); ledger=std::move(r.accepted);
        setups=r.multigrid_hierarchy_builds;
        dt_min=dt_max=dt;
        low_amp=std::pow(cn_pair(dt,low),count);
        high_amp=std::pow(cn_pair(dt,high),count);
    } else {
        auto r=solve_adaptive_transient_heat_3d(p,opt);
        if (r.state!=AdaptiveHeatStop3D::Complete || r.time_s!=horizon)
            throw std::runtime_error("Adaptive benchmark not complete.");
        attempts=r.attempts.size();
        for (const auto& a:r.attempts) {
            if (a.decision!=AdaptiveHeatDecision3D::Accepted) {
                ++rejected;
                continue;
            }
            if (!a.estimated_error_K || *a.estimated_error_K>p.local_error_limit_K)
                throw std::runtime_error("Accepted a step above the stated local tolerance.");
            const auto dt=a.duration_s/2;
            dt_min=std::min(dt_min,dt); dt_max=std::max(dt_max,dt);
            const auto gl=cn_pair(dt,low),gh=cn_pair(dt,high);
            low_amp*=gl*gl; high_amp*=gh*gh;
        }
        temperature=std::move(r.temperature_K); ledger=std::move(r.accepted_substeps);
        setups=r.multigrid_hierarchy_builds;
    }
    const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    const auto low_exact=std::exp(-low*horizon),high_exact=std::exp(-high*horizon);
    double discrete_error=0,semidiscrete_error=0,global=0,local=0;
    std::size_t accepted_iterations=0;
    for (std::size_t i=0;i<dofs;++i) {
        const auto [a,b]=modes(i);
        discrete_error=std::max(discrete_error,std::abs(temperature[i]-static_cast<double>(300+low_amp*a+high_amp*b)));
        semidiscrete_error=std::max(semidiscrete_error,std::abs(temperature[i]-(300+low_exact*a+high_exact*b)));
    }
    for (const auto& e:ledger) {
        if (e.source_J!=0 || e.outward_J!=0) throw std::runtime_error("Insulated fixture exchanges heat.");
        global=std::max(global,std::abs(e.signed_balance_defect_J));
        local=std::max(local,e.max_cell_balance_defect_J);
        accepted_iterations+=e.linear_iterations;
    }
    if (discrete_error>1e-8 || global>1e-10 || local>1e-10 || ledger.empty())
        throw std::runtime_error("Two-mode numerical or conservation validation failed.");
    std::cout<<std::setprecision(13)<<n<<','<<dofs<<','<<control<<','<<elapsed<<','<<attempts<<','
             <<rejected<<','<<ledger.size()<<','<<setups<<','<<accepted_iterations<<','<<dt_min<<','<<dt_max
             <<','<<discrete_error<<','<<semidiscrete_error<<','<<global<<','<<local<<'\n';
}
