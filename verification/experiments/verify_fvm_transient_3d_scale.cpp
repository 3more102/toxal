#include "toxal/fvm/transient_heat_3d.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>

int main(int argc,char** argv) {
    using namespace toxal::fvm;
    const bool fingerprint_requested=argc==3 && std::string(argv[2])=="--fingerprint";
    if (argc!=2 && !fingerprint_requested)
        throw std::invalid_argument("Usage: verify_fvm_transient_3d_scale N [--fingerprint]");
    const auto n=static_cast<std::size_t>(std::stoull(argv[1]));
    if (n<8 || n>128) throw std::invalid_argument("Require N in [8,128].");
    constexpr double pi=std::numbers::pi_v<double>;
    const auto h=1/static_cast<double>(n);
    const auto dofs=n*n*n;
    TransientHeat3DProblem p;
    p.spatial.nx=p.spatial.ny=p.spatial.nz=n;
    p.spatial.width_m=p.spatial.height_m=p.spatial.depth_m=1;
    p.spatial.geometric_multigrid=true;
    p.spatial.conductivity_W_m_K.assign(dofs,1);
    p.volumetric_capacity_J_m3_K.assign(dofs,1);
    p.initial_temperature_K.resize(dofs);
    p.dt_s=.01;
    p.steps=8;
    p.scheme=HeatTimeScheme::CrankNicolson;
    p.energy_limit_J=1e-10;
    std::vector<double> cosine(n);
    for (std::size_t i=0;i<n;++i) cosine[i]=std::cos(pi*(static_cast<double>(i)+.5)*h);
    for (std::size_t i=0;i<dofs;++i)
        p.initial_temperature_K[i]=300+cosine[i%n]*cosine[(i/n)%n]*cosine[i/(n*n)];
    const toxal::linalg::SolverOptions control{5000,2e-12,1e-17,toxal::linalg::PreconditionerType::None};
    const auto begin=std::chrono::steady_clock::now();
    const auto r=solve_transient_heat_3d(p,control);
    const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
    if (r.state!=HeatRunState::Complete || r.accepted.size()!=p.steps ||
        r.multigrid_hierarchy_builds!=1 || r.factor_builds!=0)
        throw std::runtime_error("3D finite-volume transient failed to accept all steps with one hierarchy.");
    // Exact time-discrete amplification for the discrete insulating mode.
    const auto z=.5*p.dt_s*12*std::pow(std::sin(pi*h/2),2)/(h*h);
    const auto amp=std::pow((1-z)/(1+z),static_cast<double>(p.steps));
    double error=0,global=0,local=0;
    std::size_t iterations=0;
    for (std::size_t i=0;i<dofs;++i)
        error=std::max(error,std::abs(r.temperature_K[i]-(300+amp*(p.initial_temperature_K[i]-300))));
    for (const auto& e:r.accepted) {
        if (e.source_J!=0 || e.outward_J!=0) throw std::runtime_error("Insulated fixture produced wall heat.");
        global=std::max(global,std::abs(e.signed_balance_defect_J));
        local=std::max(local,e.max_cell_balance_defect_J);
        iterations+=e.linear_iterations;
    }
    if (error>1e-8 || global>1e-10 || local>1e-10)
        throw std::runtime_error("3D finite-volume discrete-mode or energy check failed.");
    std::cout<<std::setprecision(14)<<n<<','<<dofs<<','<<p.steps<<','<<elapsed<<','
             <<r.multigrid_hierarchy_builds<<','<<iterations<<','<<error<<','<<global<<','<<local;
    if (fingerprint_requested) {
        // Diagnostic fingerprint, not a portable golden reference: a paired run
        // on the same target can check all field and ledger floating-point bits.
        std::uint64_t fingerprint=14695981039346656037ULL;
        const auto mix=[&](double v) {
            fingerprint^=std::bit_cast<std::uint64_t>(v);
            fingerprint*=1099511628211ULL;
        };
        for (double t:r.temperature_K) mix(t);
        for (const auto& e:r.accepted) {
            mix(e.time_s); mix(e.source_J); mix(e.outward_J); mix(e.stored_J);
            mix(e.signed_balance_defect_J); mix(e.max_cell_balance_defect_J);
            fingerprint^=e.linear_iterations;
            fingerprint*=1099511628211ULL;
        }
        std::cout<<','<<std::hex<<fingerprint;
    }
    std::cout<<'\n';
}
