#include "toxal/fvm/transient_heat_2d.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>

int main(int argc,char** argv) {
    using namespace toxal::fvm;
    if (argc<2 || argc>3) throw std::invalid_argument("Usage: verify_fvm_transient_scale N [mg]");
    const bool mg=argc==3 && std::string(argv[2])=="mg";
    if (argc==3 && !mg) throw std::invalid_argument("Unknown preconditioner.");
    const auto n=static_cast<std::size_t>(std::stoull(argv[1]));
    if (n<32 || n>1024) throw std::invalid_argument("Require N in [32,1024].");
    constexpr double pi=std::numbers::pi_v<double>;
    TransientHeat2DProblem p;
    p.spatial.geometric_multigrid=mg;
    p.spatial.nx=p.spatial.ny=n;
    p.spatial.width_m=p.spatial.height_m=1;
    p.spatial.conductivity_W_m_K.assign(n*n,1);
    p.volumetric_capacity_J_m3_K.assign(n*n,1);
    p.initial_temperature_K.resize(n*n);
    const auto h=1.0/static_cast<double>(n);
    for (std::size_t i=0;i<n*n;++i)
        p.initial_temperature_K[i]=300+std::cos(pi*(static_cast<double>(i%n)+0.5)*h);
    p.dt_s=0.01; p.steps=8; p.scheme=HeatTimeScheme::CrankNicolson;
    p.energy_limit_J=1e-10;
    const toxal::linalg::SolverOptions opt{4000,2e-12,1e-17,
        mg ? toxal::linalg::PreconditionerType::None : toxal::linalg::PreconditionerType::IncompleteCholesky0};
    const auto start=std::chrono::steady_clock::now();
    const auto r=solve_transient_heat_2d(p,opt);
    const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    const bool one_setup=mg ? (r.multigrid_hierarchy_builds==1 && r.factor_builds==0)
                            : (r.factor_builds==1 && r.multigrid_hierarchy_builds==0);
    if (r.state!=HeatRunState::Complete || r.accepted.size()!=p.steps || !one_setup)
        throw std::runtime_error("Transient FVM benchmark did not accept all steps with one factor.");
    const auto z=0.5*p.dt_s*4*std::pow(std::sin(pi*h/2),2)/(h*h);
    const auto amplification=std::pow((1-z)/(1+z),static_cast<double>(p.steps));
    double max_error=0,global=0,local=0;
    std::size_t iterations=0;
    for (std::size_t i=0;i<n*n;++i)
        max_error=std::max(max_error,std::abs(r.temperature_K[i]-
            (300+amplification*(p.initial_temperature_K[i]-300))));
    for (const auto& e:r.accepted) {
        if (e.source_J!=0 || e.outward_J!=0) throw std::runtime_error("Insulated heat audit failed.");
        global=std::max(global,std::abs(e.signed_balance_defect_J));
        local=std::max(local,e.max_cell_balance_defect_J);
        iterations+=e.linear_iterations;
    }
    if (max_error>1e-8 || global>1e-10 || local>1e-10)
        throw std::runtime_error("Discrete manufactured mode or balance rejected.");
    std::cout<<std::setprecision(14)<<n<<','<<n*n<<','<<p.steps<<','<<elapsed<<','
             <<r.factor_builds<<','<<iterations<<','<<max_error<<','<<global<<','<<local<<'\n';
}
