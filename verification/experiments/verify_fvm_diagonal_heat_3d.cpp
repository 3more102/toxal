#include "toxal/fvm/transient_heat_3d.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>

int main(int argc,char** argv) {
    using namespace toxal::fvm;
    if (argc!=2) throw std::invalid_argument("Usage: verify_fvm_diagonal_heat_3d N");
    const auto n=static_cast<std::size_t>(std::stoull(argv[1]));
    if (n<8 || n>128) throw std::invalid_argument("Require N in [8,128].");
    constexpr auto pi=std::numbers::pi_v<double>;
    constexpr std::array<double,3> conductivity{.4,1.7,5.3}, length{.7,1.1,1.4};
    constexpr double heat_capacity=2.3, final_time=.025;
    const auto nd=static_cast<double>(n);
    const auto cells=n*n*n;
    TransientHeat3DProblem p;
    auto& s=p.spatial;
    s.nx=s.ny=s.nz=n;
    s.width_m=length[0]; s.height_m=length[1]; s.depth_m=length[2];
    s.geometric_multigrid=true;
    p.volumetric_capacity_J_m3_K.assign(cells,heat_capacity);
    p.initial_temperature_K.resize(cells);
    p.steps=8;
    p.dt_s=final_time/static_cast<double>(p.steps);
    p.scheme=HeatTimeScheme::CrankNicolson;
    p.energy_limit_J=1e-10;
    double continuum_lambda=0,discrete_lambda=0;
    for (std::size_t d=0;d<3;++d) {
        s.diagonal_conductivity_W_m_K[d].assign(cells,conductivity[d]);
        const auto diffusivity=conductivity[d]/heat_capacity;
        continuum_lambda+=diffusivity*std::pow(pi/length[d],2);
        discrete_lambda+=4*diffusivity*std::pow(nd/length[d]*std::sin(pi/(2*nd)),2);
    }
    std::vector<double> mode(n);
    for (std::size_t i=0;i<n;++i) mode[i]=std::cos(pi*(static_cast<double>(i)+.5)/nd);
    for (std::size_t c=0;c<cells;++c)
        p.initial_temperature_K[c]=300+mode[c%n]*mode[c/n%n]*mode[c/(n*n)];
    const toxal::linalg::SolverOptions options{5000,2e-12,1e-17,toxal::linalg::PreconditionerType::None};
    const auto start=std::chrono::steady_clock::now();
    const auto r=solve_transient_heat_3d(p,options);
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    if (r.state!=HeatRunState::Complete || r.accepted.size()!=p.steps ||
        r.multigrid_hierarchy_builds!=1)
        throw std::runtime_error("Failed to accept all diagonal heat steps with one hierarchy.");
    const auto amplification=[&](double lambda) {
        const auto z=.5*p.dt_s*lambda;
        return std::pow((1-z)/(1+z),static_cast<double>(p.steps));
    };
    const auto semidiscrete=amplification(discrete_lambda), space_exact=amplification(continuum_lambda);
    double exact_discrete=0, spatial_error=0, global=0, local=0;
    std::size_t iterations=0;
    for (std::size_t c=0;c<cells;++c) {
        const auto u=p.initial_temperature_K[c]-300;
        exact_discrete=std::max(exact_discrete,std::abs(r.temperature_K[c]-(300+semidiscrete*u)));
        spatial_error=std::max(spatial_error,std::abs(r.temperature_K[c]-(300+space_exact*u)));
    }
    for (const auto& e:r.accepted) {
        if (e.outward_J!=0 || e.source_J!=0)
            throw std::runtime_error("Insulated, source-free fixture has extraneous heat.");
        global=std::max(global,std::abs(e.signed_balance_defect_J));
        local=std::max(local,e.max_cell_balance_defect_J);
        iterations+=e.linear_iterations;
    }
    if (exact_discrete>1e-8 || global>1e-10 || local>1e-10)
        throw std::runtime_error("Diagonal conductivity exact-mode/energy verification failed.");
    // Compare to continuum eigenvalue with the same time discretization to
    // isolate spatial error in the grid convergence study.
    std::cout<<std::setprecision(14)<<n<<','<<cells<<','<<seconds<<','<<iterations<<','
             <<exact_discrete<<','<<spatial_error<<','<<global<<','<<local<<'\n';
}
