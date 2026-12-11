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
    if (argc!=2) throw std::invalid_argument("Usage: verify_fvm_pulse_heat_3d N");
    const auto n=static_cast<std::size_t>(std::stoull(argv[1]));
    if (n<8 || n>128) throw std::invalid_argument("Require N in [8,128].");
    const auto nd=static_cast<double>(n);
    constexpr double pi=std::numbers::pi_v<double>;
    constexpr double dt=.01;
    constexpr std::array on{.004,.033},off{.024,.047},scale{20.,10.};
    constexpr std::size_t steps=8;
    const auto cells=n*n*n;
    TransientHeat3DProblem p;
    p.spatial.nx=p.spatial.ny=p.spatial.nz=n;
    p.spatial.width_m=p.spatial.height_m=p.spatial.depth_m=1.;
    p.spatial.conductivity_W_m_K.assign(cells,1.);
    p.spatial.source_W_m3.resize(cells);
    p.spatial.geometric_multigrid=true;
    p.volumetric_capacity_J_m3_K.assign(cells,1.);
    p.initial_temperature_K.assign(cells,300.);
    p.dt_s=dt; p.steps=steps;
    p.scheme=HeatTimeScheme::CrankNicolson;
    p.energy_limit_J=1e-10;
    p.source_schedule={{0.,0.},{on[0],scale[0]},{off[0],0.},{on[1],scale[1]},{off[1],0.}};
    std::vector<double> mode(n);
    for (std::size_t i=0;i<n;++i) mode[i]=std::cos(pi*(static_cast<double>(i)+.5)/nd);
    for (std::size_t c=0;c<cells;++c)
        p.spatial.source_W_m3[c]=2.+mode[c%n];
    const toxal::linalg::SolverOptions controls{4000,2e-12,1e-17,toxal::linalg::PreconditionerType::None};
    const auto start=std::chrono::steady_clock::now();
    const auto r=solve_transient_heat_3d(p,controls);
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    if (r.state!=HeatRunState::Complete || r.accepted.size()!=steps || r.multigrid_hierarchy_builds!=1)
        throw std::runtime_error("Schedule did not complete with one spatial hierarchy.");
    const auto lambda=4*std::pow(nd*std::sin(pi/(2*nd)),2);
    const auto alpha=(1-dt*lambda/2)/(1+dt*lambda/2);
    double mean=0.,amplitude=0.,global=0.,local=0.,source_error=0.;
    std::size_t iterations=0;
    for (std::size_t s=0;s<steps;++s) {
        const auto a=static_cast<double>(s)*dt,b=static_cast<double>(s+1)*dt;
        double exposure=0.;
        for (std::size_t q=0;q<on.size();++q)
            exposure+=scale[q]*std::max(0.,std::min(b,off[q])-std::max(a,on[q]));
        mean+=2*exposure;
        amplitude=alpha*amplitude+exposure/(1+dt*lambda/2);
        const auto& e=r.accepted[s];
        if (e.outward_J!=0.) throw std::runtime_error("Insulated cell has wall heat.");
        source_error=std::max(source_error,std::abs(2*exposure-e.source_J));
        global=std::max(global,std::abs(e.signed_balance_defect_J));
        local=std::max(local,e.max_cell_balance_defect_J);
        iterations+=e.linear_iterations;
    }
    double error=0.;
    for (std::size_t c=0;c<cells;++c)
        error=std::max(error,std::abs(r.temperature_K[c]-(300.+mean+amplitude*mode[c%n])));
    if (std::abs(mean-1.08)>1e-14 || error>1e-8 || global>1e-10 || local>1e-10 || source_error>1e-13)
        throw std::runtime_error("Pulse injection, independent mode or conservation check failed.");
    std::cout<<std::setprecision(14)<<n<<','<<cells<<','<<steps<<','<<seconds<<','
             <<iterations<<','<<mean<<','<<error<<','<<global<<','<<local<<','<<source_error<<'\n';
}
