#include "toxal/fvm/transient_heat_3d.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <string_view>
#include <vector>

int main(int argc,char** argv) {
    using namespace toxal::fvm;
    const auto n=argc>=2?std::strtoul(argv[1],nullptr,10):32UL;
    const bool independent=argc==3 && std::string_view(argv[2])=="--independent";
    if (argc>3 || (argc==3 && !independent)) return 2;
    if (n<2 || n>192) return 2;
    const auto cells=n*n*n;
    const auto nd=static_cast<long double>(n);
    TransientHeat3DProblem p;
    p.spatial.nx=p.spatial.ny=p.spatial.nz=n;
    p.spatial.width_m=p.spatial.height_m=p.spatial.depth_m=1.;
    p.spatial.conductivity_W_m_K.assign(cells,1.);
    p.spatial.source_W_m3.assign(cells,3.);
    p.initial_temperature_K.assign(cells,300.);
    p.volumetric_capacity_J_m3_K.assign(cells,1.);
    p.spatial.boundary[0]={HeatBoundaryKind::OutwardFlux,[](double,double,double){return -4.;},0.};
    p.spatial.boundary[1]={HeatBoundaryKind::OutwardFlux,[](double,double,double){return 2.;},0.};
    p.steps=8;
    p.dt_s=1./32.;
    p.scheme=HeatTimeScheme::CrankNicolson;
    p.energy_limit_J=1e-11;
    p.outward_flux_schedule={{0.,0.},{1./128.,2.},{5./128.,0.},{9./128.,1.},{19./128.,0.}};
    p.source_schedule={{0.,.5},{3./128.,2.},{15./128.,0.}};
    if (independent)
        p.face_outward_flux_schedule[1]={{0.,1.},{5./128.,0.},{10./128.,2.},{17./128.,0.}};
    const toxal::linalg::SolverOptions options{
        5000,2e-13,1e-17,toxal::linalg::PreconditionerType::IncompleteCholesky0};
    const auto start=std::chrono::steady_clock::now();
    const auto r=solve_transient_heat_3d(p,options);
    const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    if (r.state!=HeatRunState::Complete || r.accepted.size()!=8 || r.factor_builds!=1)
        return 3;

    // Exact interval durations in units of 1/128 s; independent of schedule helper.
    constexpr std::array<long double,8> volume_weight{3.5L,8,8,6,0,0,0,0};
    constexpr std::array<long double,8> wall_weight{6,2,3,4,3,0,0,0};
    constexpr std::array<long double,8> right_weight{4,1,4,8,2,0,0,0};
    std::vector<long double> mode(n),exact(n,300.);
    std::size_t iterations=0;
    double global=0,local=0;
    long double source=0,outward=0,storage=0;
    for (std::size_t step=0;step<p.steps;++step) {
        const auto volume_dt=volume_weight[step]/128.,wall_dt=wall_weight[step]/128.;
        const auto right_dt=independent?right_weight[step]/128.:wall_dt;
        const auto& e=r.accepted[step];
        if (std::abs(e.source_J-3*volume_dt)>2e-13L || std::abs(e.outward_J+4*wall_dt-2*right_dt)>2e-13L)
            return 4;
        source+=e.source_J; outward+=e.outward_J; storage+=e.stored_J;
        global=std::max(global,std::abs(e.signed_balance_defect_J));
        local=std::max(local,e.max_cell_balance_defect_J);
        iterations+=e.linear_iterations;
        const auto pi=std::numbers::pi_v<long double>;
        mode[0]+=3*volume_dt+4*wall_dt-2*right_dt;
        for (std::size_t m=1;m<n;++m) {
            const auto w=m*pi/nd;
            const auto lambda=4*nd*nd*std::pow(std::sin(w/2),2);
            const auto load=independent
                ? 8*std::cos(w/2)*wall_dt-4*std::cos(w*(nd-.5L))*right_dt
                : (8*std::cos(w/2)-4*std::cos(w*(nd-.5L)))*wall_dt;
            mode[m]=(mode[m]*(1-lambda*p.dt_s/2)+load)/(1+lambda*p.dt_s/2);
        }
    }
    for (std::size_t i=0;i<n;++i)
        for (std::size_t m=0;m<n;++m)
            exact[i]+=mode[m]*std::cos(m*std::numbers::pi_v<long double>*(i+.5L)/nd);
    long double error=0;
    for (std::size_t c=0;c<cells;++c)
        error=std::max(error,std::abs(r.temperature_K[c]-exact[c%n]));
    std::cout<<std::setprecision(16)<<n<<','<<cells<<','<<p.steps<<','<<elapsed<<','
             <<iterations<<','<<source<<','<<outward<<','<<storage<<','<<error<<','<<global<<','<<local<<'\n';
    return error<2e-9L && global<1e-11 && local<1e-11 ? 0:5;
}
