#include "toxal/fvm/steady_heat_3d.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc,char** argv) {
    using namespace toxal::fvm;
    if (argc<2 || argc>3) throw std::invalid_argument("Usage: verify_fvm_heat_3d_scale EVEN_N [mg]");
    const bool mg=argc==3 && std::string(argv[2])=="mg";
    if (argc==3 && !mg) throw std::invalid_argument("Unknown preconditioner.");
    const auto n=static_cast<std::size_t>(std::stoull(argv[1]));
    if (n<8 || n>128 || n%2) throw std::invalid_argument("Require even N in [8,128].");
    SteadyHeat3DProblem p;
    p.nx=p.ny=p.nz=n;
    p.geometric_multigrid=mg;
    p.width_m=p.height_m=p.depth_m=1;
    const auto plane=n*n;
    p.conductivity_W_m_K.resize(plane*n);
    for (std::size_t i=0;i<plane*n;++i)
        p.conductivity_W_m_K[i]=i/plane<n/2?1:10;
    p.boundary[4]={HeatBoundaryKind::Temperature,[](double,double,double){return 310.;},0};
    p.boundary[5]={HeatBoundaryKind::Convection,[](double,double,double){return 290.;},4};
    const toxal::linalg::SolverOptions controls{5000,2e-13,1e-15,
        mg ? toxal::linalg::PreconditionerType::None : toxal::linalg::PreconditionerType::IncompleteCholesky0};
    const auto start=std::chrono::steady_clock::now();
    const auto r=solve_steady_heat_3d(p,controls);
    const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    if (!r.linear_solver.converged) throw std::runtime_error(r.linear_solver.message);
    const double dz=1./static_cast<double>(n), inv_face_area=static_cast<double>(plane);
    constexpr double density=20/(.5+.5/10+.25);
    double error=0,flux_error=0;
    for (std::size_t i=0;i<plane*n;++i) {
        const auto z=(static_cast<double>(i/plane)+.5)*dz;
        const auto exact=310-density*(std::min(z,.5)+std::max(z-.5,0.)/10);
        error=std::max(error,std::abs(r.linear_solver.solution[i]-exact));
    }
    for (const auto heat:r.z_face_heat_W) flux_error=std::max(flux_error,std::abs(heat*inv_face_area-density));
    for (const auto heat:r.x_face_heat_W) flux_error=std::max(flux_error,std::abs(heat*inv_face_area));
    for (const auto heat:r.y_face_heat_W) flux_error=std::max(flux_error,std::abs(heat*inv_face_area));
    if (error>3e-7 || flux_error>5e-5 || std::abs(r.outward_heat_W)>1e-7 ||
        r.max_cell_balance_defect_W>1e-8)
        throw std::runtime_error("3D analytical temperature, flux or heat balance gate failed.");
    std::cout<<std::setprecision(14)<<n<<','<<plane*n<<','<<elapsed<<','
             <<r.linear_solver.iterations<<','<<error<<','<<flux_error<<','
             <<r.outward_heat_W<<','<<r.max_cell_balance_defect_W<<','<<r.linear_solver.residual_norm<<'\n';
}
