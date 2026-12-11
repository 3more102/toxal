#include "toxal/fvm/steady_heat_2d.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc,char** argv) {
    using namespace toxal::fvm;
    if (argc<2 || argc>3) throw std::invalid_argument("Usage: verify_fvm_heat_scale EVEN_N [mg]");
    const bool mg=argc==3 && std::string(argv[2])=="mg";
    if (argc==3 && !mg) throw std::invalid_argument("Unknown preconditioner.");
    const auto n=static_cast<std::size_t>(std::stoull(argv[1]));
    if (n<16 || n>1536 || n%2!=0) throw std::invalid_argument("Require an even grid size in [16,1536].");
    SteadyHeat2DProblem p;
    p.geometric_multigrid=mg;
    p.nx=p.ny=n;
    p.width_m=p.height_m=p.depth_m=1;
    p.conductivity_W_m_K.resize(n*n);
    for (std::size_t c=0;c<n*n;++c) p.conductivity_W_m_K[c]=c%n < n/2 ? 1 : 10;
    p.boundary[0]={HeatBoundaryKind::Temperature,[](double,double){return 310.0;},0};
    p.boundary[1]={HeatBoundaryKind::Convection,[](double,double){return 290.0;},4};
    const toxal::linalg::SolverOptions controls{5000,2e-13,1e-15,
        mg ? toxal::linalg::PreconditionerType::None : toxal::linalg::PreconditionerType::IncompleteCholesky0};
    const auto start=std::chrono::steady_clock::now();
    const auto r=solve_steady_heat_2d(p,controls);
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    if (!r.linear_solver.converged) throw std::runtime_error(r.linear_solver.message);
    constexpr double q=(310.0-290.0)/(0.5+0.5/10+1.0/4);
    const double step=1.0/static_cast<double>(n);
    double max_kelvin=0,max_flux_density=0;
    for (std::size_t j=0;j<n;++j) {
        for (std::size_t i=0;i<n;++i) {
            const auto x=(static_cast<double>(i)+0.5)*step;
            const auto exact=310-q*(std::min(x,0.5)+std::max(x-0.5,0.0)/10);
            max_kelvin=std::max(max_kelvin,std::abs(r.linear_solver.solution[i+n*j]-exact));
        }
        for (std::size_t i=0;i<=n;++i)
            max_flux_density=std::max(max_flux_density,
                std::abs(r.x_face_heat_W[i+(n+1)*j]/step-q));
    }
    if (max_kelvin>3e-7 || max_flux_density>5e-5 ||
        std::abs(r.outward_heat_W)>1e-6 || r.max_cell_balance_defect_W>1e-8)
        throw std::runtime_error("Layered-film temperature or flux check failed.");
    std::cout<<std::setprecision(14)<<n<<','<<n*n<<','<<seconds<<','<<r.linear_solver.iterations<<','
             <<max_kelvin<<','<<max_flux_density<<','<<r.outward_heat_W<<','
             <<r.max_cell_balance_defect_W<<','<<r.linear_solver.residual_norm<<'\n';
}
