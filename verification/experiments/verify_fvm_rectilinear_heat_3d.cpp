#include "toxal/fvm/steady_heat_3d.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>

int main(int argc,char** argv) {
    using namespace toxal::fvm;
    if (argc!=3) throw std::invalid_argument("Usage: verify_fvm_rectilinear_heat_3d N uniform|graded");
    const auto n=static_cast<std::size_t>(std::stoull(argv[1]));
    if (n<8 || n>128) throw std::invalid_argument("Require N in [8,128].");
    const std::string mode=argv[2];
    const bool graded=mode=="graded";
    if (!graded && mode!="uniform") throw std::invalid_argument("Unknown grid mode.");
    constexpr double beta=18., k=2.3;
    const auto nd=static_cast<double>(n);
    const auto cells=n*n*n;
    SteadyHeat3DProblem p;
    p.nx=p.ny=p.nz=n;
    p.width_m=p.height_m=p.depth_m=1.;
    p.geometric_multigrid=true;
    p.conductivity_W_m_K.assign(cells,k);
    p.source_W_m3.resize(cells);
    auto x=p.axis_faces_m[0];
    x.reserve(n+1);
    for (std::size_t i=0;i<=n;++i) {
        const auto u=static_cast<double>(i)/nd;
        x.push_back(graded?u*u:u);
    }
    if (graded) p.axis_faces_m[0]=x;
    const auto exact=[](double a,double,double){return 300.+std::exp(-beta*a);};
    p.boundary[0]={HeatBoundaryKind::Temperature,exact,0.};
    p.boundary[1]={HeatBoundaryKind::Temperature,exact,0.};
    for (std::size_t i=0;i<n;++i) {
        // Exact cell-average source for -k T''=q, not a solver-derived RHS.
        const auto h=x[i+1]-x[i];
        const auto q=k*beta*std::exp(-beta*x[i])*std::expm1(-beta*h)/h;
        for (std::size_t yz=0;yz<n*n;++yz) p.source_W_m3[i+n*yz]=q;
    }
    const toxal::linalg::SolverOptions o{4000,1e-13,1e-16,toxal::linalg::PreconditionerType::None};
    const auto start=std::chrono::steady_clock::now();
    const auto r=solve_steady_heat_3d(p,o);
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    if (!r.linear_solver.converged) throw std::runtime_error("Solve did not converge.");
    double error=0.;
    for (std::size_t i=0;i<cells;++i)
       error=std::max(error,std::abs(r.linear_solver.solution[i]-exact(std::midpoint(x[i%n],x[i%n+1]),0.,0.)));
    // Independent domain integral; for both sides, generated=net outward.
    const auto total=k*beta*std::expm1(-beta);
    if (std::abs(r.generated_heat_W-total)>1e-10 || std::abs(r.outward_heat_W-total)>1e-6 ||
        r.max_cell_balance_defect_W>1e-8)
        throw std::runtime_error("Independent integrated or local heat balance failed.");
    std::cout<<std::setprecision(14)<<mode<<','<<n<<','<<cells<<','<<seconds<<','
             <<r.linear_solver.iterations<<','<<error<<','<<r.generated_heat_W<<','
             <<r.outward_heat_W<<','<<r.max_cell_balance_defect_W<<'\n';
}
