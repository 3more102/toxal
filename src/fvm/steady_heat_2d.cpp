#include "toxal/fvm/transient_heat_2d.hpp"

#include "toxal/linalg/conjugate_gradient.hpp"
#include "cartesian_heat_multigrid.hpp"
#include "cartesian_heat_faces.hpp"
#include "../linalg/ordered_csr_builder.hpp"
#include "../linalg/shared_matrix_cg_cache.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>

namespace toxal::fvm {
namespace {

using detail::BoundaryFace;
using detail::checked;
using detail::internal_conductance;
using detail::positive;

BoundaryFace boundary_at(const HeatBoundary2D& bc, double x, double y,
                         double area, double distance, double conductivity) {
    const auto value=bc.value ? bc.value(x,y) : 0.0;
    return detail::make_boundary_face(bc.kind,value,bc.film_W_m2_K,area,distance,conductivity);
}

struct HeatGrid {
    std::size_t nx{},ny{};
    double volume{};
    std::vector<double> gx,gy;
    std::vector<BoundaryFace> west,east,south,north;
    [[nodiscard]] std::size_t cell(std::size_t i,std::size_t j) const { return i+nx*j; }
    [[nodiscard]] std::size_t xf(std::size_t i,std::size_t j) const { return i+(nx+1)*j; }
};

HeatGrid prepare(const SteadyHeat2DProblem& p, bool require_anchor) {
    const auto nx=p.nx,ny=p.ny;
    const auto max_size=std::numeric_limits<std::size_t>::max();
    if (nx==0 || ny==0 || nx>=max_size || ny>=max_size || nx+1>max_size/(ny+1) ||
        !positive(p.width_m) || !positive(p.height_m) || !positive(p.depth_m))
        throw std::invalid_argument("Invalid finite-volume grid dimensions.");
    const auto n=nx*ny;
    if (p.conductivity_W_m_K.size()!=n ||
        !std::all_of(p.conductivity_W_m_K.begin(),p.conductivity_W_m_K.end(),positive) ||
        (!p.source_W_m3.empty() && p.source_W_m3.size()!=n) ||
        !std::all_of(p.source_W_m3.begin(),p.source_W_m3.end(),[](double v) { return std::isfinite(v); }))
        throw std::invalid_argument("Invalid finite-volume heat material or source.");
    bool anchored=false;
    for (const auto& face:p.boundary) {
        switch (face.kind) {
        case HeatBoundaryKind::OutwardFlux: break;
        case HeatBoundaryKind::Temperature:
            if (!face.value) throw std::invalid_argument("Missing prescribed finite-volume temperature.");
            anchored=true;
            break;
        case HeatBoundaryKind::Convection:
            if (!face.value || !positive(face.film_W_m2_K))
                throw std::invalid_argument("Invalid finite-volume convection boundary.");
            anchored=true;
            break;
        default: throw std::invalid_argument("Unknown finite-volume boundary kind.");
        }
    }
    if (require_anchor && !anchored) throw std::invalid_argument("Finite-volume heat requires an anchored boundary.");

    const auto dx=p.width_m/static_cast<double>(nx),dy=p.height_m/static_cast<double>(ny);
    const auto ax=checked(static_cast<long double>(dy)*p.depth_m);
    const auto ay=checked(static_cast<long double>(dx)*p.depth_m);
    const auto volume=checked(static_cast<long double>(ax)*dx);
    if (!positive(volume) || !positive(ax) || !positive(ay) || !positive(dx/2) || !positive(dy/2))
        throw std::overflow_error("Finite-volume grid geometry is below numeric resolution.");

    const auto cell=[nx](auto i,auto j) { return i+nx*j; };
    const auto xf=[nx](auto i,auto j) { return i+(nx+1)*j; };
    const auto& k=p.conductivity_W_m_K;
    std::vector<double> gx((nx+1)*ny),gy(nx*(ny+1));
    std::vector<BoundaryFace> west(ny),east(ny),south(nx),north(nx);
    for (std::size_t j=0;j<ny;++j) {
        const auto y=(static_cast<double>(j)+0.5)*dy;
        west[j]=boundary_at(p.boundary[0],0,y,ax,dx/2,k[cell(0,j)]);
        east[j]=boundary_at(p.boundary[1],p.width_m,y,ax,dx/2,k[cell(nx-1,j)]);
        gx[xf(0,j)]=west[j].conductance;
        gx[xf(nx,j)]=east[j].conductance;
        for (std::size_t i=1;i<nx;++i)
            gx[xf(i,j)]=internal_conductance(k[cell(i-1,j)],k[cell(i,j)],dx/2,ax);
    }
    for (std::size_t i=0;i<nx;++i) {
        const auto x=(static_cast<double>(i)+0.5)*dx;
        south[i]=boundary_at(p.boundary[2],x,0,ay,dy/2,k[cell(i,0)]);
        north[i]=boundary_at(p.boundary[3],x,p.height_m,ay,dy/2,k[cell(i,ny-1)]);
        gy[cell(i,0)]=south[i].conductance;
        gy[cell(i,ny)]=north[i].conductance;
        for (std::size_t j=1;j<ny;++j)
            gy[cell(i,j)]=internal_conductance(k[cell(i,j-1)],k[cell(i,j)],dy/2,ay);
    }
    return {nx,ny,volume,std::move(gx),std::move(gy),std::move(west),std::move(east),
            std::move(south),std::move(north)};
}

double generated(const SteadyHeat2DProblem& p, const HeatGrid& g, std::size_t c) {
    return p.source_W_m3.empty() ? 0.0 : checked(static_cast<long double>(p.source_W_m3[c])*g.volume);
}

linalg::CsrMatrix assemble(const SteadyHeat2DProblem& p,const HeatGrid& g,double theta,
                           std::span<const double> mass_rate,std::span<double> steady_rhs) {
    const auto nx=g.nx,ny=g.ny,n=nx*ny;
    // Each cell contributes one diagonal and each internal face exactly
    // two off-diagonals; boundary faces only contribute to the diagonal.
    auto nnz=n;
    for (const auto faces : {(nx-1)*ny,nx*(ny-1)}) {
        if (faces>(std::numeric_limits<std::size_t>::max()-nnz)/2)
            throw std::length_error("Finite-volume stencil size overflow.");
        nnz+=2*faces;
    }
    linalg::detail::OrderedCsrBuilder assembly(n,n,nnz);
    for (std::size_t j=0;j<ny;++j) {
        for (std::size_t i=0;i<nx;++i) {
            const auto c=g.cell(i,j);
            const auto w=checked(static_cast<long double>(theta)*g.gx[g.xf(i,j)]);
            const auto e=checked(static_cast<long double>(theta)*g.gx[g.xf(i+1,j)]);
            const auto s=checked(static_cast<long double>(theta)*g.gy[c]);
            const auto a=checked(static_cast<long double>(theta)*g.gy[g.cell(i,j+1)]);
            long double source=steady_rhs.empty() ? 0.0 : generated(p,g,c);
            if (!steady_rhs.empty()) {
                if (i==0) source+=g.west[j].source_term();
                if (i+1==nx) source+=g.east[j].source_term();
                if (j==0) source+=g.south[i].source_term();
                if (j+1==ny) source+=g.north[i].source_term();
            }
            const auto diagonal=static_cast<long double>(w)+e+s+a;
            const auto storage=mass_rate.empty() ? 0.0 : mass_rate[c];
            const auto with_storage=checked(diagonal+storage);
            // A positive mass term must survive rounding into the diagonal.
            if (!mass_rate.empty() && !(with_storage>static_cast<double>(diagonal)))
                throw std::range_error("Finite-volume mass term is below operator resolution.");
            // Increasing flattened cell index: south, west, self, east,
            // north. Retain exactly the existing coefficient arithmetic.
            if (j>0) assembly.add(c-nx,-s);
            if (i>0) assembly.add(c-1,-w);
            assembly.add(c,with_storage);
            if (i+1<nx) assembly.add(c+1,-e);
            if (j+1<ny) assembly.add(c+nx,-a);
            assembly.end_row();
            if (!steady_rhs.empty()) steady_rhs[c]=checked(source);
        }
    }
    return std::move(assembly).finish();
}

long double write_flux(const HeatGrid& g,std::span<const double> t,
                       std::span<double> gx,std::span<double> gy) {
    const auto nx=g.nx,ny=g.ny;
    const auto cell=[&](auto i,auto j){return g.cell(i,j);};
    const auto xf=[&](auto i,auto j){return g.xf(i,j);};
    // Output may alias the conductance arrays for a one-shot steady solve.
    // Each rate uses only the conductance at its own face.
    long double outward=0;
    for (std::size_t j=0;j<ny;++j) {
        gx[xf(0,j)]=checked(-g.west[j].outward(t[cell(0,j)]));
        gx[xf(nx,j)]=checked(g.east[j].outward(t[cell(nx-1,j)]));
        outward+=static_cast<long double>(gx[xf(nx,j)])-gx[xf(0,j)];
        for (std::size_t i=1;i<nx;++i)
            gx[xf(i,j)]=checked(g.gx[xf(i,j)]*(static_cast<long double>(t[cell(i-1,j)])-t[cell(i,j)]));
    }
    for (std::size_t i=0;i<nx;++i) {
        gy[cell(i,0)]=checked(-g.south[i].outward(t[cell(i,0)]));
        gy[cell(i,ny)]=checked(g.north[i].outward(t[cell(i,ny-1)]));
        outward+=static_cast<long double>(gy[cell(i,ny)])-gy[cell(i,0)];
        for (std::size_t j=1;j<ny;++j)
            gy[cell(i,j)]=checked(g.gy[cell(i,j)]*(static_cast<long double>(t[cell(i,j-1)])-t[cell(i,j)]));
    }
    return outward;
}

long double outward_cell(const HeatGrid& g,std::span<const double> x,
                         std::span<const double> y,std::size_t i,std::size_t j) {
    return static_cast<long double>(x[g.xf(i+1,j)])-x[g.xf(i,j)] +
           static_cast<long double>(y[g.cell(i,j+1)])-y[g.cell(i,j)];
}

} // namespace

SteadyHeat2DResult solve_steady_heat_2d(const SteadyHeat2DProblem& p,
                                       const linalg::SolverOptions& options) {
    if (p.geometric_multigrid && options.preconditioner!=linalg::PreconditionerType::None)
        throw std::invalid_argument("Finite-volume geometric multigrid replaces the standard preconditioner.");
    auto g=prepare(p,true);
    std::vector<double> rhs(g.nx*g.ny);
    SteadyHeat2DResult out;
    {
        const auto matrix=assemble(p,g,1,{},rhs);
        if (p.geometric_multigrid) {
            detail::CartesianHeatMultigrid hierarchy(matrix,{g.nx,g.ny});
            out.linear_solver=linalg::detail::solve_cg_with_inverse_action(matrix,rhs,options,hierarchy.action());
        } else {
            out.linear_solver=linalg::solve_conjugate_gradient(matrix,rhs,options);
        }
    }
    if (!out.linear_solver.converged) return out;
    const auto outward=write_flux(g,out.linear_solver.solution,g.gx,g.gy);
    long double total=0,max_defect=0;
    for (std::size_t j=0;j<g.ny;++j) {
        for (std::size_t i=0;i<g.nx;++i) {
            const auto heat=generated(p,g,g.cell(i,j));
            total+=heat;
            max_defect=std::max(max_defect,std::abs(heat-outward_cell(g,g.gx,g.gy,i,j)));
        }
    }
    out.x_face_heat_W=std::move(g.gx);
    out.y_face_heat_W=std::move(g.gy);
    out.generated_heat_W=checked(total);
    out.outward_heat_W=checked(outward);
    out.signed_balance_defect_W=checked(total-outward);
    out.max_cell_balance_defect_W=checked(max_defect);
    return out;
}

TransientHeat2DResult solve_transient_heat_2d(const TransientHeat2DProblem& p,
                                             const linalg::SolverOptions& options) {
    if (!positive(p.dt_s) || p.steps==0 || p.steps==std::numeric_limits<std::size_t>::max() ||
        !std::isfinite(static_cast<double>(p.steps)*p.dt_s) ||
        (p.energy_limit_J && !positive(*p.energy_limit_J)))
        throw std::invalid_argument("Invalid finite-volume time-step or energy control.");
    if (p.spatial.geometric_multigrid && options.preconditioner!=linalg::PreconditionerType::None)
        throw std::invalid_argument("Finite-volume geometric multigrid replaces the standard preconditioner.");
    double theta=0;
    switch (p.scheme) {
    case HeatTimeScheme::BackwardEuler: theta=1; break;
    case HeatTimeScheme::CrankNicolson: theta=0.5; break;
    default: throw std::invalid_argument("Unknown finite-volume time scheme.");
    }
    const auto g=prepare(p.spatial,false);
    const auto n=g.nx*g.ny;
    if (p.volumetric_capacity_J_m3_K.size()!=n || p.initial_temperature_K.size()!=n ||
        !std::all_of(p.volumetric_capacity_J_m3_K.begin(),p.volumetric_capacity_J_m3_K.end(),positive) ||
        !std::all_of(p.initial_temperature_K.begin(),p.initial_temperature_K.end(),
                     [](double x){return std::isfinite(x);}))
        throw std::invalid_argument("Invalid finite-volume heat capacity or initial temperature.");
    std::vector<double> capacity(n),mass_rate(n),source(n),rhs(n),trial(n);
    long double generation_W=0;
    for (std::size_t c=0;c<n;++c) {
        capacity[c]=checked(static_cast<long double>(g.volume)*p.volumetric_capacity_J_m3_K[c]);
        mass_rate[c]=checked(static_cast<long double>(capacity[c])/p.dt_s);
        source[c]=generated(p.spatial,g,c);
        generation_W+=source[c];
    }
    const auto matrix=std::make_shared<const linalg::CsrMatrix>(assemble(p.spatial,g,theta,mass_rate,{}));
    linalg::detail::SharedMatrixCgCache cg;
    TransientHeat2DResult out;
    std::optional<detail::CartesianHeatMultigrid> hierarchy;
    if (p.spatial.geometric_multigrid) {
        hierarchy.emplace(*matrix,std::array{g.nx,g.ny});
        out.multigrid_hierarchy_builds=1;
    }
    out.temperature_K=p.initial_temperature_K;
    std::vector<double> old_x(g.gx.size()),new_x(g.gx.size()),old_y(g.gy.size()),new_y(g.gy.size());
    auto old_outward=write_flux(g,out.temperature_K,old_x,old_y);
    for (std::size_t s=0;s<p.steps;++s) {
        // (M/dt + theta K) deltaT = generation - net outward(T_old).
        for (std::size_t j=0;j<g.ny;++j) {
            for (std::size_t i=0;i<g.nx;++i) {
                const auto c=g.cell(i,j);
                rhs[c]=checked(source[c]-outward_cell(g,old_x,old_y,i,j));
            }
        }
        const auto increment=hierarchy
            ? linalg::detail::solve_cg_with_inverse_action(*matrix,rhs,options,hierarchy->action())
            : cg.solve(matrix,rhs,options);
        if (!increment.converged) {
            out.state=HeatRunState::LinearNonconvergence;
            break;
        }
        for (std::size_t c=0;c<n;++c)
            trial[c]=checked(static_cast<long double>(out.temperature_K[c])+increment.solution[c]);
        const auto new_outward=write_flux(g,trial,new_x,new_y);
        long double stored=0,max_defect=0;
        for (std::size_t j=0;j<g.ny;++j) {
            for (std::size_t i=0;i<g.nx;++i) {
                const auto c=g.cell(i,j);
                const auto local_storage=capacity[c]*(static_cast<long double>(trial[c])-out.temperature_K[c]);
                stored+=local_storage;
                const auto rate=(1-theta)*outward_cell(g,old_x,old_y,i,j)+theta*outward_cell(g,new_x,new_y,i,j);
                const auto defect=p.dt_s*(source[c]-rate)-local_storage;
                max_defect=std::max(max_defect,std::abs(defect));
            }
        }
        const auto source_J=p.dt_s*generation_W;
        const auto outward_J=p.dt_s*((1-theta)*old_outward+theta*new_outward);
        const auto defect=source_J-outward_J-stored;
        HeatStepEnergy2D entry{static_cast<double>(s+1)*p.dt_s,checked(source_J),
            checked(outward_J),checked(stored),checked(defect),checked(max_defect),increment.iterations};
        if (p.energy_limit_J && std::max(std::abs(defect),max_defect)>*p.energy_limit_J) {
            out.state=HeatRunState::EnergyLimit;
            out.rejected_energy=entry;
            break;
        }
        out.accepted.push_back(entry);
        out.temperature_K.swap(trial);
        old_x.swap(new_x);
        old_y.swap(new_y);
        old_outward=new_outward;
    }
    out.factor_builds=cg.factor_builds();
    return out;
}

} // namespace toxal::fvm
