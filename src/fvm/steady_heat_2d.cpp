#include "toxal/fvm/transient_heat_2d.hpp"

#include "toxal/linalg/conjugate_gradient.hpp"
#include "cartesian_heat_multigrid.hpp"
#include "cartesian_heat_faces.hpp"
#include "../linalg/ordered_csr_builder.hpp"
#include "../linalg/shared_matrix_cg_cache.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>

namespace toxal::fvm {
namespace {

using detail::BoundaryFace;
using detail::SteadyBalanceSum;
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
            double source=steady_rhs.empty() ? 0.0 : generated(p,g,c);
            if (!steady_rhs.empty() && (i==0 || i+1==nx || j==0 || j+1==ny)) {
                SteadyBalanceSum load;
                load.add(source);
                if (i==0) load.add_source(g.west[j]);
                if (i+1==nx) load.add_source(g.east[j]);
                if (j==0) load.add_source(g.south[i]);
                if (j+1==ny) load.add_source(g.north[i]);
                source=load.value();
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
    (void)write_flux(g,out.linear_solver.solution,g.gx,g.gy);
    SteadyBalanceSum total,outward,balance;
    double max_defect=0;
    for (std::size_t j=0;j<g.ny;++j) {
        for (std::size_t i=0;i<g.nx;++i) {
            const auto heat=generated(p,g,g.cell(i,j));
            total.add(heat); balance.add(heat);
            SteadyBalanceSum defect;
            defect.add(heat);
            const auto add=[&](double q,bool boundary) {
                defect.add(-q);
                if (boundary) {outward.add(q);balance.add(-q);}
            };
            add(-g.gx[g.xf(i,j)],i==0);
            add(g.gx[g.xf(i+1,j)],i+1==g.nx);
            add(-g.gy[g.cell(i,j)],j==0);
            add(g.gy[g.cell(i,j+1)],j+1==g.ny);
            max_defect=std::max(max_defect,std::abs(defect.value()));
        }
    }
    out.x_face_heat_W=std::move(g.gx);
    out.y_face_heat_W=std::move(g.gy);
    out.generated_heat_W=total.value();
    out.outward_heat_W=outward.value();
    out.signed_balance_defect_W=balance.value();
    out.max_cell_balance_defect_W=max_defect;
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

namespace {
constexpr long double stefan_boltzmann_W_m2_K4=5.670374419e-8L;
struct NonlinearHeatFace {
    std::size_t side,index,cell,storage_index;
    bool xface;
    double area,G,film,emissivity,air,radiation;
};
struct FaceResolutionFailure:std::runtime_error{using std::runtime_error::runtime_error;};
RadiativeFaceAudit2D solve_surface(const NonlinearHeatFace& f,double tc,const RadiativeSteadyHeat2DOptions& o){
    const long double G=f.G,A=f.area,h=f.film,b=stefan_boltzmann_W_m2_K4*f.emissivity;
    const long double ta=f.air,tr=f.radiation;
    auto convection=[&](long double t){return A*h*(t-ta);};
    auto radiation=[&](long double t){return A*b*(t-tr)*(t+tr)*(t*t+tr*tr);};
    auto H=[&](long double t){return A*(h+4*b*t*t*t);};
    const auto accept=[&](long double root,std::size_t it)->std::optional<RadiativeFaceAudit2D>{
        // Re-evaluate the surface equation at the returned binary64 value,
        // not only at an unreported extended-precision internal iterate.
        const double ts=checked(root);
        const long double qc=G*(static_cast<long double>(tc)-ts),qv=convection(ts),qr=radiation(ts),q=qv+qr;
        const long double defect=qc-q,scale=std::max({std::abs(qc),std::abs(qv)+std::abs(qr),std::abs(q)});
        if(!std::isfinite(defect)||std::abs(defect)>std::max(static_cast<long double>(o.absolute_face_residual_W),
            o.relative_face_residual*scale))return {};
        const long double hh=H(ts),tangent=hh>0?1/(1/G+1/hh):0;
        const double derivative=checked(tangent);
        if(!(derivative>0))throw FaceResolutionFailure("Radiative face tangent is not representably positive.");
        return RadiativeFaceAudit2D{f.side,f.index,f.cell,tc,ts,f.area,checked(qc),checked(qv),checked(qr),
                                checked(q),checked(defect),derivative,it};
    };
    long double lo=std::min({static_cast<long double>(tc),ta,tr}),hi=std::max({static_cast<long double>(tc),ta,tr});
    long double t=std::midpoint(lo,hi);
    for(std::size_t i=0;i<o.maximum_face_iterations;++i){
        if(auto a=accept(t,i+1))return *a;
        const auto value=G*(t-tc)+convection(t)+radiation(t);
        if(!std::isfinite(value))throw FaceResolutionFailure("Radiative surface residual overflow.");
        if(value>0)hi=t;else lo=t;
        const long double next=t-value/(G+H(t));
        const long double midpoint=std::midpoint(lo,hi);
        t=std::isfinite(next)&&next>lo&&next<hi?next:midpoint;
        if(lo==hi||midpoint==lo||midpoint==hi){
            if(auto a=accept(lo,i+1))return *a;
            if(auto a=accept(hi,i+1))return *a;
            break;
        }
    }
    throw FaceResolutionFailure("Radiative surface closure not resolved at reported binary64 temperature.");
}
struct RadiativeEvaluation {
    std::vector<double> x,y,residual;
    std::vector<RadiativeFaceAudit2D> faces;
    double norm{},maximum{},limit{},generated{},outward{};
};
}
RadiativeSteadyHeat2DResult solve_radiative_steady_heat_2d(
    const SteadyHeat2DProblem& p,const std::array<std::optional<ConvectionRadiationBoundary2D>,4>& nonlinear,
    std::span<const double> initial,const RadiativeSteadyHeat2DOptions& o){
    if(p.geometric_multigrid||!positive(o.minimum_temperature_K)||!positive(o.maximum_temperature_K)||
       !(o.minimum_temperature_K<o.maximum_temperature_K)||!positive(o.absolute_cell_residual_W)||
       !std::isfinite(o.relative_cell_residual)||o.relative_cell_residual<0||o.relative_cell_residual>=1||
       !positive(o.absolute_face_residual_W)||!std::isfinite(o.relative_face_residual)||o.relative_face_residual<0||
       o.relative_face_residual>=1||o.maximum_newton_steps>10000||!o.maximum_backtracks||o.maximum_backtracks>100||
       !o.maximum_face_iterations||o.maximum_face_iterations>10000)
        throw std::invalid_argument("Invalid radiative finite-volume controls.");
    const auto in_range=[&](double t){return std::isfinite(t)&&t>=o.minimum_temperature_K&&t<=o.maximum_temperature_K;};
    bool nonlinear_anchor=false;
    for(std::size_t i=0;i<4;++i)if(nonlinear[i]){
        const auto& r=*nonlinear[i];const auto& b=p.boundary[i];
        if(b.kind!=HeatBoundaryKind::OutwardFlux||b.value||!std::isfinite(r.film_W_m2_K)||r.film_W_m2_K<0||
           !std::isfinite(r.emissivity)||r.emissivity<0||r.emissivity>1||
           (r.film_W_m2_K==0&&r.emissivity==0)||!in_range(r.convection_ambient_K)||!in_range(r.radiation_ambient_K))
            throw std::invalid_argument("Invalid or conflicting radiative finite-volume side.");
        nonlinear_anchor=true;
    }
    auto g=prepare(p,!nonlinear_anchor);
    const auto nx=g.nx,ny=g.ny,n=nx*ny;
    if(initial.size()!=n||!std::all_of(initial.begin(),initial.end(),in_range))
        throw std::invalid_argument("Radiative solve requires one positive in-range initial temperature per cell.");
    for(const auto* v:{&g.west,&g.east,&g.south,&g.north})for(const auto& f:*v)
        if(f.conductance>0&&!in_range(f.reference))throw std::invalid_argument("Prescribed thermal reference outside declared range.");
    RadiativeSteadyHeat2DResult out;
    try{
        const auto dx=p.width_m/static_cast<double>(nx),dy=p.height_m/static_cast<double>(ny);
        const auto ax=checked(static_cast<long double>(dy)*p.depth_m),ay=checked(static_cast<long double>(dx)*p.depth_m);
        std::vector<NonlinearHeatFace> faces;
        for(std::size_t side=0;side<4;++side)if(nonlinear[side]){
            const auto r=*nonlinear[side];const bool xf=side<2;
            const double area=xf?ax:ay,half=xf?dx/2:dy/2;
            for(std::size_t j=0;j<(xf?ny:nx);++j){
                const auto cell=side==0?g.cell(0,j):side==1?g.cell(nx-1,j):side==2?g.cell(j,0):g.cell(j,ny-1);
                const auto storage=side==0?g.xf(0,j):side==1?g.xf(nx,j):side==2?g.cell(j,0):g.cell(j,ny);
                const auto G=checked(static_cast<long double>(area)*p.conductivity_W_m_K[cell]/half);
                if(!positive(G))throw FaceResolutionFailure("Radiative conductive half-cell conductance is not positive.");
                faces.push_back({side,j,cell,storage,xf,area,G,r.film_W_m2_K,r.emissivity,r.convection_ambient_K,r.radiation_ambient_K});
            }
        }
        auto evaluate=[&](std::span<const double> t){
            RadiativeEvaluation e;e.x.resize(g.gx.size());e.y.resize(g.gy.size());e.residual.resize(n);
            (void)write_flux(g,t,e.x,e.y);
            for(const auto& face:faces){
                auto a=solve_surface(face,t[face.cell],o);const auto sign=face.side==0||face.side==2?-1.:1.;
                (face.xface?e.x:e.y)[face.storage_index]=sign*a.outward_total_W;e.faces.push_back(a);
            }
            long double sum=0,maxr=0,scale=0,total=0,outer=0;
            for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){
                const auto c=g.cell(i,j);const double heat=generated(p,g,c);total+=heat;
                const auto net=outward_cell(g,e.x,e.y,i,j);
                const long double r=net-heat;
                e.residual[c]=checked(r);sum+=r*r;maxr=std::max(maxr,std::abs(r));scale=std::max(scale,std::abs(static_cast<long double>(heat)));
            }
            for(double q:e.x)scale=std::max(scale,std::abs(static_cast<long double>(q)));
            for(double q:e.y)scale=std::max(scale,std::abs(static_cast<long double>(q)));
            for(std::size_t j=0;j<ny;++j)outer+=static_cast<long double>(e.x[g.xf(nx,j)])-e.x[g.xf(0,j)];
            for(std::size_t i=0;i<nx;++i)outer+=static_cast<long double>(e.y[g.cell(i,ny)])-e.y[g.cell(i,0)];
            e.norm=checked(std::sqrt(sum));e.maximum=checked(maxr);e.limit=checked(std::max(static_cast<long double>(o.absolute_cell_residual_W),o.relative_cell_residual*scale));
            e.generated=checked(total);e.outward=checked(outer);return e;
        };
        std::vector<double> t(initial.begin(),initial.end());auto current=evaluate(t);
        for(std::size_t it=0;;++it){
            RadiativeNewtonStep2D row{current.norm,current.maximum,current.limit,0,0};
            if(current.maximum<=current.limit){
                out.history.push_back(row);out.status=RadiativeSteadyHeat2DStatus::Converged;
                out.temperature_K=std::move(t);out.x_face_heat_W=std::move(current.x);out.y_face_heat_W=std::move(current.y);
                out.nonlinear_faces=std::move(current.faces);out.generated_heat_W=current.generated;out.outward_heat_W=current.outward;
                out.signed_balance_defect_W=checked(static_cast<long double>(current.generated)-current.outward);out.max_cell_balance_defect_W=current.maximum;return out;
            }
            if(it>=o.maximum_newton_steps){out.history.push_back(row);out.status=RadiativeSteadyHeat2DStatus::NewtonLimit;out.diagnostic="Radiative Newton step budget reached.";return out;}
            auto jacobian=g;
            for(std::size_t k=0;k<faces.size();++k)
                (faces[k].xface?jacobian.gx:jacobian.gy)[faces[k].storage_index]=current.faces[k].tangent_W_K;
            auto J=assemble(p,jacobian,1,{},{});
            std::vector<double> rhs(n);for(std::size_t k=0;k<n;++k)rhs[k]=-current.residual[k];
            const auto delta=linalg::solve_conjugate_gradient(J,rhs,o.linear_solver);row.linear_iterations=delta.iterations;
            if(!delta.converged){out.history.push_back(row);out.status=RadiativeSteadyHeat2DStatus::LinearFailure;out.diagnostic=delta.message;return out;}
            double step=1.;bool accepted=false;
            for(std::size_t b=0;b<o.maximum_backtracks;++b,step*=.5){
                std::vector<double> trial(n);bool valid=true;
                for(std::size_t k=0;k<n;++k){
                    const long double v=static_cast<long double>(t[k])+step*delta.solution[k];
                    if(v<o.minimum_temperature_K||v>o.maximum_temperature_K||!std::isfinite(v)){valid=false;break;}
                    trial[k]=static_cast<double>(v);
                }
                if(!valid)continue;
                try{
                    auto q=evaluate(trial);
                    if(q.norm<current.norm){t=std::move(trial);current=std::move(q);row.accepted_step=step;accepted=true;break;}
                }catch(const FaceResolutionFailure&){continue;}
            }
            out.history.push_back(row);
            if(!accepted){out.status=RadiativeSteadyHeat2DStatus::LineSearchFailed;out.diagnostic="No residual-reducing in-range Newton trial resolved.";return out;}
        }
    }catch(const FaceResolutionFailure& e){out.status=RadiativeSteadyHeat2DStatus::FaceResolutionFailure;out.diagnostic=e.what();}
    catch(const std::overflow_error& e){out.status=RadiativeSteadyHeat2DStatus::NumericalFailure;out.diagnostic=e.what();}
    // In particular, a failed final audit never leaves a partially exposed field.
    out.temperature_K.clear();out.x_face_heat_W.clear();out.y_face_heat_W.clear();out.nonlinear_faces.clear();
    out.generated_heat_W=out.outward_heat_W=out.signed_balance_defect_W=out.max_cell_balance_defect_W=0.;
    return out;
}

} // namespace toxal::fvm
