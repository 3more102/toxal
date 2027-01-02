#include "toxal/fvm/transient_heat_3d.hpp"

#include "toxal/linalg/conjugate_gradient.hpp"
#include "../linalg/ordered_csr_builder.hpp"
#include "../linalg/shared_matrix_cg_cache.hpp"
#include "cartesian_heat_faces.hpp"
#include "cartesian_heat_multigrid.hpp"

#include <algorithm>
#include <cmath>
#include <chrono>
#include <limits>
#include <memory>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>

namespace toxal::fvm {
namespace {

using detail::BoundaryFace;
using detail::SteadyBalanceSum;
using detail::checked;
using detail::positive;
using Index=std::array<std::size_t,3>;
constexpr auto index_max=std::numeric_limits<std::size_t>::max();

std::size_t product(std::size_t a,std::size_t b) {
    // All grid extents have already been validated strictly positive.
    if (a>index_max/b) throw std::length_error("Finite-volume grid size overflow.");
    return a*b;
}

std::size_t linear(Index q,Index dims) {
    return q[0]+dims[0]*(q[1]+dims[1]*q[2]);
}

template <class Visit>
void each(Index dims,Visit visit) {
    for (std::size_t k=0;k<dims[2];++k)
        for (std::size_t j=0;j<dims[1];++j)
            for (std::size_t i=0;i<dims[0];++i)
                visit(Index{i,j,k});
}

struct FaceAxis {
    Index shape;
    std::vector<double> rate;
    std::array<std::vector<BoundaryFace>,2> walls;
};

struct AxisGeometry {
    double uniform_width{};
    std::vector<double> widths, centers;

    [[nodiscard]] double width(std::size_t i) const {
        return widths.empty()?uniform_width:widths[i];
    }
    [[nodiscard]] double center(std::size_t i) const {
        return centers.empty()?(static_cast<double>(i)+.5)*uniform_width:centers[i];
    }
};

struct Grid3D {
    Index shape;
    Index stride;
    std::size_t cells;
    double uniform_volume{}; // zero only for nonuniform grids
    std::array<AxisGeometry,3> axis;
    std::array<FaceAxis,3> face;

    [[nodiscard]] double cell_volume(std::size_t c) const {
        if (uniform_volume>0) return uniform_volume;
        return checked(static_cast<long double>(axis[0].width(c%shape[0]))*
                       axis[1].width((c/stride[1])%shape[1])*axis[2].width(c/stride[2]));
    }

    [[nodiscard]] std::size_t wall(std::size_t normal,Index q) const {
        const auto u=(normal+1)%3,v=(normal+2)%3;
        return q[u]+shape[u]*q[v];
    }
};

Grid3D prepare(const SteadyHeat3DProblem& p,bool require_anchor) {
    const Index shape{p.nx,p.ny,p.nz};
    const std::array lengths{p.width_m,p.height_m,p.depth_m};
    for (std::size_t d=0;d<3;++d)
        if (shape[d]==0 || shape[d]==index_max || !positive(lengths[d]))
            throw std::invalid_argument("Invalid 3D finite-volume grid dimensions.");
    Grid3D g{shape,{1,shape[0],product(shape[0],shape[1])},0,0,{},{}};
    const auto n=g.cells=product(g.stride[2],shape[2]);
    const auto valid_field=[n](const std::vector<double>& k) {
        return k.size()==n && std::all_of(k.begin(),k.end(),positive);
    };
    const bool diagonal=p.conductivity_W_m_K.empty();
    const auto& axes=p.diagonal_conductivity_W_m_K;
    const bool valid_k=diagonal
        ? std::all_of(axes.begin(),axes.end(),valid_field)
        : valid_field(p.conductivity_W_m_K) &&
          std::all_of(axes.begin(),axes.end(),[](const auto& k){return k.empty();});
    if (!valid_k ||
        (!p.source_W_m3.empty() && p.source_W_m3.size()!=n) ||
        !std::all_of(p.source_W_m3.begin(),p.source_W_m3.end(),[](double v){return std::isfinite(v);}))
        throw std::invalid_argument("Invalid 3D finite-volume conductivity or generation.");

    bool anchored=false;
    for (const auto& b:p.boundary) {
        switch (b.kind) {
        case HeatBoundaryKind::OutwardFlux: break;
        case HeatBoundaryKind::Temperature:
            if (!b.value) throw std::invalid_argument("Missing 3D finite-volume temperature.");
            anchored=true;
            break;
        case HeatBoundaryKind::Convection:
            if (!b.value || !positive(b.film_W_m2_K))
                throw std::invalid_argument("Invalid 3D finite-volume convection boundary.");
            anchored=true;
            break;
        default: throw std::invalid_argument("Unknown 3D finite-volume boundary kind.");
        }
    }
    if (require_anchor && !anchored) throw std::invalid_argument("3D finite-volume heat requires an anchored boundary.");

    std::array<double,3> min_width,max_width;
    bool uniform=true;
    for (std::size_t d=0;d<3;++d) {
        auto& a=g.axis[d];
        const auto& faces=p.axis_faces_m[d];
        if (faces.empty()) {
            a.uniform_width=lengths[d]/static_cast<double>(shape[d]);
            min_width[d]=max_width[d]=a.uniform_width;
        } else {
            uniform=false;
            if (faces.size()!=shape[d]+1 || faces.front()!=0 || faces.back()!=lengths[d])
                throw std::invalid_argument("3D finite-volume axis faces must span the declared length.");
            a.widths.resize(shape[d]);
            a.centers.resize(shape[d]);
            min_width[d]=lengths[d];
            max_width[d]=0;
            for (std::size_t i=0;i<shape[d];++i) {
                if (!std::isfinite(faces[i+1]) || faces[i+1]<=faces[i])
                    throw std::invalid_argument("3D finite-volume axis faces must strictly increase.");
                const auto w=faces[i+1]-faces[i];
                const auto center=std::midpoint(faces[i],faces[i+1]);
                if (!(center>faces[i] && center<faces[i+1]))
                    throw std::range_error("3D finite-volume cell center is below numeric resolution.");
                a.widths[i]=w; a.centers[i]=center;
                min_width[d]=std::min(min_width[d],w);
                max_width[d]=std::max(max_width[d],w);
            }
        }
        if (!positive(min_width[d]/2))
            throw std::range_error("3D finite-volume spacing is below numeric resolution.");
    }

    const auto volume=[](const std::array<double,3>& w) {
        return checked(static_cast<long double>(w[0])*w[1]*w[2]);
    };
    const auto min_volume=volume(min_width);
    if (!positive(min_volume) || !positive(volume(max_width)))
        throw std::range_error("3D finite-volume volume is below numeric resolution.");
    if (uniform) g.uniform_volume=min_volume;

    const auto prepare_faces=[&]<bool Uniform>() {
        for (std::size_t d=0;d<3;++d) {
            const auto& k=diagonal?axes[d]:p.conductivity_W_m_K;
            const auto u=(d+1)%3,v=(d+2)%3;
            auto& f=g.face[d];
            f.shape=shape;
            ++f.shape[d];
            const auto min_area=checked(static_cast<long double>(min_width[u])*min_width[v]);
            if (!positive(min_area) ||
                !positive(checked(static_cast<long double>(max_width[u])*max_width[v])))
                throw std::range_error("3D finite-volume face area is below numeric resolution.");
            const auto half=g.axis[d].uniform_width/2;
            f.rate.resize(product(product(f.shape[0],f.shape[1]),f.shape[2]));
            for (auto& w:f.walls) w.resize(n/shape[d]);
            each(f.shape,[&](Index q) {
                const auto fi=linear(q,f.shape);
                auto area=min_area;
                if constexpr (!Uniform)
                    area=checked(static_cast<long double>(g.axis[u].width(q[u]))*g.axis[v].width(q[v]));
                if (q[d]==0 || q[d]==shape[d]) {
                    const bool hi=q[d]==shape[d];
                    const auto& bc=p.boundary[2*d+hi];
                    std::array<double,3> xyz;
                    xyz[u]=g.axis[u].center(q[u]);
                    xyz[v]=g.axis[v].center(q[v]);
                    xyz[d]=hi?lengths[d]:0;
                    const auto value=bc.value?bc.value(xyz[0],xyz[1],xyz[2]):0.0;
                    auto cell=q;
                    if (hi) --cell[d];
                    auto& wall=f.walls[hi][g.wall(d,q)];
                    const auto distance=Uniform?half:g.axis[d].width(cell[d])/2;
                    wall=detail::make_boundary_face(bc.kind,value,bc.film_W_m2_K,
                                                    area,distance,k[linear(cell,shape)]);
                    f.rate[fi]=wall.conductance;
                } else {
                    const auto upper=linear(q,shape);
                    const auto lower=upper-g.stride[d];
                    if constexpr (Uniform)
                        f.rate[fi]=detail::internal_conductance(k[lower],k[upper],half,area);
                    else
                        f.rate[fi]=detail::internal_conductance(k[lower],k[upper],
                            g.axis[d].width(q[d]-1)/2,g.axis[d].width(q[d])/2,area);
                }
            });
        }
    };
    if (uniform) prepare_faces.template operator()<true>();
    else prepare_faces.template operator()<false>();
    return g;
}

double generated(const SteadyHeat3DProblem& p,const Grid3D& g,std::size_t c) {
    return p.source_W_m3.empty()?0.0:checked(static_cast<long double>(p.source_W_m3[c])*g.cell_volume(c));
}

linalg::CsrMatrix assemble(const SteadyHeat3DProblem& p,const Grid3D& g,double theta,
                           std::span<const double> mass_rate,std::span<double> steady_rhs) {
    const auto n=g.cells;
    auto nnz=n;
    for (auto dim:g.shape) {
        const auto internal=n-n/dim;
        if (internal>(index_max-nnz)/2) throw std::length_error("3D finite-volume stencil size overflow.");
        nnz+=2*internal;
    }
    linalg::detail::OrderedCsrBuilder b(n,n,nnz);
    each(g.shape,[&](Index q) {
        const auto c=linear(q,g.shape);
        long double diagonal=0;
        std::array<double,3> minus,plus;
        for (std::size_t d=0;d<3;++d) {
            const auto& f=g.face[d];
            auto up=q;
            ++up[d];
            minus[d]=checked(static_cast<long double>(theta)*f.rate[linear(q,f.shape)]);
            plus[d]=checked(static_cast<long double>(theta)*f.rate[linear(up,f.shape)]);
            diagonal+=static_cast<long double>(minus[d])+plus[d];
        }
        if (!steady_rhs.empty()) {
            const auto source=generated(p,g,c);
            const bool boundary=q[0]==0 || q[0]+1==g.shape[0] ||
                                q[1]==0 || q[1]+1==g.shape[1] ||
                                q[2]==0 || q[2]+1==g.shape[2];
            if (boundary) {
                SteadyBalanceSum load;
                load.add(source);
                for (std::size_t d=0;d<3;++d) {
                    const auto& f=g.face[d];
                    if (q[d]==0) load.add_source(f.walls[0][g.wall(d,q)]);
                    if (q[d]+1==g.shape[d]) load.add_source(f.walls[1][g.wall(d,q)]);
                }
                steady_rhs[c]=load.value();
            } else steady_rhs[c]=source;
        }
        // z-, y-, x-, self, x+, y+, z+: canonical ascending column order.
        for (std::size_t d=3;d-- > 0;)
            if (q[d]>0) b.add(c-g.stride[d],-minus[d]);
        const auto coeff=checked(diagonal+(mass_rate.empty()?0.0:mass_rate[c]));
        if (!mass_rate.empty() && !(coeff>static_cast<double>(diagonal)))
            throw std::range_error("3D finite-volume mass term is below operator resolution.");
        b.add(c,coeff);
        for (std::size_t d=0;d<3;++d)
            if (q[d]+1<g.shape[d]) b.add(c+g.stride[d],-plus[d]);
        b.end_row();
    });
    return std::move(b).finish();
}

using FaceRates=std::array<std::span<double>,3>;

long double write_heat_rates(const Grid3D& g,std::span<const double> t,const FaceRates& rates) {
    long double net=0;
    for (std::size_t d=0;d<3;++d) {
        const auto& f=g.face[d];
        each(f.shape,[&](Index q) {
            const auto fi=linear(q,f.shape);
            auto& rate=rates[d][fi];
            if (q[d]==0 || q[d]==g.shape[d]) {
                const bool hi=q[d]==g.shape[d];
                auto cell=q;
                if (hi) --cell[d];
                const auto out=checked(f.walls[hi][g.wall(d,q)].outward(t[linear(cell,g.shape)]));
                net+=out;
                rate=hi?out:-out;
            } else {
                const auto upper=linear(q,g.shape);
                rate=checked(f.rate[fi]*(static_cast<long double>(t[upper-g.stride[d]])-t[upper]));
            }
        });
    }
    return net;
}

long double cell_outward(const Grid3D& g,const FaceRates& rates,Index q) {
    long double out=0;
    for (std::size_t d=0;d<3;++d) {
        const auto& shape=g.face[d].shape;
        auto up=q;
        ++up[d];
        out+=static_cast<long double>(rates[d][linear(up,shape)])-rates[d][linear(q,shape)];
    }
    return out;
}

SteadyHeat3DResult solve_steady_heat_3d_impl(const SteadyHeat3DProblem& p,
    const linalg::SolverOptions& options,std::span<const double> initial_temperature_K,
    SteadyHeat3DTimings* timings) {
    using Clock=std::chrono::steady_clock;
    const auto timed=[&](auto member,auto operation) {
        if (!timings) return operation();
        const auto begin=Clock::now();
        auto value=operation();
        timings->*member=std::chrono::duration<double>(Clock::now()-begin).count();
        return value;
    };
    if (!initial_temperature_K.empty() &&
        (p.nx==0 || p.ny==0 || p.nz==0 ||
         initial_temperature_K.size()!=product(product(p.nx,p.ny),p.nz) ||
         !std::all_of(initial_temperature_K.begin(),initial_temperature_K.end(),
                      [](double t) { return std::isfinite(t); })))
        throw std::invalid_argument("Invalid 3D finite-volume steady initial temperature.");
    if (p.geometric_multigrid && options.preconditioner!=linalg::PreconditionerType::None)
        throw std::invalid_argument("3D finite-volume multigrid replaces the standard preconditioner.");
    auto g=timed(&SteadyHeat3DTimings::grid_seconds,[&]{return prepare(p,true);});
    SteadyHeat3DResult out;
    {
        std::vector<double> rhs;
        const auto matrix=timed(&SteadyHeat3DTimings::assembly_seconds,[&] {
            rhs.resize(g.cells);
            return assemble(p,g,1,{},rhs);
        });
        if (p.geometric_multigrid) {
            auto hierarchy=timed(&SteadyHeat3DTimings::multigrid_setup_seconds,[&] {
                return detail::CartesianHeatMultigridN<3>(matrix,g.shape);
            });
            out.linear_solver=timed(&SteadyHeat3DTimings::linear_solver_seconds,[&] {
                return linalg::detail::solve_cg_with_inverse_action(
                    matrix,rhs,options,hierarchy.action(),initial_temperature_K,
                    timings ? &timings->cg : nullptr);
            });
        } else {
            out.linear_solver=timed(&SteadyHeat3DTimings::linear_solver_seconds,[&] {
                if (timings)
                    return linalg::detail::solve_cg_profiled(
                        matrix,rhs,options,initial_temperature_K,timings->cg);
                return linalg::solve_conjugate_gradient(matrix,rhs,options,initial_temperature_K);
            });
        }
    }
    if (!out.linear_solver.converged) return out;
    const auto audit_start=timings?Clock::now():Clock::time_point{};
    const FaceRates rates{g.face[0].rate,g.face[1].rate,g.face[2].rate};
    (void)write_heat_rates(g,out.linear_solver.solution,rates);
    SteadyBalanceSum total,net,balance;
    double max_local=0;
    each(g.shape,[&](Index q) {
        const auto made=generated(p,g,linear(q,g.shape));
        total.add(made); balance.add(made);
        SteadyBalanceSum defect;
        defect.add(made);
        const auto add=[&](double rate,bool boundary) {
            defect.add(-rate);
            if (boundary) {net.add(rate);balance.add(-rate);}
        };
        for (std::size_t d=0;d<3;++d) {
            const auto& shape=g.face[d].shape;
            auto up=q; ++up[d];
            add(-rates[d][linear(q,shape)],q[d]==0);
            add(rates[d][linear(up,shape)],up[d]==g.shape[d]);
        }
        max_local=std::max(max_local,std::abs(defect.value()));
    });
    out.x_face_heat_W=std::move(g.face[0].rate);
    out.y_face_heat_W=std::move(g.face[1].rate);
    out.z_face_heat_W=std::move(g.face[2].rate);
    out.generated_heat_W=total.value();
    out.outward_heat_W=net.value();
    out.signed_balance_defect_W=balance.value();
    out.max_cell_balance_defect_W=max_local;
    if (timings)
        timings->heat_audit_seconds=std::chrono::duration<double>(Clock::now()-audit_start).count();
    return out;
}

} // namespace

SteadyHeat3DResult solve_steady_heat_3d(const SteadyHeat3DProblem& p,const linalg::SolverOptions& options) {
    return solve_steady_heat_3d_impl(p,options,{},nullptr);
}

SteadyHeat3DResult solve_steady_heat_3d(const SteadyHeat3DProblem& p,
    const linalg::SolverOptions& options,std::span<const double> initial_temperature_K) {
    return solve_steady_heat_3d_impl(p,options,initial_temperature_K,nullptr);
}

SteadyHeat3DResult solve_steady_heat_3d(const SteadyHeat3DProblem& p,
    const linalg::SolverOptions& options,std::span<const double> initial_temperature_K,
    SteadyHeat3DTimings& timings) {
    timings={};
    return solve_steady_heat_3d_impl(p,options,initial_temperature_K,&timings);
}

namespace {

double time_scheme_theta(HeatTimeScheme scheme) {
    switch (scheme) {
    case HeatTimeScheme::BackwardEuler: return 1;
    case HeatTimeScheme::CrankNicolson: return .5;
    }
    throw std::invalid_argument("Unknown 3D finite-volume time scheme.");
}

void validate_transient_fields(std::size_t n,
                               std::span<const double> capacity,std::span<const double> initial) {
    if (capacity.size()!=n || initial.size()!=n ||
        !std::all_of(capacity.begin(),capacity.end(),positive) ||
        !std::all_of(initial.begin(),initial.end(),[](double x){return std::isfinite(x);}))
        throw std::invalid_argument("Invalid 3D finite-volume heat capacity or initial temperature.");
}

void validate_transient_solver(const SteadyHeat3DProblem& spatial,const linalg::SolverOptions& options,
                               const std::optional<double>& energy_limit) {
    if (spatial.geometric_multigrid && options.preconditioner!=linalg::PreconditionerType::None)
        throw std::invalid_argument("3D finite-volume multigrid replaces the standard preconditioner.");
    if (energy_limit && !positive(*energy_limit))
        throw std::invalid_argument("Invalid 3D finite-volume energy control.");
}

using SourceSchedule=std::span<const HeatSourceSegment3D>;

void validate_load_schedule(SourceSchedule schedule,double horizon) {
    if (schedule.empty()) return;
    if (schedule.front().start_s!=0.)
        throw std::invalid_argument("3D heat load schedule must start at zero.");
    double previous=-1.;
    for (const auto& segment:schedule) {
        if (!std::isfinite(segment.start_s) || segment.start_s<=previous ||
            segment.start_s>=horizon || !std::isfinite(segment.scale) || segment.scale<0.)
            throw std::invalid_argument("Invalid 3D heat load schedule segment.");
        previous=segment.start_s;
    }
}

auto load_upper_bound(SourceSchedule schedule,double time) {
    return std::upper_bound(schedule.begin(),schedule.end(),time,
        [](double t,const HeatSourceSegment3D& segment){return t<segment.start_s;});
}

long double mean_load_scale(SourceSchedule schedule,double begin,double end) {
    if (!(end>begin)) throw std::range_error("3D heat load step endpoints are not distinct.");
    auto next=load_upper_bound(schedule,begin);
    auto scale=(next-1)->scale;
    if (next==schedule.end() || next->start_s>=end) return scale;
    const auto width=static_cast<long double>(end)-begin;
    // Weight before multiplying to avoid an unnecessarily large integral
    // intermediate. Durations exactly partition the represented endpoints.
    long double mean=0;
    auto left=begin;
    for (;next!=schedule.end() && next->start_s<end;++next) {
        mean+=((static_cast<long double>(next->start_s)-left)/width)*scale;
        left=next->start_s;
        scale=next->scale;
    }
    return mean+((static_cast<long double>(end)-left)/width)*scale;
}

// Keep the prescribed flux separate from the temperature-dependent face
// rates. Its interval mean is integrated once, not theta-weighted across a
// switch. Only boundary cells with nonzero flux need extra storage.
// Slot zero is the shared schedule; slots 1..6 are face overrides.
using WallSchedules=std::array<SourceSchedule,7>;
using WallScales=std::array<long double,7>;

template <class Problem>
WallSchedules validated_wall_schedules(const Problem& p,double horizon) {
    WallSchedules schedules{p.outward_flux_schedule};
    validate_load_schedule(schedules[0],horizon);
    for (std::size_t f=0;f<6;++f) {
        schedules[f+1]=p.face_outward_flux_schedule[f];
        if (!schedules[f+1].empty() && p.spatial.boundary[f].kind!=HeatBoundaryKind::OutwardFlux)
            throw std::invalid_argument("3D wall flux scheduling requires a prescribed-flux face.");
        validate_load_schedule(schedules[f+1],horizon);
    }
    return schedules;
}

struct PrescribedWallLoad {
    struct Entry {
        std::size_t cell,group;
        long double power_W;
    };
    std::vector<Entry> entries;
    WallScales total_W{};
};

PrescribedWallLoad separate_wall_load(Grid3D& g,const WallSchedules& schedules) {
    PrescribedWallLoad load;
    std::array<bool,7> varies{};
    for (std::size_t j=0;j<schedules.size();++j)
        varies[j]=std::any_of(schedules[j].begin(),schedules[j].end(),[](const auto& part) {
            return part.scale!=1.;
        });
    if (std::none_of(varies.begin(),varies.end(),[](bool active){return active;})) return load;
    for (std::size_t d=0;d<3;++d) {
        auto& f=g.face[d];
        auto surface=g.shape;
        surface[d]=1;
        for (std::size_t side=0;side<2;++side) {
            const auto slot=2*d+side+1;
            const auto group=schedules[slot].empty()?0:slot;
            if (!varies[group]) continue;
            each(surface,[&](Index q) {
                auto& wall=f.walls[side][g.wall(d,q)];
                if (wall.conductance!=0. || wall.reference==0.) return;
                if (side) q[d]=g.shape[d]-1;
                load.entries.push_back({linear(q,g.shape),group,wall.reference});
                load.total_W[group]+=wall.reference;
                wall.reference=0.;
            });
        }
    }
    // Preserve the accumulation order of faces governed by the shared
    // schedule; independently scaled corner terms must not be collapsed.
    std::stable_sort(load.entries.begin(),load.entries.end(),[](const auto& a,const auto& b) {
        return a.cell<b.cell || (a.cell==b.cell && a.group<b.group);
    });
    std::size_t count=0;
    for (const auto& entry:load.entries) {
        if (count>0 && load.entries[count-1].cell==entry.cell && load.entries[count-1].group==entry.group)
            load.entries[count-1].power_W+=entry.power_W;
        else
            load.entries[count++]=entry;
    }
    load.entries.resize(count);
    return load;
}

// Static geometry, heat capacity, and spatial generation do not depend
// on a step size, load multiplier, or the accepted temperature. Keep just
// one copy per integration, even for rejected coarse/fine attempts.
struct PreparedTransientCells {
    std::vector<double> capacity_J_K;
    std::vector<double> generation_W;
    long double total_generation_W{};
};

PreparedTransientCells prepare_transient_cells(const SteadyHeat3DProblem& spatial,const Grid3D& g,
                                                std::span<const double> volumetric_capacity) {
    PreparedTransientCells cells;
    cells.capacity_J_K.resize(g.cells);
    // Keep an empty vector when no volumetric source was configured.
    if (!spatial.source_W_m3.empty()) cells.generation_W.resize(g.cells);
    for (std::size_t c=0;c<g.cells;++c) {
        const auto volume=static_cast<long double>(g.cell_volume(c));
        cells.capacity_J_K[c]=checked(volume*volumetric_capacity[c]);
        if (!cells.generation_W.empty()) {
            cells.generation_W[c]=checked(spatial.source_W_m3[c]*volume);
            cells.total_generation_W+=cells.generation_W[c];
        }
    }
    return cells;
}

struct TimeOperator3D {
    std::shared_ptr<const linalg::CsrMatrix> matrix;
    linalg::detail::SharedMatrixCgCache cg;
    std::optional<detail::CartesianHeatMultigridN<3>> hierarchy;
};

// On each constant-load subinterval the residual of the affine temperature
// reconstruction is itself affine. The integral of its mass-dual norm is at
// most the trapezoid of the two endpoint norms (convexity). Work is O(n) per
// subinterval and never changes the native step state or energy decision.
HeatTemporalResidualRow3D audit_interval(
    double begin,double end,double dt,std::span<const double> old,
    std::span<const double> trial,std::span<const long double> old_rate,
    std::span<const long double> new_rate,const PreparedTransientCells& cells,
    SourceSchedule source,const PrescribedWallLoad& wall_load,
    const WallSchedules& schedules,double cumulative) {
    std::vector<double> breaks{begin,end};
    const auto collect=[&](SourceSchedule s) {
        auto it=load_upper_bound(s,begin);
        for (;it!=s.end() && it->start_s<end;++it) breaks.push_back(it->start_s);
    };
    collect(source);
    for (const auto s:schedules) collect(s);
    std::sort(breaks.begin(),breaks.end());
    breaks.erase(std::unique(breaks.begin(),breaks.end()),breaks.end());
    const auto scale_at=[](SourceSchedule s,double t) {
        return s.empty()?1.L:static_cast<long double>((load_upper_bound(s,t)-1)->scale);
    };
    const auto width=static_cast<long double>(end)-begin;
    if (!(width>0)) throw std::range_error("Temporal residual has unresolved clock width.");
    // A represented clock interval can differ slightly from dt. Use its
    // actual width for the continuous reconstruction (not the solver dt).
    (void)dt;
    long double bound=0;
    for (std::size_t k=1;k<breaks.size();++k) {
        const double a=breaks[k-1],b=breaks[k];
        const auto alpha=(static_cast<long double>(a)-begin)/width;
        const auto beta=(static_cast<long double>(b)-begin)/width;
        WallScales scales{};
        for (std::size_t j=0;j<schedules.size();++j) scales[j]=scale_at(schedules[j],a);
        auto wall=wall_load.entries.begin();
        long double na=0,nb=0;
        for (std::size_t c=0;c<old.size();++c) {
            const long double m=cells.capacity_J_K[c];
            const long double generation=cells.generation_W.empty()?0.L:cells.generation_W[c]*scale_at(source,a);
            long double flux=0;
            while (wall!=wall_load.entries.end() && wall->cell==c) {
                flux+=wall->power_W*scales[wall->group]; ++wall;
            }
            const long double velocity=(static_cast<long double>(trial[c])-old[c])/width;
            const long double p0=(1-alpha)*old_rate[c]+alpha*new_rate[c];
            const long double p1=(1-beta)*old_rate[c]+beta*new_rate[c];
            na=std::hypot(na,(m*velocity+p0+flux-generation)/std::sqrt(m));
            nb=std::hypot(nb,(m*velocity+p1+flux-generation)/std::sqrt(m));
        }
        bound+=(static_cast<long double>(b)-a)*(na+nb)/2;
    }
    return {end,checked(bound),checked(cumulative+bound),breaks.size()-1};
}

TransientHeat3DResult solve_prepared(const SteadyHeat3DProblem& spatial,const Grid3D& g,
                                    const PreparedTransientCells& cells,
                                    std::span<const double> initial,double dt,std::size_t steps,
                                    double theta,const std::optional<double>& energy_limit,
                                    const linalg::SolverOptions& options,
                                    TimeOperator3D* reusable,
                                    SourceSchedule schedule,double constant_scale,
                                    const PrescribedWallLoad& wall_load,
                                    const WallSchedules& wall_schedules,const WallScales& constant_wall_scales={},
                                    std::vector<HeatTemporalResidualRow3D>* audit=nullptr) {
    TimeOperator3D ephemeral;
    auto& op=reusable?*reusable:ephemeral;
    const auto n=initial.size();
    std::vector<double> rhs(n);
    const auto source_at=[&](std::size_t c){return cells.generation_W.empty()?0.:cells.generation_W[c];};
    TransientHeat3DResult out;
    if (!op.matrix) {
        for (std::size_t c=0;c<n;++c)
            rhs[c]=checked(static_cast<long double>(cells.capacity_J_K[c])/dt);
        op.matrix=std::make_shared<const linalg::CsrMatrix>(assemble(spatial,g,theta,rhs,{}));
        if (spatial.geometric_multigrid) {
            op.hierarchy.emplace(*op.matrix,g.shape);
            out.multigrid_hierarchy_builds=1;
        }
    }
    const auto factor_count_before=op.cg.factor_builds();
    out.temperature_K.assign(initial.begin(),initial.end());
    std::array<std::vector<double>,3> face_scratch;
    for (std::size_t d=0;d<3;++d)
        face_scratch[d].resize(g.face[d].rate.size());
    const FaceRates rates{face_scratch[0],face_scratch[1],face_scratch[2]};
    auto old_outward=write_heat_rates(g,out.temperature_K,rates);
    std::vector<long double> cell_rate(n);
    each(g.shape,[&](Index q){cell_rate[linear(q,g.shape)]=cell_outward(g,rates,q);});

    for (std::size_t step=0;step<steps;++step) {
        const auto scale=schedule.empty()?static_cast<long double>(constant_scale):
            mean_load_scale(schedule,static_cast<double>(step)*dt,static_cast<double>(step+1)*dt);
        const auto step_source=[&](std::size_t c){return scale*source_at(c);};
        auto wall_scales=constant_wall_scales;
        long double prescribed_outward=0.;
        for (std::size_t j=0;j<wall_schedules.size();++j) {
            if (!wall_schedules[j].empty())
                wall_scales[j]=mean_load_scale(wall_schedules[j],static_cast<double>(step)*dt,
                                              static_cast<double>(step+1)*dt);
            prescribed_outward+=wall_scales[j]*wall_load.total_W[j];
        }
        auto wall=wall_load.entries.begin();
        const auto wall_at=[&](std::size_t c) {
            long double power=0.;
            while (wall!=wall_load.entries.end() && wall->cell==c) {
                power+=wall_scales[wall->group]*wall->power_W;
                ++wall;
            }
            return power;
        };
        // (M/dt + theta*K) deltaT = mean generation - outward(T_old) - mean prescribed flux.
        for (std::size_t c=0;c<n;++c) rhs[c]=checked(step_source(c)-cell_rate[c]-wall_at(c));
        auto increment=op.hierarchy
            ? linalg::detail::solve_cg_with_inverse_action(*op.matrix,rhs,options,op.hierarchy->action())
            : op.cg.solve(op.matrix,rhs,options);
        if (!increment.converged) {
            out.state=HeatRunState::LinearNonconvergence;
            break;
        }
        // The increment buffer already owns one double per cell. Turn it
        // into private trial temperatures without allocating a second field.
        // The accepted temperature remains untouched until the energy gate.
        auto& trial=increment.solution;
        for (std::size_t c=0;c<n;++c)
            trial[c]=checked(static_cast<long double>(out.temperature_K[c])+trial[c]);
        const auto new_outward=write_heat_rates(g,trial,rates);
        std::vector<long double> old_audit_rate;
        if (audit) old_audit_rate=cell_rate;
        long double stored=0,max_defect=0;
        wall=wall_load.entries.begin();
        each(g.shape,[&](Index q) {
            const auto c=linear(q,g.shape);
            const auto local_storage=cells.capacity_J_K[c]*(static_cast<long double>(trial[c])-out.temperature_K[c]);
            stored+=local_storage;
            const auto new_rate=cell_outward(g,rates,q);
            const auto rate=(1-theta)*cell_rate[c]+theta*new_rate+wall_at(c);
            max_defect=std::max(max_defect,std::abs(dt*(step_source(c)-rate)-local_storage));
            // Private scratch only; after a rejected energy step no state or
            // accepted ledger is updated and no later step is attempted.
            cell_rate[c]=new_rate;
        });
        const auto generated_J=dt*(scale*cells.total_generation_W);
        const auto outward_J=dt*((1-theta)*old_outward+theta*new_outward+prescribed_outward);
        const auto defect=generated_J-outward_J-stored;
        HeatStepEnergy3D row{static_cast<double>(step+1)*dt,checked(generated_J),checked(outward_J),
            checked(stored),checked(defect),checked(max_defect),increment.iterations};
        if (energy_limit && std::max(std::abs(defect),max_defect)>*energy_limit) {
            out.state=HeatRunState::EnergyLimit;
            out.rejected_energy=row;
            break;
        }
        if (audit) audit->push_back(audit_interval(static_cast<double>(step)*dt,row.time_s,dt,
            out.temperature_K,trial,old_audit_rate,cell_rate,cells,schedule,wall_load,wall_schedules,
            audit->empty()?0.:audit->back().cumulative_residual_bound_K_sqrt_J_per_K));
        out.accepted.push_back(row);
        out.temperature_K.swap(trial);
        old_outward=new_outward;
    }
    out.factor_builds=op.cg.factor_builds()-factor_count_before;
    return out;
}

} // namespace

TransientHeat3DResult solve_transient_heat_3d(const TransientHeat3DProblem& p,
                                             const linalg::SolverOptions& options) {
    if (!positive(p.dt_s) || p.steps==0 || p.steps==index_max ||
        !std::isfinite(static_cast<double>(p.steps)*p.dt_s))
        throw std::invalid_argument("Invalid 3D finite-volume time step.");
    validate_transient_solver(p.spatial,options,p.energy_limit_J);
    const auto horizon=static_cast<double>(p.steps)*p.dt_s;
    validate_load_schedule(p.source_schedule,horizon);
    const auto wall_schedules=validated_wall_schedules(p,horizon);
    const auto theta=time_scheme_theta(p.scheme);
    auto g=prepare(p.spatial,false);
    validate_transient_fields(g.cells,p.volumetric_capacity_J_m3_K,p.initial_temperature_K);
    const auto wall_load=separate_wall_load(g,wall_schedules);
    const auto cells=prepare_transient_cells(p.spatial,g,p.volumetric_capacity_J_m3_K);
    return solve_prepared(p.spatial,g,cells,p.initial_temperature_K,
                          p.dt_s,p.steps,theta,p.energy_limit_J,options,nullptr,p.source_schedule,1.,wall_load,wall_schedules);
}

TransientHeat3DResult solve_transient_heat_sdirk2_3d(const TransientHeat3DProblem& p,
                                                 const linalg::SolverOptions& options) {
    if (p.scheme!=HeatTimeScheme::BackwardEuler || !positive(p.dt_s) || p.steps==0 ||
        p.steps==index_max || !std::isfinite(static_cast<double>(p.steps)*p.dt_s))
        throw std::invalid_argument("Invalid SDIRK2 3D time control or nondefault legacy scheme.");
    validate_transient_solver(p.spatial,options,p.energy_limit_J);
    const double dt=p.dt_s, horizon=static_cast<double>(p.steps)*dt;
    validate_load_schedule(p.source_schedule,horizon);
    const auto schedules=validated_wall_schedules(p,horizon);
    auto g=prepare(p.spatial,false);
    validate_transient_fields(g.cells,p.volumetric_capacity_J_m3_K,p.initial_temperature_K);
    const auto wall_load=separate_wall_load(g,schedules);
    const auto cells=prepare_transient_cells(p.spatial,g,p.volumetric_capacity_J_m3_K);
    // Alexander's stiffly accurate two-stage second-order SDIRK:
    // c=(gamma,1), A=((gamma,0),(1-gamma,gamma)), b=(1-gamma,gamma).
    const double gamma=1.-1./std::sqrt(2.);
    const double beta=1.-gamma;
    const auto n=g.cells;
    std::vector<double> rhs(n);
    for (std::size_t c=0;c<n;++c) rhs[c]=checked(static_cast<long double>(cells.capacity_J_K[c])/dt);
    TimeOperator3D op;
    op.matrix=std::make_shared<const linalg::CsrMatrix>(assemble(p.spatial,g,gamma,rhs,{}));
    TransientHeat3DResult out;
    if (p.spatial.geometric_multigrid) {op.hierarchy.emplace(*op.matrix,g.shape);out.multigrid_hierarchy_builds=1;}
    out.temperature_K=p.initial_temperature_K;
    std::array<std::vector<double>,3> scratch;
    for (unsigned d=0;d<3;++d) scratch[d].resize(g.face[d].rate.size());
    const FaceRates rates{scratch[0],scratch[1],scratch[2]};
    std::vector<double> stage(n),base(n);
    std::vector<long double> generation(n),prescribed(n),stage1_rate(n);
    const auto solve=[&]() {
        return op.hierarchy
            ? linalg::detail::solve_cg_with_inverse_action(*op.matrix,rhs,options,op.hierarchy->action())
            : op.cg.solve(op.matrix,rhs,options);
    };
    const auto prepare_rhs=[&](std::span<const double> temperature) {
        (void)write_heat_rates(g,temperature,rates);
        each(g.shape,[&](Index q){const auto c=linear(q,g.shape);
            rhs[c]=checked(generation[c]-prescribed[c]-cell_outward(g,rates,q));});
    };
    for (std::size_t s=0;s<p.steps;++s) {
        const double begin=static_cast<double>(s)*dt,end=static_cast<double>(s+1)*dt;
        const auto scale=p.source_schedule.empty()?1.L:mean_load_scale(p.source_schedule,begin,end);
        WallScales wall_scales{};
        for (unsigned j=0;j<schedules.size();++j)
            if(!schedules[j].empty())wall_scales[j]=mean_load_scale(schedules[j],begin,end);
        long double prescribed_total=0.;
        for(unsigned j=0;j<schedules.size();++j)prescribed_total+=wall_scales[j]*wall_load.total_W[j];
        std::fill(prescribed.begin(),prescribed.end(),0.L);
        for(auto& w:wall_load.entries)prescribed[w.cell]+=wall_scales[w.group]*w.power_W;
        for(std::size_t c=0;c<n;++c)generation[c]=scale*(cells.generation_W.empty()?0.:cells.generation_W[c]);
        // r_i = dt*k_i; both implicit equations use M/dt + gamma*K.
        prepare_rhs(out.temperature_K);
        auto r1=solve();
        if(!r1.converged){out.state=HeatRunState::LinearNonconvergence;break;}
        for(std::size_t c=0;c<n;++c){
            stage[c]=checked(static_cast<long double>(out.temperature_K[c])+gamma*static_cast<long double>(r1.solution[c]));
            base[c]=checked(static_cast<long double>(out.temperature_K[c])+beta*static_cast<long double>(r1.solution[c]));
        }
        const auto outward1=write_heat_rates(g,stage,rates);
        each(g.shape,[&](Index q){stage1_rate[linear(q,g.shape)]=cell_outward(g,rates,q);});
        prepare_rhs(base);
        auto r2=solve();
        if(!r2.converged){out.state=HeatRunState::LinearNonconvergence;break;}
        auto& trial=r2.solution;
        for(std::size_t c=0;c<n;++c)
            trial[c]=checked(static_cast<long double>(base[c])+gamma*static_cast<long double>(trial[c]));
        const auto outward2=write_heat_rates(g,trial,rates);
        long double stored=0.,max_defect=0.;
        each(g.shape,[&](Index q){
            const auto c=linear(q,g.shape);
            const auto local=cells.capacity_J_K[c]*(static_cast<long double>(trial[c])-out.temperature_K[c]);
            stored+=local;
            const auto rate=beta*stage1_rate[c]+gamma*cell_outward(g,rates,q)+prescribed[c];
            max_defect=std::max(max_defect,std::abs(dt*(generation[c]-rate)-local));
        });
        const auto source_J=dt*scale*cells.total_generation_W;
        const auto outward_J=dt*(beta*outward1+gamma*outward2+prescribed_total);
        const auto defect=source_J-outward_J-stored;
        if(r1.iterations>index_max-r2.iterations)throw std::overflow_error("SDIRK2 iteration count overflow.");
        HeatStepEnergy3D row{end,checked(source_J),checked(outward_J),checked(stored),
            checked(defect),checked(max_defect),r1.iterations+r2.iterations};
        if(p.energy_limit_J && std::max(std::abs(defect),max_defect)>*p.energy_limit_J) {
            out.state=HeatRunState::EnergyLimit;out.rejected_energy=row;break;
        }
        out.accepted.push_back(row);
        out.temperature_K.swap(trial);
    }
    out.factor_builds=op.cg.factor_builds();
    return out;
}

HeatTemporalResidualResult3D audit_transient_heat_3d(const TransientHeat3DProblem& p,
                                             const linalg::SolverOptions& options) {
    if (!positive(p.dt_s) || p.steps==0 || p.steps==index_max ||
        !std::isfinite(static_cast<double>(p.steps)*p.dt_s))
        throw std::invalid_argument("Invalid 3D finite-volume time step.");
    validate_transient_solver(p.spatial,options,p.energy_limit_J);
    const auto horizon=static_cast<double>(p.steps)*p.dt_s;
    validate_load_schedule(p.source_schedule,horizon);
    const auto wall_schedules=validated_wall_schedules(p,horizon);
    const auto theta=time_scheme_theta(p.scheme);
    auto g=prepare(p.spatial,false);
    validate_transient_fields(g.cells,p.volumetric_capacity_J_m3_K,p.initial_temperature_K);
    const auto wall_load=separate_wall_load(g,wall_schedules);
    const auto cells=prepare_transient_cells(p.spatial,g,p.volumetric_capacity_J_m3_K);
    HeatTemporalResidualResult3D out;
    out.integration=solve_prepared(p.spatial,g,cells,p.initial_temperature_K,
                          p.dt_s,p.steps,theta,p.energy_limit_J,options,nullptr,p.source_schedule,1.,wall_load,wall_schedules,{},&out.residual);
    return out;
}

AdaptiveTransientHeat3DResult solve_adaptive_transient_heat_3d(
    const AdaptiveTransientHeat3DProblem& p,const linalg::SolverOptions& options) {
    constexpr std::size_t max_operator_slots=5;
    if (p.step_operator_cache_slots==0 || p.step_operator_cache_slots>max_operator_slots)
        throw std::invalid_argument("Adaptive 3D finite-volume operator cache needs 1 to 5 slots.");
    if (!positive(p.end_time_s) || !positive(p.min_step_s) ||
        !positive(p.max_step_s) || !positive(p.initial_step_s) ||
        p.initial_step_s<p.min_step_s || p.initial_step_s>p.max_step_s ||
        !positive(p.local_error_limit_K) || p.max_attempts==0 || p.max_attempts==index_max)
        throw std::invalid_argument("Invalid adaptive 3D finite-volume time control.");
    validate_transient_solver(p.spatial,options,p.energy_limit_J);
    validate_load_schedule(p.source_schedule,p.end_time_s);
    const auto wall_schedules=validated_wall_schedules(p,p.end_time_s);
    const auto theta=time_scheme_theta(p.scheme);
    auto g=prepare(p.spatial,false); // stationary boundary callbacks are sampled only once
    validate_transient_fields(g.cells,p.volumetric_capacity_J_m3_K,p.initial_temperature_K);
    const auto wall_load=separate_wall_load(g,wall_schedules);
    const auto cells=prepare_transient_cells(p.spatial,g,p.volumetric_capacity_J_m3_K);
    const bool second_order=p.scheme==HeatTimeScheme::CrankNicolson;
    const double growth_threshold=second_order?.1:.2;

    AdaptiveTransientHeat3DResult out;
    out.temperature_K=p.initial_temperature_K;
    // Matrix inputs besides dt are immutable during integration. Keep exact
    // keys (no tolerance-based aliasing) and release the LRU slot before a build.
    std::array<TimeOperator3D,max_operator_slots> cached;
    std::array<double,max_operator_slots> cache_dt{};
    std::array<std::size_t,max_operator_slots> recent{};
    std::iota(recent.begin(),recent.end(),std::size_t{});
    const auto solve=[&](std::span<const double> initial,double dt,std::size_t steps,
                         const std::optional<double>& gate,double scale,const WallScales& wall_scales) {
        TimeOperator3D* op=nullptr;
        if (p.reuse_step_operators) {
            const auto end=recent.begin()+static_cast<std::ptrdiff_t>(p.step_operator_cache_slots);
            auto hit=std::find_if(recent.begin(),end,[&](std::size_t i){return cache_dt[i]==dt;});
            if (hit==end) {
                --hit;
                cached[*hit]=TimeOperator3D{};
                cache_dt[*hit]=dt;
            }
            const auto slot=*hit;
            std::rotate(recent.begin(),hit,hit+1);
            op=&cached[slot];
        }
        if (!op || !op->matrix) ++out.matrix_builds;
        auto trial=solve_prepared(p.spatial,g,cells,initial,
                                  dt,steps,theta,gate,options,op,{},scale,wall_load,{},wall_scales);
        out.factor_builds+=trial.factor_builds;
        out.multigrid_hierarchy_builds+=trial.multigrid_hierarchy_builds;
        return trial;
    };
    auto proposed=p.initial_step_s;
    while (out.time_s<p.end_time_s) {
        if (out.attempts.size()==p.max_attempts) {
            out.state=AdaptiveHeatStop3D::AttemptLimit;
            break;
        }
        double stop=p.end_time_s;
        const auto active_scale=[&](SourceSchedule schedule) {
            if (schedule.empty()) return 1.;
            const auto next=load_upper_bound(schedule,out.time_s);
            if (next!=schedule.end()) stop=std::min(stop,next->start_s);
            return (next-1)->scale;
        };
        const auto scale=active_scale(p.source_schedule);
        WallScales wall_scales{};
        for (std::size_t j=0;j<wall_schedules.size();++j)
            wall_scales[j]=active_scale(wall_schedules[j]);
        const auto left=stop-out.time_s;
        const auto requested=std::min(proposed,left);
        const auto end=requested==left?stop:std::min(out.time_s+requested,stop);
        const auto dt=end-out.time_s;
        const auto half=dt/2;
        const auto middle=out.time_s+half;
        if (!positive(half) || 2*half!=dt || !(middle>out.time_s && middle<end)) {
            out.state=AdaptiveHeatStop3D::TimeResolution;
            break;
        }
        const auto first_dt=middle-out.time_s;
        const auto second_dt=end-middle;
        // Preserve equal-width stepping and cache behavior at ordinary clock
        // roundoff. At coarser clock resolution integrate the actual intervals.
        constexpr auto slack=256*std::numeric_limits<double>::epsilon();
        const bool unequal=std::abs(first_dt-half)>slack*half ||
                           std::abs(second_dt-half)>slack*half;
        double divisor=second_order?3.:1.;
        if (unequal) {
            const auto power=second_order?3.:2.;
            const auto fraction=std::pow(first_dt/dt,power)+std::pow(second_dt/dt,power);
            divisor=(1.-fraction)/fraction;
            if (out.time_s+dt!=end || out.time_s+first_dt!=middle ||
                middle+second_dt!=end || !positive(divisor)) {
                out.state=AdaptiveHeatStop3D::TimeResolution;
                break;
            }
        }

        AdaptiveHeatAttempt3D row{out.time_s,dt,AdaptiveHeatDecision3D::LinearNonconvergence,{}};
        const auto coarse=solve(out.temperature_K,dt,1,{},scale,wall_scales);
        if (coarse.state==HeatRunState::Complete) {
            auto fine=[&] {
                if (!unequal)
                    return solve(out.temperature_K,half,2,p.energy_limit_J,scale,wall_scales);
                auto first=solve(out.temperature_K,first_dt,1,p.energy_limit_J,scale,wall_scales);
                if (first.state!=HeatRunState::Complete) return first;
                auto second=solve(first.temperature_K,second_dt,1,p.energy_limit_J,scale,wall_scales);
                if (second.state==HeatRunState::Complete)
                    second.accepted.insert(second.accepted.begin(),first.accepted.front());
                return second;
            }();
            if (fine.state==HeatRunState::EnergyLimit) row.decision=AdaptiveHeatDecision3D::EnergyLimit;
            if (fine.state==HeatRunState::Complete) {
                long double delta=0;
                for (std::size_t c=0;c<out.temperature_K.size();++c)
                    delta=std::max(delta,std::abs(static_cast<long double>(fine.temperature_K[c])-coarse.temperature_K[c]));
                const auto error=delta/divisor;
                row.estimated_error_K=checked(error);
                if (error<=p.local_error_limit_K) {
                    row.decision=AdaptiveHeatDecision3D::Accepted;
                    fine.accepted[0].time_s=middle;
                    fine.accepted[1].time_s=end;
                    out.accepted_substeps.insert(out.accepted_substeps.end(),fine.accepted.begin(),fine.accepted.end());
                    out.temperature_K=std::move(fine.temperature_K);
                    out.time_s=end;
                    proposed=std::clamp(error<=p.local_error_limit_K*growth_threshold
                                        ? (dt>=p.max_step_s/2?p.max_step_s:2*dt):dt,
                                        p.min_step_s,p.max_step_s);
                } else {
                    row.decision=AdaptiveHeatDecision3D::TemperatureError;
                }
            }
        }
        out.attempts.push_back(row);
        if (row.decision!=AdaptiveHeatDecision3D::Accepted) {
            // A short remainder may land on the requested endpoint or a
            // source switch; a rejected remainder must not circumvent min dt.
            if (requested<=p.min_step_s) {
                out.state=AdaptiveHeatStop3D::MinimumStep;
                break;
            }
            proposed=std::max(half,p.min_step_s);
            if (proposed>=requested) {
                out.state=AdaptiveHeatStop3D::TimeResolution;
                break;
            }
        }
    }
    return out;
}

} // namespace toxal::fvm
