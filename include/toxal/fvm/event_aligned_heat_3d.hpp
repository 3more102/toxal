#pragma once

#include "toxal/fvm/transient_heat_3d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace toxal::fvm {

// Fixed native BE/CN steps clipped to every declared load discontinuity.
// horizon = nominal.dt_s * nominal.steps; nominal.dt_s is also the maximum
// permitted represented step width. This is not an adaptive accuracy control.
struct EventAlignedHeat3DProblem {
    TransientHeat3DProblem nominal;
    std::size_t max_accepted_steps{10000};
};
enum class EventAlignedHeatStop3D {Complete,StepBudget,TimeResolution,NativeRejection};
struct EventAlignedHeatStep3D {
    double start_s{},end_s{},duration_s{},source_scale{},shared_flux_scale{};
    std::array<std::optional<double>,6> face_flux_scales{};
    HeatStepEnergy3D energy;
};
struct EventAlignedHeat3DResult {
    EventAlignedHeatStop3D state{EventAlignedHeatStop3D::Complete};
    HeatRunState native_state{HeatRunState::Complete};
    double time_s{};
    std::vector<double> temperature_K;
    std::vector<EventAlignedHeatStep3D> accepted;
    std::optional<HeatStepEnergy3D> rejected_energy;
    std::size_t factor_builds{},multigrid_hierarchy_builds{};
};

// Each one-step native call rebuilds its solver setup. This simple isolated
// scheduler prioritizes correct forcing chronology, not amortized factor reuse.
[[nodiscard]] inline EventAlignedHeat3DResult solve_event_aligned_heat_3d(
    const EventAlignedHeat3DProblem& problem,const linalg::SolverOptions& options={}) {
    const auto& p=problem.nominal;
    if (!std::isfinite(p.dt_s)||p.dt_s<=0||p.steps==0||
        p.steps==std::numeric_limits<std::size_t>::max()||problem.max_accepted_steps==0)
        throw std::invalid_argument("Invalid event-aligned fixed heat horizon or budget.");
    const auto horizon=p.dt_s*static_cast<double>(p.steps);
    if (!std::isfinite(horizon)||horizon<=0)
        throw std::invalid_argument("Invalid event-aligned fixed heat horizon.");
    const auto validate=[&](const std::vector<HeatSourceSegment3D>& schedule) {
        if (!schedule.empty()&&schedule.front().start_s!=0.)
            throw std::invalid_argument("Event-aligned heat schedule must start at zero.");
        double last=-1.;
        for(const auto& segment:schedule){
            if(!std::isfinite(segment.start_s)||segment.start_s<=last||
               segment.start_s>=horizon||!std::isfinite(segment.scale)||segment.scale<0.)
                throw std::invalid_argument("Invalid event-aligned heat schedule segment.");
            last=segment.start_s;
        }
    };
    validate(p.source_schedule);validate(p.outward_flux_schedule);
    for(std::size_t f=0;f<6;++f){
        validate(p.face_outward_flux_schedule[f]);
        if(!p.face_outward_flux_schedule[f].empty()&&p.spatial.boundary[f].kind!=HeatBoundaryKind::OutwardFlux)
            throw std::invalid_argument("Event-aligned override needs prescribed outward flux.");
    }
    EventAlignedHeat3DResult out;
    out.temperature_K=p.initial_temperature_K;
    while(out.time_s<horizon){
        if(out.accepted.size()==problem.max_accepted_steps){out.state=EventAlignedHeatStop3D::StepBudget;break;}
        double stop=horizon;
        const auto scale=[&](const std::vector<HeatSourceSegment3D>& s) {
            if(s.empty())return 1.;
            auto next=std::upper_bound(s.begin(),s.end(),out.time_s,
                [](double t,const HeatSourceSegment3D& segment){return t<segment.start_s;});
            if(next!=s.end())stop=std::min(stop,next->start_s);
            return (next-1)->scale;
        };
        const auto src=scale(p.source_schedule),flux=scale(p.outward_flux_schedule);
        std::array<std::optional<double>,6> face;
        for(std::size_t f=0;f<6;++f)if(!p.face_outward_flux_schedule[f].empty())
            face[f]=scale(p.face_outward_flux_schedule[f]);
        // Split the remaining segment evenly instead of taking a greedy step
        // that may leave a microscopic tail just before the next event.
        const long double remaining=static_cast<long double>(stop)-out.time_s;
        const auto parts=std::ceil(remaining/p.dt_s);
        const auto suggested=parts>1 && std::isfinite(parts)
            ? static_cast<double>(remaining/parts) : std::min(p.dt_s,static_cast<double>(remaining));
        double end=remaining<=p.dt_s?stop:std::min(stop,out.time_s+suggested);
        // A rounded addition may produce a width slightly above the cap.
        // Moving one representable endpoint back preserves the hard cap.
        if(end-out.time_s>p.dt_s)end=std::nextafter(end,out.time_s);
        const auto dt=end-out.time_s;
        if(!(end>out.time_s)||!std::isfinite(dt)||dt>p.dt_s){
            out.state=EventAlignedHeatStop3D::TimeResolution;break;
        }
        auto one=p;one.dt_s=dt;one.steps=1;one.initial_temperature_K=out.temperature_K;
        one.source_schedule={{0.,src}};one.outward_flux_schedule={{0.,flux}};
        for(std::size_t f=0;f<6;++f)
            one.face_outward_flux_schedule[f]=face[f]?std::vector<HeatSourceSegment3D>{{0.,*face[f]}}:std::vector<HeatSourceSegment3D>{};
        auto r=solve_transient_heat_3d(one,options);
        const auto add_counts=[](std::size_t a,std::size_t b){
            if(b>std::numeric_limits<std::size_t>::max()-a)throw std::overflow_error("Event heat setup count.");
            return a+b;
        };
        out.factor_builds=add_counts(out.factor_builds,r.factor_builds);
        out.multigrid_hierarchy_builds=add_counts(out.multigrid_hierarchy_builds,r.multigrid_hierarchy_builds);
        if(r.state!=HeatRunState::Complete){
            out.state=EventAlignedHeatStop3D::NativeRejection;out.native_state=r.state;
            if(r.rejected_energy){out.rejected_energy=r.rejected_energy;out.rejected_energy->time_s=end;}
            break;
        }
        if(r.accepted.size()!=1)throw std::logic_error("Event-aligned fixed step did not return one accepted row.");
        auto energy=r.accepted.front();energy.time_s=end;
        out.accepted.push_back({out.time_s,end,dt,src,flux,face,energy});
        out.time_s=end;out.temperature_K=std::move(r.temperature_K);
    }
    return out;
}
} // namespace toxal::fvm
