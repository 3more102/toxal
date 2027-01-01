#include "toxal/linalg/scheduled_driven_graph.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
namespace toxal::linalg {
DrivenGraphScheduleResult propagate_driven_graph_schedule(
 std::span<const DrivenGraphSegment> segments,std::span<const double> initial,const DrivenGraphScheduleOptions& o){
 using W=long double;DrivenGraphScheduleResult r;
 const auto n=initial.size();
 if(!n||n>200000||segments.empty()||!o.maximum_segments||!o.maximum_total_slices||!o.maximum_total_operator_work||
   !o.segment_solver.maximum_slices||o.segment_solver.maximum_slices>100000||
   !o.segment_solver.maximum_terms_per_slice||o.segment_solver.maximum_terms_per_slice>4096||
   !o.segment_solver.maximum_operator_work||!(o.segment_solver.truncation_relative_tolerance>0&&o.segment_solver.truncation_relative_tolerance<1)||
   !(o.maximum_temperature_truncation_estimate>=0)||!(o.maximum_sink_truncation_estimate>=0)||
   !std::isfinite(o.maximum_temperature_truncation_estimate)||!std::isfinite(o.maximum_sink_truncation_estimate))
   throw std::invalid_argument("Invalid driven graph schedule input or limits");
 if(segments.size()>o.maximum_segments){r.status=DrivenGraphScheduleStatus::SegmentBudget;return r;}
 for(double x:initial)if(!std::isfinite(x))throw std::invalid_argument("Invalid initial graph field");
 for(const auto& s:segments){
  if(s.capacities.size()!=n||s.sink.size()!=n||s.source_power.size()!=n||!std::isfinite(s.duration)||s.duration<0)
   throw std::invalid_argument("Invalid driven graph segment dimensions or duration");
  for(double c:s.capacities)if(!(c>0)||!std::isfinite(c))throw std::invalid_argument("Invalid segment capacity");
 }
 std::vector<double> u(initial.begin(),initial.end());std::vector<DrivenGraphSegmentLedger> ledger;
 const auto energy=[&](std::span<const double> c){W z=0;for(std::size_t i=0;i<n;++i)z+=W(c[i])*u[i];return z;};
 W initial_energy=energy(segments.front().capacities),injected=0,sink_energy=0,jump_defect=0,temp_error=0,sink_error=0;
 auto cast=[](W a){return static_cast<double>(a);};
 auto estimate=[](W a){if(a==0)return 0.;return std::nextafter(static_cast<double>(a),std::numeric_limits<double>::infinity());};
 const auto map_status=[](PassiveGraphStatus s){switch(s){
  case PassiveGraphStatus::Converged:return DrivenGraphScheduleStatus::Converged;
  case PassiveGraphStatus::SliceBudget:return DrivenGraphScheduleStatus::SliceBudget;
  case PassiveGraphStatus::TermBudget:return DrivenGraphScheduleStatus::TermBudget;
  case PassiveGraphStatus::WorkBudget:return DrivenGraphScheduleStatus::WorkBudget;
  default:return DrivenGraphScheduleStatus::Unrepresentable;
 }};
 for(std::size_t k=0;k<segments.size();++k){
  const auto& seg=segments[k];const auto& before=k?segments[k-1].capacities:seg.capacities;
  auto e_before=energy(before);W amplification=0;
  for(std::size_t i=0;i<n;++i){
   const W ratio=W(before[i])/seg.capacities[i];if(!(ratio>0)||!std::isfinite(ratio))return r;
   amplification=std::max(amplification,ratio);double z=cast(W(u[i])*ratio);
   if(!std::isfinite(z))return r;
   u[i]=z;
  }
  temp_error*=amplification;
  const W e_after=energy(seg.capacities);const W defect=e_after-e_before;jump_defect+=defect;
  // Zero-duration segments can still change capacity and must validate their
  // model inputs; allow a zero remaining slice/operator budget only for zero time.
  if(seg.duration>0&&r.slices==o.maximum_total_slices){r.status=DrivenGraphScheduleStatus::SliceBudget;return r;}
  if(seg.duration>0&&r.operator_work==o.maximum_total_operator_work){r.status=DrivenGraphScheduleStatus::WorkBudget;return r;}
  auto opts=o.segment_solver;
  opts.maximum_slices=std::max<std::size_t>(1,std::min(opts.maximum_slices,o.maximum_total_slices-r.slices));
  opts.maximum_operator_work=std::max<std::size_t>(1,std::min(opts.maximum_operator_work,o.maximum_total_operator_work-r.operator_work));
  auto a=propagate_driven_passive_graph(seg.capacities,seg.sink,seg.links,u,seg.source_power,seg.duration,opts);
  if(a.status!=PassiveGraphStatus::Converged){r.status=map_status(a.status);return r;}
  // Native inner operator applies one 2*n+2*edges work block per term
  // after its initial term in each slice.
  const auto per=2*n+2*seg.links.size();
  if(a.terms<a.slices||(a.terms-a.slices)>(o.maximum_total_operator_work-r.operator_work)/per){r.status=DrivenGraphScheduleStatus::WorkBudget;return r;}
  r.operator_work+=(a.terms-a.slices)*per;r.slices+=a.slices;r.terms+=a.terms;
  W S=0;for(double s:seg.sink)S+=s;
  sink_error+=W(seg.duration)*S*temp_error+a.sink_energy_truncation_estimate;
  temp_error+=a.temperature_truncation_estimate;
  if(!std::isfinite(sink_error)||!std::isfinite(temp_error))return r;
  if(temp_error>o.maximum_temperature_truncation_estimate||sink_error>o.maximum_sink_truncation_estimate){
   r.status=DrivenGraphScheduleStatus::EstimateBudget;return r;
  }
  injected+=a.injected_energy;sink_energy+=a.sink_energy;u=std::move(a.field);
  DrivenGraphSegmentLedger row{seg.duration,cast(e_before),cast(e_after),cast(defect),a.weighted_energy_final,
   a.injected_energy,a.sink_energy,estimate(temp_error),estimate(sink_error),a.slices,a.terms};
  for(double z:{row.energy_before_jump,row.energy_after_jump,row.jump_defect,row.energy_final,row.injected,row.sink_integral,row.cumulative_temperature_truncation_estimate,row.cumulative_sink_truncation_estimate})if(!std::isfinite(z))return r;
  ledger.push_back(row);++r.completed_segments;
 }
 const W final_energy=energy(segments.back().capacities);
 r.initial_energy=cast(initial_energy);r.final_energy=cast(final_energy);r.injected_energy=cast(injected);r.sink_energy=cast(sink_energy);
 r.capacity_jump_defect=cast(jump_defect);r.balance_defect=cast(initial_energy+injected-sink_energy+jump_defect-final_energy);
 r.temperature_truncation_estimate=estimate(temp_error);r.sink_energy_truncation_estimate=estimate(sink_error);
 for(double z:{r.initial_energy,r.final_energy,r.injected_energy,r.sink_energy,r.capacity_jump_defect,r.balance_defect,r.temperature_truncation_estimate,r.sink_energy_truncation_estimate})if(!std::isfinite(z))return r;
 r.field=std::move(u);r.ledger=std::move(ledger);r.status=DrivenGraphScheduleStatus::Converged;return r;
}
}
