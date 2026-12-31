#include "toxal/physics/adaptive_stationary_electrothermal_3d.hpp"
#include "../fem/adaptive_diffusion_internal.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::physics {
namespace {
using W=long double;
void validate_tolerance(const AdaptiveElectrothermalTolerance3D& t,const fem::ScalarDiffusion3DProblem& p){
    if(!std::isfinite(t.absolute_tolerance)||t.absolute_tolerance<0||
       !std::isfinite(t.relative_tolerance)||t.relative_tolerance<0||
       t.relative_tolerance>1||(t.absolute_tolerance==0&&t.relative_tolerance==0))
        throw std::invalid_argument("invalid dual-field indicator tolerance");
    if(t.scaling!=fem::DiffusionResidualScaling3D::Unweighted&&t.scaling!=fem::DiffusionResidualScaling3D::CellwiseScalarEnergy)
        throw std::invalid_argument("invalid adaptive electrothermal scaling");
    if(t.scaling==fem::DiffusionResidualScaling3D::CellwiseScalarEnergy&&
       (p.cell_diffusivity.empty()||p.diffusivity||p.diffusivity_tensor||!p.cell_diffusivity_tensors.empty()))
        throw std::invalid_argument("energy-scaled dual field requires scalar cellwise coefficient");
}
double target(double initial,const AdaptiveElectrothermalTolerance3D& t){
    const double v=std::max(t.absolute_tolerance,t.relative_tolerance*initial);
    if(!std::isfinite(v))throw std::overflow_error("dual-field target overflow");
    return v;
}
double ratio_to_target(double indicator,double threshold){
    if(threshold==0)return indicator==0?0:std::numeric_limits<double>::infinity();
    return indicator/threshold;
}
double bulk_fraction(const fem::DiffusionResidualIndicators3D& indicators,const std::vector<size_t>& marks){
    if(marks.empty()||indicators.total_error==0)return 0;
    W sum=0;
    for(auto i:marks){const W v=static_cast<W>(indicators.element_errors.at(i))/indicators.total_error;sum+=v*v;}
    return static_cast<double>(sum);
}
std::vector<W> volumes(const fem::TetrahedralMesh3D& mesh){
    std::vector<W> v;v.reserve(mesh.elements.size());
    for(size_t i=0;i<mesh.elements.size();i++){
        const auto g=fem::evaluate_tetrahedron_p1_physical_gradients_3d(mesh,i);
        v.push_back(std::abs(static_cast<W>(g.signed_jacobian_determinant))/6);
    }
    return v;
}
double source_defect(const std::vector<double>& source,const std::vector<double>& transferred,
                     const std::vector<W>& coarse,const std::vector<W>& child,
                     const std::vector<size_t>& parents){
    if(source.empty()){
        if(!transferred.empty())throw std::logic_error("unexpected dual-field cell source after transfer");
        return 0;
    }
    if(source.size()!=coarse.size()||transferred.size()!=child.size()||parents.size()!=child.size())
        throw std::logic_error("dual-field cell-source shape mismatch");
    std::vector<W> child_power(coarse.size(),0);
    for(size_t j=0;j<child.size();j++)child_power[parents[j]]+=static_cast<W>(transferred[j])*child[j];
    W defect=0,scale=0;
    // Sum absolute per-parent differences: signed cancellation cannot hide
    // loss of distributed conserved cell source.
    for(size_t i=0;i<source.size();i++){
        const W original=static_cast<W>(source[i])*coarse[i];
        defect+=std::abs(child_power[i]-original);scale+=std::abs(original);
    }
    if(scale==0)return defect==0?0:std::numeric_limits<double>::infinity();
    return static_cast<double>(defect/scale);
}
}
AdaptiveStationaryElectrothermalResult3D solve_adaptive_stationary_electrothermal_3d(
    const Electrothermal3DProblem& problem,const AdaptiveStationaryElectrothermalOptions3D& options,
    const linalg::SolverOptions& electrical_options,const linalg::SolverOptions& thermal_options){
    validate_tolerance(options.electrical,problem.electrical);
    validate_tolerance(options.thermal,problem.thermal);
    if(!std::isfinite(options.dorfler_theta)||options.dorfler_theta<=0||options.dorfler_theta>1||
       !options.maximum_nodes||!options.maximum_elements||options.maximum_refinements>1000||
       (options.allow_budget_limited_marking&&(!options.maximum_budget_probes||options.maximum_budget_probes>4096))||
       problem.electrical.mesh.nodes.size()>options.maximum_nodes||
       problem.electrical.mesh.elements.size()>options.maximum_elements)
        throw std::invalid_argument("invalid dual-field refinement budget or marking angle");
    AdaptiveStationaryElectrothermalResult3D out{};
    out.final_problem=problem;
    auto solve_estimate=[&]{
        out.final_solution=solve_one_way_electrothermal_3d(out.final_problem,electrical_options,thermal_options);
        const auto exterior=fem::extract_boundary_faces_3d(out.final_problem.electrical.mesh);
        out.electrical_indicators=fem::detail::estimate_adaptive_diffusion_state_3d(
            out.final_problem.electrical,out.final_solution.electrical_solution,exterior,options.electrical.scaling);
        // Residual field contains newly solved Joule heat, not base source alone.
        out.thermal_indicators=fem::detail::estimate_adaptive_diffusion_state_3d(
            out.final_solution.heated_thermal_problem,out.final_solution.thermal_solution,exterior,options.thermal.scaling);
    };
    solve_estimate();
    out.electrical_initial_indicator=out.electrical_indicators.total_error;
    out.thermal_initial_indicator=out.thermal_indicators.total_error;
    out.electrical_target_indicator=target(out.electrical_initial_indicator,options.electrical);
    out.thermal_target_indicator=target(out.thermal_initial_indicator,options.thermal);
    for(size_t cycle=0;;++cycle){
        const auto& mesh=out.final_problem.electrical.mesh;
        AdaptiveElectrothermalCycle3D s{};
        s.nodes=mesh.nodes.size();s.elements=mesh.elements.size();
        s.electrical_indicator=out.electrical_indicators.total_error;s.thermal_indicator=out.thermal_indicators.total_error;
        s.electrical_indicator_over_target=ratio_to_target(s.electrical_indicator,out.electrical_target_indicator);
        s.thermal_indicator_over_target=ratio_to_target(s.thermal_indicator,out.thermal_target_indicator);
        s.joule_power_watts=out.final_solution.total_joule_power_watts;
        s.electrical_current_balance_defect_A=fem::evaluate_diffusion_energy_balance_3d(
            out.final_problem.electrical,out.final_solution.electrical_solution.values).signed_balance_defect;
        s.thermal_energy_balance_defect_W=out.final_solution.thermal_balance.signed_balance_defect;
        const bool fail_e=s.electrical_indicator>out.electrical_target_indicator;
        const bool fail_t=s.thermal_indicator>out.thermal_target_indicator;
        if(!fail_e&&!fail_t){
            out.joint_tolerance_satisfied=true;out.stop_reason=AdaptiveStationaryElectrothermalStop3D::JointToleranceSatisfied;
            out.cycles.push_back(s);return out;
        }
        if(cycle>=options.maximum_refinements){
            out.stop_reason=AdaptiveStationaryElectrothermalStop3D::MaximumRefinements;out.cycles.push_back(s);return out;
        }
        std::vector<size_t> e,t;
        if(fail_e)e=fem::mark_dorfler_elements_3d(out.electrical_indicators.element_errors,options.dorfler_theta);
        if(fail_t)t=fem::mark_dorfler_elements_3d(out.thermal_indicators.element_errors,options.dorfler_theta);
        s.electrical_marked=e.size();s.thermal_marked=t.size();
        s.electrical_bulk_fraction=bulk_fraction(out.electrical_indicators,e);
        s.thermal_bulk_fraction=bulk_fraction(out.thermal_indicators,t);
        if((!e.empty()&&s.electrical_bulk_fraction+1e-12<options.dorfler_theta)||
           (!t.empty()&&s.thermal_bulk_fraction+1e-12<options.dorfler_theta))
            throw std::logic_error("dual-field Dörfler fraction inconsistent");
        e.insert(e.end(),t.begin(),t.end());std::sort(e.begin(),e.end());e.erase(std::unique(e.begin(),e.end()),e.end());s.union_marked=e.size();
        if(e.empty()){out.stop_reason=AdaptiveStationaryElectrothermalStop3D::NoMark;out.cycles.push_back(s);return out;}
        auto counts=fem::measure_adaptive_refinement_3d(mesh,e);
        s.requested_union_marked=e.size();s.requested_nodes=counts.nodes;s.requested_elements=counts.elements;
        s.proposed_nodes=counts.nodes;s.proposed_elements=counts.elements;
        const auto fits=[&](auto c){return c.nodes<=options.maximum_nodes&&c.elements<=options.maximum_elements;};
        if(!fits(counts)){
            if(!options.allow_budget_limited_marking){
                out.stop_reason=AdaptiveStationaryElectrothermalStop3D::MeshBudgetReached;out.cycles.push_back(s);return out;
            }
            s.budget_limited=true;
            // Rank only the requested union, with dimensionless contributions
            // of failing fields. Exact closure counts decide each inclusion;
            // no assumption of monotone child count or local edge estimate.
            auto normalized=[&](const auto& indicator,size_t id){
                if(indicator.total_error==0)return W{0};
                const W r=static_cast<W>(indicator.element_errors.at(id))/indicator.total_error;return r*r;
            };
            std::vector<std::pair<W,size_t>> rank;
            for(auto id:e)rank.push_back({(fail_e?normalized(out.electrical_indicators,id):0)+
                                           (fail_t?normalized(out.thermal_indicators,id):0),id});
            std::sort(rank.begin(),rank.end(),[](auto a,auto b){return a.first!=b.first?a.first>b.first:a.second<b.second;});
            std::vector<size_t> chosen;
            for(auto [score,id]:rank){
                (void)score;
                if(s.budget_probes==options.maximum_budget_probes){s.budget_search_exhausted=true;break;}
                chosen.push_back(id);
                const auto measured=fem::measure_adaptive_refinement_3d(mesh,chosen);++s.budget_probes;
                if(fits(measured))counts=measured;else chosen.pop_back();
            }
            if(chosen.empty()){
                out.stop_reason=s.budget_search_exhausted?AdaptiveStationaryElectrothermalStop3D::BudgetSearchLimit
                                                        :AdaptiveStationaryElectrothermalStop3D::MeshBudgetReached;
                out.cycles.push_back(s);return out;
            }
            std::sort(chosen.begin(),chosen.end());e=std::move(chosen);
            s.union_marked=e.size();s.proposed_nodes=counts.nodes;s.proposed_elements=counts.elements;
        }
        s.accepted_electrical_bulk_fraction=bulk_fraction(out.electrical_indicators,e);
        s.accepted_thermal_bulk_fraction=bulk_fraction(out.thermal_indicators,e);
        const auto exterior=fem::extract_boundary_faces_3d(mesh);
        auto refined=fem::refine_tetrahedra_adaptively_3d(mesh,e,exterior);
        if(refined.mesh.nodes.size()!=counts.nodes||refined.mesh.elements.size()!=counts.elements)
            throw std::logic_error("dual-field refinement count prediction mismatch");
        auto old_v=volumes(mesh),new_v=volumes(refined.mesh);
        std::vector<W> child_sum(old_v.size(),0);
        for(size_t j=0;j<new_v.size();j++)child_sum[refined.parent_elements[j]]+=new_v[j];
        for(size_t j=0;j<old_v.size();j++)s.max_relative_parent_volume_defect=std::max(s.max_relative_parent_volume_defect,
            static_cast<double>(std::abs(child_sum[j]-old_v[j])/old_v[j]));
        if(s.max_relative_parent_volume_defect>1e-9)
            throw std::runtime_error("dual-field refinement failed parent-volume transfer audit");
        AdaptiveElectrothermalTransfer3D transfer{};
        transfer.coarse_nodes=mesh.nodes.size();transfer.coarse_elements=mesh.elements.size();
        transfer.parent_elements=refined.parent_elements;transfer.marked_elements=e;transfer.midpoint_parent_edges=refined.midpoint_parent_edges;
        transfer.transferred_electrical_values=fem::prolongate_p1_refined_3d(refined,out.final_solution.electrical_solution.values);
        transfer.transferred_thermal_values=fem::prolongate_p1_refined_3d(refined,out.final_solution.thermal_solution.values);
        // Both original base problems transferred; never carry over the old
        // Joule-added thermal problem into a new recomputation.
        auto electrical=fem::detail::transfer_adaptive_diffusion_problem_3d(out.final_problem.electrical,refined,exterior);
        auto thermal=fem::detail::transfer_adaptive_diffusion_problem_3d(out.final_problem.thermal,refined,exterior);
        const auto old_joule_witness=fem::prolongate_cellwise_constant_refined_3d(refined,out.final_solution.joule_density);
        s.electrical_cell_source_transfer_relative_defect=source_defect(out.final_problem.electrical.cell_source,electrical.cell_source,old_v,new_v,refined.parent_elements);
        s.thermal_base_cell_source_transfer_relative_defect=source_defect(out.final_problem.thermal.cell_source,thermal.cell_source,old_v,new_v,refined.parent_elements);
        s.coarse_joule_transfer_relative_defect=source_defect(out.final_solution.joule_density,old_joule_witness,old_v,new_v,refined.parent_elements);
        if(std::max({s.electrical_cell_source_transfer_relative_defect,s.thermal_base_cell_source_transfer_relative_defect,
                     s.coarse_joule_transfer_relative_defect})>1e-9)
            throw std::runtime_error("dual-field refinement failed cell-source transfer audit");
        out.final_problem={std::move(electrical),std::move(thermal)};
        out.last_transfer=std::move(transfer);s.refined=true;out.cycles.push_back(s);
        solve_estimate();
    }
}
}
