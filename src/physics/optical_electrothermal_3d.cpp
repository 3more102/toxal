#include "toxal/physics/optical_electrothermal_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace toxal::physics {
namespace {
void positive(double x){if(!(x>0.)||!std::isfinite(x))throw std::invalid_argument("Optical electrothermal requires positive finite parameters.");}
double checked(long double x) {
    const auto y=static_cast<double>(x);
    if(!std::isfinite(y))throw std::overflow_error("Optical electrothermal finite arithmetic exceeded.");
    return y;
}
void validate(const OpticalElectrothermal3DProblem& p,const OpticalElectrothermal3DOptions& o) {
    positive(o.relaxation);positive(o.temperature_tolerance_K);positive(o.conductivity_relative_tolerance);
    positive(o.minimum_conductivity_factor);positive(o.maximum_conductivity_factor);
    positive(o.audit_relative_tolerance);positive(o.audit_absolute_current_A);positive(o.audit_absolute_power_W);
    positive(p.reference_temperature_K);
    if(o.relaxation>1||o.minimum_conductivity_factor>1||o.maximum_conductivity_factor<1||
       o.minimum_conductivity_factor>=o.maximum_conductivity_factor||o.audit_relative_tolerance>1e-2||
       o.max_iterations==0||o.max_iterations>10000)
        throw std::invalid_argument("Optical electrothermal options invalid.");
    const auto& e=p.electrical;const auto& t=p.thermal;
    if(e.mesh.nodes.size()!=t.mesh.nodes.size()||e.mesh.elements!=t.mesh.elements)
        throw std::invalid_argument("Optical electrothermal requires identical mesh ordering.");
    for(std::size_t i=0;i<e.mesh.nodes.size();++i) {
        const auto a=e.mesh.nodes[i],b=t.mesh.nodes[i];
        if(a.x!=b.x||a.y!=b.y||a.z!=b.z)
            throw std::invalid_argument("Optical electrothermal requires identical mesh coordinates.");
    }
    e.mesh.validate();t.mesh.validate();
    const auto nc=e.mesh.elements.size();
    if(e.cell_diffusivity.size()!=nc||e.diffusivity||e.diffusivity_tensor||!e.cell_diffusivity_tensors.empty()||
       e.source||!e.cell_source.empty()||!e.neumann_faces.empty()||!e.robin_faces.empty()||
       !e.dirichlet_faces.empty()||e.dirichlet_constraints.empty())
        throw std::invalid_argument("Optical electrothermal electrical input requires source-free cellwise DC and nodal Dirichlet.");
    if(t.cell_diffusivity.size()!=nc||t.diffusivity||t.diffusivity_tensor||!t.cell_diffusivity_tensors.empty()||
       t.source||(!t.cell_source.empty()&&t.cell_source.size()!=nc))
        throw std::invalid_argument("Optical electrothermal thermal input requires cellwise scalar material/base source.");
    for(double x:e.cell_diffusivity)positive(x);
    for(double x:t.cell_diffusivity)positive(x);
    for(double x:t.cell_source)if(!std::isfinite(x))throw std::invalid_argument("Nonfinite base heat.");
    if(!p.conductivity_relative_slope_per_K.empty()&&p.conductivity_relative_slope_per_K.size()!=nc)
        throw std::invalid_argument("Optical electrothermal conductivity slope extent mismatch.");
    for(double x:p.conductivity_relative_slope_per_K)
        if(!std::isfinite(x))throw std::invalid_argument("Nonfinite conductivity slope.");
    std::vector<bool> fixed(e.mesh.nodes.size());
    for(const auto& c:e.dirichlet_constraints) {
        if(c.node>=fixed.size()||fixed[c.node]||!std::isfinite(c.value))
            throw std::invalid_argument("Optical electrothermal electrical nodal constraint invalid.");
        fixed[c.node]=true;
    }
}
bool law(const OpticalElectrothermal3DProblem& p,const OpticalElectrothermal3DOptions& o,
         std::span<const double> T,std::vector<double>& sigma) {
    sigma=p.electrical.cell_diffusivity;
    for(double x:T)if(!(x>0.)||!std::isfinite(x))return false;
    if(p.conductivity_relative_slope_per_K.empty())return true;
    for(std::size_t e=0;e<sigma.size();++e) {
        long double avg=0.;
        for(auto i:p.electrical.mesh.elements[e])avg+=static_cast<long double>(T[i])/4.;
        const long double f=1.+static_cast<long double>(p.conductivity_relative_slope_per_K[e])*(avg-p.reference_temperature_K);
        if(!std::isfinite(f)||f<o.minimum_conductivity_factor||f>o.maximum_conductivity_factor)
            return false;
        const auto y=static_cast<double>(static_cast<long double>(sigma[e])*f);
        if(!(y>0)||!std::isfinite(y))return false;
        sigma[e]=y;
    }
    return true;
}
double base_power(const fem::ScalarDiffusion3DProblem& t) {
    if(t.cell_source.empty())return 0.;
    long double sum=0.;
    for(std::size_t i=0;i<t.mesh.elements.size();++i) {
        const auto g=fem::evaluate_tetrahedron_p1_physical_gradients_3d(t.mesh,i);
        sum+=std::abs(static_cast<long double>(g.signed_jacobian_determinant))/6.*t.cell_source[i];
    }
    return checked(sum);
}
OpticalElectrothermal3DLedger ledger(
    const fem::ScalarDiffusion3DProblem& e,const DCJouleHeating3DResult& dc,
    const CartesianOpticalTetraHeat3D& optical,double base,
    const fem::DiffusionEnergyBalance3D& thermal,const OpticalElectrothermal3DOptions& o) {
    OpticalElectrothermal3DLedger r;
    std::vector<long double> reaction(e.mesh.nodes.size());
    for(std::size_t i=0;i<e.mesh.elements.size();++i) {
        const auto g=fem::evaluate_tetrahedron_p1_physical_gradients_3d(e.mesh,i);
        const long double vol=std::abs(static_cast<long double>(g.signed_jacobian_determinant))/6.;
        const auto J=dc.current_density[i];
        const auto cell=e.mesh.elements[i];
        for(unsigned a=0;a<4;++a)
            reaction[cell[a]]-=vol*(static_cast<long double>(g.gradients[a][0])*J.x+
                static_cast<long double>(g.gradients[a][1])*J.y+
                static_cast<long double>(g.gradients[a][2])*J.z);
    }
    std::vector<bool> fixed(reaction.size());
    long double cur=0.,abs_cur=0.,power=0.;
    for(const auto& c:e.dirichlet_constraints) {
        const long double i=-reaction[c.node],w=-i*c.value;
        fixed[c.node]=true;cur+=i;abs_cur+=std::abs(i);power+=w;
        r.terminals.push_back({c.node,c.value,checked(i),checked(w)});
    }
    for(std::size_t i=0;i<reaction.size();++i)if(!fixed[i])
        r.max_free_current_residual_A=std::max(r.max_free_current_residual_A,checked(std::abs(reaction[i])));
    r.total_terminal_outward_current_A=checked(cur);r.sum_abs_terminal_current_A=checked(abs_cur);
    r.terminal_input_power_W=checked(power);r.joule_power_W=dc.total_joule_power_watts;
    r.terminal_minus_joule_W=checked(power-r.joule_power_W);
    r.optical_absorbed_W=optical.cartesian.absorbed_W;
    r.optical_deposited_W=optical.tetrahedral.deposited_power_W;
    r.base_generated_W=base;
    r.expected_generated_W=checked(static_cast<long double>(base)+r.joule_power_W+r.optical_deposited_W);
    r.thermal_generated_W=thermal.generated_heat;
    r.source_partition_defect_W=checked(static_cast<long double>(thermal.generated_heat)-r.expected_generated_W);
    r.thermal_balance=thermal;
    const long double current_tol=o.audit_absolute_current_A+o.audit_relative_tolerance*abs_cur;
    const long double dc_tol=o.audit_absolute_power_W+o.audit_relative_tolerance*
        std::max(std::abs(power),static_cast<long double>(r.joule_power_W));
    const long double optical_tol=o.audit_absolute_power_W+o.audit_relative_tolerance*
        std::max(r.optical_absorbed_W,r.optical_deposited_W);
    const long double sumscale=std::abs(static_cast<long double>(base))+r.joule_power_W+r.optical_deposited_W+
        std::abs(static_cast<long double>(thermal.neumann_outward_heat))+
        std::abs(static_cast<long double>(thermal.robin_outward_heat))+
        std::abs(static_cast<long double>(thermal.constraint_outward_heat));
    const long double thermal_tol=o.audit_absolute_power_W+o.audit_relative_tolerance*sumscale;
    if(std::abs(cur)>current_tol||r.max_free_current_residual_A>current_tol||
       std::abs(r.terminal_minus_joule_W)>dc_tol||power < -dc_tol||
       std::abs(r.optical_absorbed_W-r.optical_deposited_W)>optical_tol||
       std::abs(r.source_partition_defect_W)>thermal_tol||
       std::abs(thermal.signed_balance_defect)>thermal_tol||thermal.max_free_equation_residual>thermal_tol)
        throw std::runtime_error("Optical electrothermal KCL/power/source audit failed.");
    return r;
}
}
OpticalElectrothermal3DResult solve_optical_electrothermal_3d(
    const OpticalElectrothermal3DProblem& p,const OpticalElectrothermal3DOptions& o,
    const linalg::SolverOptions& electrical_options,const linalg::SolverOptions& thermal_options) {
    validate(p,o);
    OpticalElectrothermal3DResult out;
    out.optical=project_cartesian_optical_tetra_heat_3d(p.optical_heat_cells,p.optical_planes_m,
        p.optical_relative_permittivity,p.illumination,p.thermal.mesh);
    auto t=p.thermal;t.require_anchored_components=true;
    auto e=p.electrical;e.require_anchored_components=true;
    const double base=base_power(t);
    const bool feedback=std::any_of(p.conductivity_relative_slope_per_K.begin(),
        p.conductivity_relative_slope_per_K.end(),[](double b){return b!=0.;});
    std::vector<double> T(t.mesh.nodes.size(),p.reference_temperature_K);
    if(feedback){
        // Initialize using the exact already-deposited optical load and
        // existing base heat, not an arbitrary thermal gauge.
        const auto initial=fem::solve_scalar_diffusion_3d_with_assembled_load(t,
            out.optical.tetrahedral.nodal_load_W,thermal_options);
        if(!initial.linear_solver.converged)
            throw std::runtime_error("Optical electrothermal initial optical-only heat solve failed.");
        T=initial.values;
    }
    std::vector<double> sigma;
    if(!law(p,o,T,sigma))
        throw std::invalid_argument("Optical electrothermal initial temperature violates conductivity bounds.");
    out.status=OpticalElectrothermal3DStatus::IterationLimit;
    for(std::size_t i=0;i<o.max_iterations;++i) {
        e.cell_diffusivity=sigma;
        auto dc=solve_dc_joule_heating_3d(e,electrical_options);
        auto heated=t;
        // Source ownership: DC adds one cell-average source only. Optical
        // is represented only by its exact P1 nodal load below.
        if(heated.cell_source.empty())heated.cell_source.assign(e.mesh.elements.size(),0.);
        for(std::size_t j=0;j<heated.cell_source.size();++j)
            heated.cell_source[j]=checked(static_cast<long double>(heated.cell_source[j])+dc.joule_density[j]);
        auto thermal=fem::solve_scalar_diffusion_3d_with_assembled_load(heated,
            out.optical.tetrahedral.nodal_load_W,thermal_options);
        if(!thermal.linear_solver.converged)
            throw std::runtime_error("Optical electrothermal thermal solve failed.");
        auto power=fem::evaluate_diffusion_energy_balance_3d_with_assembled_load(heated,
            thermal.values,out.optical.tetrahedral.nodal_load_W);
        auto led=ledger(e,dc,out.optical,base,power,o);
        double temp_defect=0.,sigma_defect=0.;
        for(std::size_t j=0;j<T.size();++j)
            temp_defect=std::max(temp_defect,std::abs(thermal.values[j]-T[j]));
        std::vector<double> next;
        const bool target_valid=law(p,o,thermal.values,next);
        if(target_valid)for(std::size_t j=0;j<sigma.size();++j)
            sigma_defect=std::max(sigma_defect,std::abs(next[j]-sigma[j])/std::max(next[j],sigma[j]));
        else sigma_defect=std::numeric_limits<double>::infinity();
        out.history.push_back({i+1,temp_defect,sigma_defect,led.joule_power_W,
            led.optical_deposited_W,led.thermal_balance.signed_balance_defect});
        out.conductivity_used_S_m=sigma;out.temperature_used_K=T;
        out.dc=std::move(dc);out.thermal=std::move(thermal);out.ledger=std::move(led);
        if(!target_valid){out.status=OpticalElectrothermal3DStatus::ConductivityBound;break;}
        if(!feedback||(temp_defect<=o.temperature_tolerance_K&&sigma_defect<=o.conductivity_relative_tolerance)) {
            out.status=OpticalElectrothermal3DStatus::Converged;break;
        }
        for(std::size_t j=0;j<T.size();++j)
            T[j]=checked((1.-o.relaxation)*static_cast<long double>(T[j])+o.relaxation*static_cast<long double>(out.thermal.values[j]));
        if(!law(p,o,T,sigma)){out.status=OpticalElectrothermal3DStatus::ConductivityBound;break;}
    }
    return out;
}
} // namespace toxal::physics
