#include "toxal/physics/certified_planar_heat_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace toxal::physics {
namespace {
bool nonnegative(double x){return std::isfinite(x)&&x>=0.;}
bool positive(double x){return std::isfinite(x)&&x>0.;}
bool within(double x,double lim){return std::isfinite(x)&&std::abs(x)<=lim;}
double checked(long double x){const auto y=static_cast<double>(x);if(!std::isfinite(y))throw std::overflow_error("Nonfinite physical power.");return y;}
}
CertifiedPlanarHeatResult3D solve_certified_planar_heat_3d(const CertifiedPlanarHeatProblem3D& p,
    const CertifiedPlanarHeatOptions3D& o){
    if(!positive(o.optical_fraction_tolerance)||!nonnegative(o.relative_power_tolerance)||
       !nonnegative(o.absolute_power_tolerance_W)||!positive(o.maximum_discrete_l2_error_K)||
       !positive(p.aperture_m2)||!nonnegative(p.irradiance_W_m2)||
       p.conductivity_W_m_K.size()!=p.mesh.elements.size()||
       !std::all_of(p.conductivity_W_m_K.begin(),p.conductivity_W_m_K.end(),positive))
        throw std::invalid_argument("Invalid certified planar heat inputs.");
    p.mesh.validate();
    if(p.fixed_nodes.empty()||p.fixed_nodes.size()>=p.mesh.nodes.size())
        throw std::invalid_argument("Certified planar heat requires fixed and free nodes.");
    std::vector<bool> seen(p.mesh.nodes.size());
    for(auto n:p.fixed_nodes){if(n>=seen.size()||seen[n])throw std::invalid_argument("Invalid thermal anchor.");seen[n]=true;}
    CertifiedPlanarHeatResult3D r;
    r.optical=optics::solve_helmholtz_1d(p.vacuum_wavelength_m,p.incident_index,p.exit_index,
        p.optical_planes_m,p.relative_permittivity);
    r.optical_audit=optics::audit_helmholtz_cell_power(p.vacuum_wavelength_m,p.incident_index,
        p.optical_planes_m,p.relative_permittivity,r.optical);
    const double incident=checked(static_cast<long double>(p.aperture_m2)*p.irradiance_W_m2);
    r.incident_W=incident;
    r.power_limit_W=checked(o.absolute_power_tolerance_W+static_cast<long double>(o.relative_power_tolerance)*incident);
    r.reflected_W=checked(static_cast<long double>(incident)*r.optical.reflectance);
    r.transmitted_W=checked(static_cast<long double>(incident)*r.optical.transmittance);
    const double expected=checked(static_cast<long double>(incident)*r.optical.absorptance);
    r.optical_closure_W=checked(static_cast<long double>(incident)-r.reflected_W-r.transmitted_W-expected);
    const auto f=o.optical_fraction_tolerance;
    const auto& a=r.optical_audit;
    if(!within(r.optical.power_balance_residual,f)||!within(a.max_interface_jump,f)||
       !within(a.entrance_residual,f)||!within(a.exit_residual,f)||
       !within(r.optical_closure_W,r.power_limit_W)||
       std::any_of(a.cells.begin(),a.cells.end(),[&](const auto& c){return !within(c.absorption_residual,f);})){
        r.status=CertifiedPlanarHeatStatus::OpticalBudgetFailed;return r;
    }
    r.deposition=project_nonmatching_planar_absorption_heat_3d(p.mesh,p.optical_planes_m,
        r.optical.cell_absorptance,p.irradiance_W_m2,p.aperture_m2);
    long double integrated=0.;
    for(std::size_t i=0;i<p.mesh.elements.size();++i){
        const auto det=fem::evaluate_tetrahedron_p1_physical_gradients_3d(p.mesh,i).signed_jacobian_determinant;
        integrated+=static_cast<long double>(std::abs(det))/6.*r.deposition.cell_density_W_m3[i];
    }
    r.integrated_deposition_W=checked(integrated);
    r.transfer_closure_W=checked(integrated-expected);
    if(!within(r.transfer_closure_W,r.power_limit_W)||
       !within(r.deposition.absorbed_W-expected,r.power_limit_W)||
       !within(r.deposition.incident_W-incident,r.power_limit_W)){
        r.status=CertifiedPlanarHeatStatus::TransferBudgetFailed;return r;
    }
    ThermalAffineCoupon3D coupon;
    coupon.mesh=p.mesh;coupon.fixed_nodes=p.fixed_nodes;
    coupon.conductivity_modes_W_m_K={p.conductivity_W_m_K};
    coupon.source_modes_W_m3={r.deposition.cell_density_W_m3};
    const ThermalAffineParameters3D par{{1.},{1.}};
    coupon.min_parameters=coupon.max_parameters=par;
    const auto thermal=make_affine_thermal_rise_problem_3d(coupon,par);
    const auto attempt=[&](bool mf){
        PlanarHeatAttempt3D t;t.matrix_free=mf;
        fem::ScalarDiffusion3DResult solution;
        if(mf){auto solved=fem::solve_scalar_diffusion_matrix_free_3d(thermal,o.matrix_free);
            t.operator_applications=solved.operator_applications;solution=std::move(solved.forward);}
        else solution=fem::solve_scalar_diffusion_3d(thermal,o.assembled);
        t.iterations=solution.linear_solver.iterations;t.solver_residual_W=solution.linear_solver.residual_norm;
        if(!solution.linear_solver.converged){
            t.diagnostic=solution.linear_solver.message;
        }else{
            t.energy=fem::evaluate_diffusion_energy_balance_3d(thermal,solution.values);
            const auto& e=*t.energy;
            if(!within(e.generated_heat-r.deposition.absorbed_W,r.power_limit_W)||
               !within(e.signed_balance_defect,r.power_limit_W)||
               !within(e.max_free_equation_residual,r.power_limit_W)){
                t.status=PlanarHeatAttemptStatus::HeatBudgetFailed;
                t.diagnostic="Physical-W weak heat ledger failed.";
            }else{
                t.certificate=certify_thermal_trial_3d(coupon,par,solution.values,o.maximum_discrete_l2_error_K);
                t.diagnostic=t.certificate->diagnostic;
                switch(t.certificate->status){
                case ThermalDiscreteCertificateStatus3D::WithinTolerance:
                    t.status=PlanarHeatAttemptStatus::Accepted;
                    r.qualified_temperature_rise_K=std::move(solution.values);
                    r.status=CertifiedPlanarHeatStatus::Qualified;break;
                case ThermalDiscreteCertificateStatus3D::AboveTolerance:t.status=PlanarHeatAttemptStatus::DiscreteBoundTooLarge;break;
                case ThermalDiscreteCertificateStatus3D::Unavailable:t.status=PlanarHeatAttemptStatus::DiscreteBoundUnavailable;break;
                }
            }
        }
        r.attempts.push_back(std::move(t));
    };
    attempt(true);
    if(r.status!=CertifiedPlanarHeatStatus::Qualified&&o.allow_assembled_fallback&&
       r.attempts.back().status!=PlanarHeatAttemptStatus::DiscreteBoundUnavailable)attempt(false);
    return r;
}
}
