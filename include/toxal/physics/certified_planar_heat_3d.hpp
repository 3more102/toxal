#pragma once
#include "toxal/physics/planar_photothermal_3d.hpp"
#include "toxal/physics/thermal_discrete_certificate_3d.hpp"
#include <optional>
#include <string>

namespace toxal::physics {
// Explicit zero-rise anchored passive coupon, cell-average optical deposition.
// No background heating, Robin terms or thermo-optic feedback in this API.
struct CertifiedPlanarHeatProblem3D {
    fem::TetrahedralMesh3D mesh;
    std::vector<std::size_t> fixed_nodes;
    std::vector<double> conductivity_W_m_K;
    std::vector<double> optical_planes_m;
    std::vector<optics::Complex> relative_permittivity;
    double vacuum_wavelength_m{};
    double incident_index{1.},exit_index{1.};
    double irradiance_W_m2{},aperture_m2{};
};
struct CertifiedPlanarHeatOptions3D {
    double optical_fraction_tolerance{1e-8};
    double relative_power_tolerance{1e-8};
    double absolute_power_tolerance_W{1e-19};
    double maximum_discrete_l2_error_K{1e-5};
    linalg::SolverOptions matrix_free{4000,1e-12,1e-22,linalg::PreconditionerType::Jacobi};
    linalg::SolverOptions assembled{4000,1e-13,1e-24,linalg::PreconditionerType::IncompleteCholesky0};
    bool allow_assembled_fallback{true};
};
enum class PlanarHeatAttemptStatus { LinearNonconvergence, HeatBudgetFailed,
    DiscreteBoundUnavailable, DiscreteBoundTooLarge, Accepted };
struct PlanarHeatAttempt3D {
    bool matrix_free{};
    PlanarHeatAttemptStatus status{PlanarHeatAttemptStatus::LinearNonconvergence};
    std::size_t iterations{},operator_applications{};
    double solver_residual_W{};
    std::optional<fem::DiffusionEnergyBalance3D> energy;
    std::optional<ThermalDiscreteCertificate3D> certificate;
    std::string diagnostic;
};
enum class CertifiedPlanarHeatStatus { OpticalBudgetFailed, TransferBudgetFailed,
    NoQualifiedThermalField, Qualified };
struct CertifiedPlanarHeatResult3D {
    CertifiedPlanarHeatStatus status{CertifiedPlanarHeatStatus::NoQualifiedThermalField};
    optics::Helmholtz1DResult optical;
    optics::HelmholtzPowerAudit optical_audit;
    PlanarAbsorptionHeat3D deposition;
    double incident_W{},reflected_W{},transmitted_W{},optical_closure_W{},
        integrated_deposition_W{},transfer_closure_W{},power_limit_W{};
    std::vector<PlanarHeatAttempt3D> attempts;
    // Empty unless every gate passes; no diagnostic unqualified field exposed.
    std::vector<double> qualified_temperature_rise_K;
};
// Strictly gates optics, physical-W transfer, weak thermal ledger and an
// exact-discrete (NOT continuum) error enclosure. A rejected matrix-free
// iteration may retry the same discrete problem with assembled FEM. Invalid
// input or invalid geometry throws rather than manufacturing a status.
[[nodiscard]] CertifiedPlanarHeatResult3D solve_certified_planar_heat_3d(
    const CertifiedPlanarHeatProblem3D&,const CertifiedPlanarHeatOptions3D& = {});
}
