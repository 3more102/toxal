#pragma once
#include "toxal/physics/maxwell_cavity_order2_3d.hpp"
namespace toxal::physics {
enum class MaxwellOrder2ShiftPreconditioner3D { ScalarDiagonal, EntityBlock };
struct MaxwellOrder2ShiftBlock3D {
    // Upper triangular T=L^{-T}, for the associated 2×2 principal SPD block.
    double t00{},t01{},t11{};
};
struct MaxwellOrder2ShiftedOperator3D {
    linalg::CsrMatrix original,scaled;
    std::vector<MaxwellOrder2ShiftBlock3D> blocks;
    double mass_shift{};
    MaxwellOrder2ShiftPreconditioner3D preconditioner{};
    double largest_left_factor_norm_bound{};
};
// Prepares strictly positive mass-shifted K + alpha M, alpha>0.
// Each canonical edge/face pair is equilibrated jointly or diagonally.
// This is an SPD mathematical operator, not a resonant driven-wave model.
[[nodiscard]] MaxwellOrder2ShiftedOperator3D prepare_maxwell_order2_shifted_3d(
    const MaxwellCavityOrder2Matrices3D&,double mass_shift,
    MaxwellOrder2ShiftPreconditioner3D = MaxwellOrder2ShiftPreconditioner3D::EntityBlock);
struct MaxwellOrder2ShiftedResult3D {
    std::vector<double> field; // original free-DOF coordinates
    linalg::SolverResult scaled_solver;
    double original_rhs_norm{},original_residual_norm{},original_relative_residual{};
    double original_target{};
    bool converged{}; // original-coordinate true residual and native convergence
};
// Reuses prepared operator for multiple RHS. On nonconvergence, diagnostic
// approximate field is returned with converged=false, never an accepted solve.
[[nodiscard]] MaxwellOrder2ShiftedResult3D solve_maxwell_order2_shifted_3d(
    const MaxwellOrder2ShiftedOperator3D&,std::span<const double> rhs,
    std::size_t max_iterations=3000,double relative_tolerance=1e-9,double absolute_tolerance=1e-14);
}
