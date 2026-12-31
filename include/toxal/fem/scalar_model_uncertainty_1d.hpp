#pragma once
#include "toxal/fem/nonlinear_diffusion_1d.hpp"
#include "toxal/fem/poisson_1d.hpp"
#include <span>
namespace toxal::fem {
// Dimensionless scalar diffusion on [0,1] with left value zero,
// right value boundary, source amplitude*sin(pi*x). Weights describe a finite
// JOINT input distribution; nonlinear_probability is conditional on the pair.
struct ScalarModelScenario1D {
    double amplitude{}, boundary{}, weight{}, nonlinear_probability{};
};
struct ScalarModelState1D {
    double linear_mean{}, nonlinear_mean{};
    double linear_residual{}, nonlinear_residual{};
    std::size_t linear_iterations{}, nonlinear_iterations{};
    bool linear_evaluated{}, nonlinear_evaluated{};
};
struct ScalarModelMoments1D {
    double mean{}, total_variance{}, conditional_model_variance{}, input_variance{};
    // Shapley allocation of Var(E[Y|amplitude,boundary]) under the joint law.
    // Not independent Sobol indices or causal effects.
    double amplitude_shapley{}, boundary_shapley{};
};
struct ScalarModelUncertainty1D {
    bool complete{};
    std::vector<ScalarModelState1D> coarse_states, fine_states;
    ScalarModelMoments1D coarse, fine;
    double signed_mean_mesh_change{}, rms_mesh_change{}, maximum_mesh_change{};
};
// Solves only positive-probability models. Duplicate input pairs are rejected.
// All nonzero-weight solves must converge or the report has complete=false and
// no published moments. Fine grid is 2*elements. Mesh changes are empirical,
// never added to model variance or interpreted as an error certificate.
[[nodiscard]] ScalarModelUncertainty1D solve_scalar_model_uncertainty_1d(
    std::span<const ScalarModelScenario1D> scenarios, std::size_t elements,
    const linalg::SolverOptions& linear_options = {},
    const nonlinear::NewtonOptions& nonlinear_options = {});
}
