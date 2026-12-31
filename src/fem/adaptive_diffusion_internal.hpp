#pragma once
#include "toxal/fem/adaptive_diffusion_3d.hpp"
namespace toxal::fem::detail {
// Internal callers supply exterior faces and refinement from the same
// validated native mesh. Not an independent arbitrary provenance API.
[[nodiscard]] DiffusionResidualIndicators3D estimate_adaptive_diffusion_state_3d(
    const ScalarDiffusion3DProblem&,const ScalarDiffusion3DResult&,
    const std::vector<BoundaryFace3D>&,DiffusionResidualScaling3D);
[[nodiscard]] ScalarDiffusion3DProblem transfer_adaptive_diffusion_problem_3d(
    const ScalarDiffusion3DProblem&,const RefinedTetrahedralMesh3D&,
    const std::vector<BoundaryFace3D>&);
}
