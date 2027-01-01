#pragma once
#include "toxal/physics/anisotropic_laminate_static.hpp"
namespace toxal::physics {
struct StaticLaminatePhaseEnergySensitivity {
    // Derivatives of mean-gradient effective energy G^T K_eff G w.r.t.
    // unique symmetric tensor entries xx,yy,zz,xy,xz,yz (two off-diagonal entries vary together).
    StaticLaminateTensor tensor_entries;
    // dE/ds for normalized fraction path f(s)=(1-s) f + s e_j,
    // with tensors fixed. At f_j=0 this is a one-sided derivative.
    double fraction_insertion;
    // dE/ds for raw weight w_j -> (1+s) w_j with all others fixed.
    // Zero input weight therefore gives exactly zero.
    double relative_weight;
};
struct StaticLaminateEnergySensitivity {
    double effective_energy;
    std::vector<StaticLaminatePhaseEnergySensitivity> phases;
};
// Constrained periodic flat-layer cell energy envelope, fixed mean gradient,
// phase tensors finite real SPD, coordinate-aligned normal. Derivatives are
// analytical, not finite differences. Finite-precision outputs; not intervals.
// Reuses the base solver's admissibility and reconstruction checks and rejects
// out-of-range derivative outputs. At zero fraction only the insertion path is
// a nontrivial one-sided derivative. No continuum claims beyond this cell model.
[[nodiscard]] StaticLaminateEnergySensitivity
differentiate_anisotropic_static_laminate_energy(
    std::span<const StaticLaminatePhase> phases, unsigned normal_axis,
    StaticLaminateVector mean_gradient);
}
