# Static anisotropic laminate energy derivatives

This extension differentiates the existing flat, infinite periodic-layer cell
solution at a prescribed spatial mean gradient G. It is a static real SPD
conductivity/permittivity model, not a device simulation, a full geometry
solution, or a continuum certificate beyond the declared cell model. The
existing base solver and its validation remain unchanged.

For phase j, normalized thickness f_j ≥ 0, normal coordinate n, tangential
gradient G_t fixed, and tensor blocks (a_j,b_j,C_j), the energy is

    E = min Σ_j f_j (g_j^T K_j g_j)
    subject to Σ_j f_j g_{jn} = G_n, and g_{jt} = G_t.

The normal flux q is common. The envelope identity gives the derivative with
respect to each of the six unique symmetric entries of K_j:

    dE/dK_j = f_j [gx², gy², gz², 2 gx gy, 2 gx gz, 2 gy gz].

Off-diagonal entries perturb both symmetric positions together. No factor
1/2 is used in this energy definition, so the Lagrange multiplier of the
mean-gradient constraint is 2q.

For thickness derivatives define

    h_j = g_j^T K_j g_j - 2q g_{jn}
        = G_t^T (C_j - b_j b_j^T/a_j) G_t - q²/a_j
          + 2q (b_j/a_j)^T G_t.

The **fraction insertion** derivative is h_j − Σ_k f_k h_k along
f(s)=(1−s) f+s e_j. At zero fraction this is one-sided and can be nonzero.
The **relative weight** derivative along raw w_j→(1+s) w_j is f_j times
the fraction insertion derivative. This definition is meaningful for zero
raw weight (identically zero path), unlike a logarithm at zero. A common
multiplicative scaling of all weights produces zero derivative in exact
arithmetic. Tensor-entry sensitivities are zero for an absent phase.

The implementation validates the existing cell solution first and then
analytically computes local gradients and potential differences in extended
precision with normalized raw weights. Potential differences are centered
against one reference phase before weighted averaging; exactly identical
phases yield zero insertion/relative weight derivatives. Results are finite
binary64; nonzero values below representable range and overflow are rejected.
This is not an interval or cancellation certificate; extreme conditioning or
base-solver admissibility limits can withhold output. The API does not choose
or alter physical material parameters.

## Verification

The native test includes isotropic harmonic-mean closed form, anisotropic
central differences for all six tensor entries plus relative weights,
normal-axis permutations, common thickness scaling, zero-weight and identical
phase controls, zero gradient, and invalid/overflow rejection. The deterministic
driver uses 144 synthetic cases across axes, material tensors, signed fields,
weight scales, material scales and high contrasts. Python's exact rational
Gaussian elimination independently solves the full normal-flux constraints
and volume-average gradient, then independently differentiates that full KKT
system for both tensor and fraction paths. This avoids using the Schur
homogenization algorithm as an oracle. The exact algebraic energy, common
scale and Euler identities are also checked. No hardware or experimental
measurements are performed.

Run the standalone native/reference gate (scope includes the unchanged base
solver, new sensitivity solver and native test):

    bash verification/experiments/anisotropic_laminate_energy_sensitivity/run.sh /new/output O2

The corresponding standalone test is registered in the CMake/CTest suite.

## API use and units

```cpp
#include <toxal/physics/anisotropic_laminate_energy_sensitivity.hpp>
#include <array>
using namespace toxal::physics;
const std::array<StaticLaminatePhase, 2> layers{{
    {{2,2,2,0,0,0},1},
    {{8,8,8,0,0,0},1}
}};
auto d = differentiate_anisotropic_static_laminate_energy(
    layers, 0, {1,0,0});
// d.effective_energy ~= 3.2,
// d.phases[0].tensor_entries[0] ~= 1.28,
// d.phases[0].relative_weight ~= -0.96.
```

Use consistent units: if K is W/(m·K) and G is K/m, E has units
W·K/m³ (the quadratic gradient-conduction functional, not heat
generation or temperature). The tensor-entry derivative has units G²;
fraction/relative-weight derivatives have the same units as E.
Raw thickness weights may be physical lengths or arbitrary positive ratios
provided the same scale is used on every layer; they are normalized internally.
These sensitivities hold the supplied mean gradient, all other input
parameters and normal axis fixed. They are not temperature sensitivities,
nor gradients of arbitrary device outputs.

Invalid geometry, nonfinite or negative weights, nonfinite fields, non-SPD
or numerically unresolved tensors are reported through the base solver's
exceptions (normally std::invalid_argument); range and unrepresentable
nonzero binary64 sensitivities throw std::overflow_error. No partial
successful result is returned. The zero-fraction insertion path may be
used only from the valid side of the simplex. This API is not a certificate
for arbitrary nearby perturbations, especially near the SPD boundary.
