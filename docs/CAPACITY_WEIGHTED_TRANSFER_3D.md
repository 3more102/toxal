# Capacity-weighted Cartesian cell remapping

The existing `transfer_cell_averages_3d` is an intensive piecewise-constant remap. Applying it directly to temperature is generally incorrect as a conservation operation when volumetric heat capacity depends on location. This additive API represents constant local volumetric heat capacity C (J/(m³ K)) and absolute temperature T (K) per source cell. Given exact shared Cartesian domain bounds, it computes the destination capacity by summing overlap volumes times C and dividing by destination volume. The destination temperature is the overlap-integrated C*T divided by the overlap-integrated C. Thus the destination cells preserve the declared model's total heat-capacity integral (J/K) and sensible energy relative to zero kelvin (J), up to floating-point error.

The implementation uses monotone axis-overlap sweeps, traverses exactly the Cartesian product of nonzero axis intersections, and explicitly limits cells and overlap terms. The cost is O(source cells + destination cells + overlap terms); axis storage is linear in face counts plus nonzero one-dimensional overlaps. Products are evaluated in long double where representable, avoiding avoidable binary64 C*T overflow. Platforms with narrow long double may abstain on more cases. Finite range and zero-underflow checks prevent returning truncated or partial numerical fields. Relative capacity and energy defects are measured, not outward-rounded error bounds. No temperature or capacity perturbation outside the declared cell data is inferred.

Input requires C>0, T>=0, strictly ordered finite faces, identical domain bounds, and the exact field size. Outputs are the *remapped* capacities and temperatures, not a transfer to arbitrarily prescribed new material properties. No nonlinear heat capacity, latent heat, interface subcell reconstruction, anisotropy, continuum solution accuracy, or hardware/laboratory validation is claimed. When operating on actual temperature relative to another reference, the same C*T form needs a consistent energy reference; this API deliberately uses the nonnegative absolute-temperature convention.

Reproduce the native regression and exact-rational brute-force independent oracle:

```bash
bash verification/experiments/capacity_weighted_transfer_3d/run.sh . /tmp/capacity-transfer-O2 O2
bash verification/experiments/capacity_weighted_transfer_3d/run.sh . /tmp/capacity-transfer-O1 O1
```

The oracle treats binary64 inputs as exact rational numbers, computes every geometric overlap independently (not using the optimized sweep), and compares both output components and local/global modeled-energy defects. Baseline for comparison: remap capacity and temperature independently, which can violate the modeled-energy integral. Example equal-volume cells C=(1,9), T=(100,300): unweighted temperature remap 200 K vs energy-conserving 280 K; average capacity 5 J/(m³ K), represented energy density 1400 J/m³ rather than 1000 J/m³. This is a numerical illustrative model, not a material calibration.
