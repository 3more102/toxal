# Reuse of immutable transient-cell data in 3D

The 3D finite-volume solver integrates temperature increments. The cell heat
capacity `volume × volumetric capacity` and the spatial heat load
`volume × source density` are invariant throughout a fixed or adaptive
integration. The solver now forms them once, in cell order, and reuses them
for the coarse and fine attempts (including retries). It still evaluates the
source and wall *time* schedules independently and forms the mass diagonal
for each new exact step duration. The operator cache policy, input format,
rejection criteria, and energy ledger definitions are unchanged.

An empty spatial heat source still requires no heat-load vector. Fixed
integration also calculates each cell volume once for the two quantities.
Transient data stays scoped to a single run and is not reused across calls.

## Manufactured reference

Build the reference via `TOXAL_BUILD_TESTS=ON` and run:

```sh
cmake --build build --target toxal_fvm_adaptive_storage_3d_reference
./build/toxal_fvm_adaptive_storage_3d_reference 64
```

The unit cube is insulated, with stretched cell widths in all directions,
heterogeneous volumetric capacity and generation equal to twice that
capacity times a piecewise-constant multiplier. The temperature remains
spatially uniform, so there is no conductive flux. Integrating the schedule
gives an exact final 300.375 K at 0.25 s. A separate sum of geometric cell
volumes and capacities determines each expected energy ledger entry.
The fixture takes 16 coarse/fine attempts and retains 32 half steps; the
two repeated step durations build two matrices and factors. It records a
fingerprint of the complete final field, accepted ledger and attempt data.

The key comparison is before/after with the same mesh, integration and
options. In this fixture the adaptation engine evaluates 32 solve trials;
the spatial heat/load preparation changes from 32 traversals (separate
capacity and generation volumes within each traversal) to one combined
traversal. Report measured timings and memory for a specific host and mesh;
this witness is not a general speed guarantee.
