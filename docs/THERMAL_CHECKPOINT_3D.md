# Validated 3D thermal restart checkpoints (experimental)

TOXAL's fixed-step P1 tetrahedral heat solver already supports restarting from an
absolute nodal-temperature vector at any finite physical start time. This
module adds **versioned text serialization** for that state without changing
the solver or the physics formulation.

## Public API

`#include "toxal/io/thermal_checkpoint_3d.hpp"`

```cpp
// The caller owns the mesh, physical model and time-stepping settings.
toxal::io::save_checksummed_transient_heat_checkpoint_file_3d(
    "thermal.restart", problem.diffusion.mesh,
    first_result.final_time, first_result.temperature);

// In a new process, reconstruct the same model first, then load strict v2.
const auto saved = toxal::io::load_verified_transient_heat_checkpoint_file_3d(
    "thermal.restart", problem.diffusion.mesh);
problem.initial_temperature = saved.temperature;
options.start_time = saved.time;
const auto second_result = toxal::fem::solve_transient_heat_3d(problem, options);
```

Existing stream APIs remain available for v1 and v2 serialization.

## Format and safety guarantees

Version 1 is UTF-8-compatible, whitespace-separated ASCII. Version 2 uses
the same fields, with a version 2 header and a CRC-64 field before `end`.

```text
TOXAL_THERMAL_CHECKPOINT_3D 1
time <double>
nodes <count>
<x> <y> <z>    # repeated for every node
elements <count>
<n0> <n1> <n2> <n3>    # repeated for every tetrahedron
temperature <count>
<T>           # one absolute temperature per node
end
```

Numbers are written with `std::numeric_limits<double>::max_digits10` using
the classic decimal locale, allowing exact finite-double roundtrips. The
reader compares node coordinates and tetrahedron vertex ordering **exactly**
to the already-validated expected mesh; a similarly sized mesh with different
geometry or connectivity is not accepted. It rejects unsupported versions,
truncated/malformed input, non-finite time or temperature, inconsistent counts
and unexpected trailing tokens. The writer validates inputs before emitting
bytes and does not change the caller's stream precision or flags.

The file is **not** a self-contained simulation model: it does not store
conductivity/capacity, sources, boundary conditions, integration scheme, time
step, solver tolerances or mesh physical tags. The caller must reconstruct
the same physical model and numerical scheme when continuing a study. Passing
mesh validation alone does not establish model equivalence.

The file helper streams directly into a unique staging directory on the
destination filesystem. It closes the staging file, validates the v2 CRC and
mesh, and compares the time and each temperature bit for bit against the
supplied state before replacing the old file. This read-back does not allocate
a second nodal temperature vector or accumulate the complete text in memory.
Invalid inputs, write/close failures, and verification failures leave the
previous destination untouched. The strict loader refuses unchecked v1 files;
the legacy stream reader still accepts them. The CRC detects accidental
corruption, not adversarial modification. Same-filesystem replacement is not
a guarantee of durability across a power failure. The caller must keep the mesh
and state stable while the synchronous save runs.

The module intentionally does not add checkpoint CLI flags or support mesh
adaptation, project serialization, MPI or cross-platform binary formats.

## Verification

`tests/test_thermal_checkpoint_3d.cpp` checks exact-double roundtrip,
stream formatting, malformed/truncated/trailing input and version rejection,
non-finite value rejection without partial serialization, mesh mismatch
detection (including same-size changes), and full-vs-resumed 3D heat
integration for Backward Euler and Crank–Nicolson. File tests also confirm
canonical v2 bytes, exact signed-zero preservation, replacement and staging
cleanup, and bitwise-equivalent continuation in both time integrators.

This validates discrete restart equivalence, not engineering accuracy or
experimental calibration.
