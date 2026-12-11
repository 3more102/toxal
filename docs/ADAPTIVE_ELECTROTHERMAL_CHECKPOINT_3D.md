# Versioned adaptive electrothermal restart and cumulative progress (experimental)

The single-stream C++20 checkpoint API in
`toxal/io/adaptive_electrothermal_checkpoint_3d.hpp` stores an **accepted**
3D electrothermal step boundary as one text record. This replaces the
earlier, application-managed pair of a thermal checkpoint and a separately
stored proposed controller timestep.

The writer emits **version 2**; the reader also accepts legacy v1 checkpoints.

The record includes:

- the accepted physical time and full nodal P1 temperature vector;
- cumulative attempted/accepted/rejected counts, accepted-comparison nonlinear
  iterations and running signed thermal energy integrals;
- `next_time_step`, the adaptive controller's proposed next trial size;
- exact mesh node coordinates, tetrahedron indices and node ordering;
- an explicit, caller-assigned `model_id` compatibility token;
- the remaining final time, adaptive error tolerances/controller factors,
  attempt/accepted-step caps, nonlinear iteration/tolerances and
  electrical and thermal linear-solver numerical settings.

The embedded thermal state is the existing
[`TOXAL_THERMAL_CHECKPOINT_3D`](THERMAL_CHECKPOINT_3D.md)
version 1 format. Both layers use lossless finite-double serialization,
mesh checking, strict field names, version rejection and trailing-data
rejection. A failure to validate the input leaves the output stream
untouched; a failed physical stream write can still leave a partial file.

## Public API example

```cpp
#include "toxal/io/adaptive_electrothermal_checkpoint_3d.hpp"
#include "toxal/physics/adaptive_transient_electrothermal_3d.hpp"
#include <fstream>

// Reconstruct the same mesh and physics model in both processes.
// The model ID is provided by the caller, not computed by TOXAL.
constexpr auto model_id = "my-electrothermal-study-v1";
toxal::physics::AdaptiveTransientElectrothermal3DOptions options;
options.end_time = 1.0;

// In the callback used for accepted adaptive steps only:
options.on_accepted_step = [&](const auto& step, const auto& field) {
    std::ofstream output("checkpoint.tmp", std::ios::trunc);
    toxal::io::write_adaptive_electrothermal_checkpoint_3d(
        output, problem.electrical.mesh, model_id, options,
        {step.time, field, step.next_time_step, step.progress});
    output.close();
    if (!output) throw std::runtime_error("Checkpoint file write failed");
    // Verify and atomically replace the prior checkpoint at the application
    // layer, if the platform/filesystem supports atomic replacement.
};

// For a restart, reconstruct the *original* model and controller options:
std::ifstream input("checkpoint.dat");
const auto state = toxal::io::read_adaptive_electrothermal_checkpoint_3d(
    input, problem.electrical.mesh, model_id, options);
problem.thermal.initial_temperature = state.temperature;
options.coupling.thermal_time.start_time = state.time;
options.initial_time_step = state.next_time_step;
if (!state.progress_complete) {
    throw std::runtime_error("Legacy checkpoint has no cumulative accounting");
}
options.previous_progress = state.progress;
const auto resumed =
    toxal::physics::solve_adaptive_transient_electrothermal_3d(
        problem, options);
```

The example requires `<stdexcept>` and assumes `problem` is a configured
`TransientElectrothermal3DProblem`. It intentionally leaves final-file
replacement to the application; merely writing `checkpoint.tmp` does not
create `checkpoint.dat`. The accepted-step callback remains registered
on restart, so it will continue writing subsequent checkpoints.

**Load before changing** `start_time` or `initial_time_step`. These two
values are dynamic and intentionally not compared against the record.
All other stored numerical settings must match the read-time options
exactly. The checkpoint's time must fall within the configured physical
window, and the proposed timestep must stay within the configured bounds.

## Format version 2

```text
TOXAL_ADAPTIVE_ELECTROTHERMAL_CHECKPOINT_3D
version 2
model_id <opaque-identifier>
end_time <double>
min_dt <double>
max_dt <double>
absolute_error_kelvin <double>
relative_error <double>
safety_factor <double>
minimum_shrink_factor <double>
maximum_growth_factor <double>
maximum_attempts <unsigned>
maximum_accepted_steps <unsigned>
coupling_max_iterations <unsigned>
coupling_relaxation <double>
coupling_abs_kelvin <double>
coupling_rel_tolerance <double>
thermal_max_iterations <unsigned>
thermal_relative_tolerance <double>
thermal_absolute_tolerance <double>
thermal_preconditioner <enum-integer>
electrical_max_iterations <unsigned>
electrical_relative_tolerance <double>
electrical_absolute_tolerance <double>
electrical_preconditioner <enum-integer>
next_dt <double>
progress_attempted <unsigned>
progress_accepted <unsigned>
progress_rejected <unsigned>
progress_iterations <unsigned>
progress_source_energy <double>
progress_neumann_energy <double>
progress_robin_energy <double>
progress_dirichlet_energy <double>
progress_balance_residual <double>
progress_heat_content <double>
thermal_state
TOXAL_THERMAL_CHECKPOINT_3D 1
... validated mesh / time / P1 field ...
end
```

The model ID must be 1–128 ASCII characters from `A–Z a–z 0–9 _ - . :`.
It is **not** a content-derived hash, signature or attestation. Use a new
identifier when the material models, heat sources, boundary conditions,
mesh tags, electrical or thermal problem definitions change.

## Boundaries and scientific interpretation

This is **not a fully self-contained physical simulation archive**.
The formulation, constitutive functions, source/BC callbacks,
geometric region semantics, current electrical field and prior
accepted/rejected attempts are not serialized. Mesh equality, ID match and
numerical-settings equality are necessary but not sufficient evidence
of physical model equivalence. Reconstruct the same model and use
deterministic callbacks to obtain reproducible step-boundary restart.

Attempt and accepted-step limits still apply **per solver invocation**.
`options.previous_progress` carries run-wide counters and integrated energy
across restarts. It does **not** change the per-invocation stop limits,
reproduce historical individual attempt/step records, or include the nonlinear
iteration cost of rejected trials. No MPI state, adaptive mesh genealogy, time-dependent
external solver state or implicit state in callbacks is captured.

The stream API stages serialization in memory, not an atomic filesystem
transaction. Write a new temporary file, close and verify it, then
replace the old checkpoint safely using your platform's file APIs. To
avoid periodic memory spikes, consider checkpoint frequency and
application-level rotation. The reader rejects malformed, nonfinite,
truncated, version-incompatible or unexpectedly appended content. A version-1
checkpoint is accepted with `progress_complete=false`: no previous counters
or energy integrals can be inferred from its temperature. The v2 writer
refuses to claim complete accounting from such a legacy checkpoint unless
the caller explicitly reconstructs and marks the accounting complete.

## Verification

The dedicated tests validate cumulative-progress exact roundtrip,
legacy-version handling, restart count/energy equivalence, exact-double
roundtrip, expected-model and
controller incompatibility, altered mesh ordering/coordinates, version
corruption, trailing/truncated records, invalid writes without partial
stream output and a nonlinear electrothermal full-vs-restarted integration.
The installed C++20 SDK consumer uses both exported symbols.

These are discrete reproducibility tests, not continuum accuracy
certification or a demonstration of COMSOL/ANSYS equivalence.

## Transactional file persistence (C++20 SDK)

The original stream APIs above remain unchanged. To avoid truncating the last
usable checkpoint when an ordinary write fails, the separate public header
`toxal/io/adaptive_electrothermal_checkpoint_file_3d.hpp` exposes:

```cpp
#include "toxal/io/adaptive_electrothermal_checkpoint_file_3d.hpp"

toxal::io::save_adaptive_electrothermal_checkpoint_file_3d(
    "checkpoint.dat", mesh, model_id, options,
    {step.time, accepted_temperature, step.next_time_step, step.progress});

// Recreate the original model/options before reading:
const auto state =
    toxal::io::load_adaptive_electrothermal_checkpoint_file_3d(
        "checkpoint.dat", mesh, model_id, options);
```

The save function **validates and stages the complete version-2 record in
memory**, reserves a unique temporary directory adjacent to the destination,
writes and closes a binary file, reads it back through the strict existing
checkpoint validator, and then replaces the destination. Invalid models,
settings, meshes, temperatures or incomplete writes are rejected before the
last committed checkpoint is replaced. Temporary files are cleaned up after
normal failures. The parent directory must exist; destination symlinks and
non-file destinations are rejected.

On POSIX filesystems the final same-filesystem rename is an atomic name
replacement. Windows uses `ReplaceFileW` for an existing destination and
`MoveFileExW` for first creation. Actual guarantees depend on the OS and
filesystem; this is **not** a promise of storage-media durability after power
loss. In particular, the helper does not perform file or directory `fsync`,
and neither cross-process locking nor multiple-writer coordination is
provided. Use one writer per destination, and keep external backups for
critical studies. A process crash can leave an orphan staging directory
(`.toxal-electrothermal-*`) which must not be mistaken for a committed
checkpoint.

The load function is a strict disk-to-object wrapper around the versioned
v1/v2 reader. It does not mutate the simulation model. Version-2 snapshots preserve
cumulative counters and energy integrals supplied by the caller; detailed
individual past attempt and step histories remain external.
The unit tests cover first creation, replacement, exact state roundtrip,
invalid-read rejection, preservation on input validation failure, symlink
rejection where supported, and installed-SDK linking on Windows/Linux.
