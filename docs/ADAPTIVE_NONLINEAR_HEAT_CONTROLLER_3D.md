# Restartable adaptive nonlinear heat controller

`advance_adaptive_nonlinear_heat_3d` repeatedly compares one nonlinear
backward-Euler step with two half steps, clips the width against the
horizon and configured bounds, and commits only the two-half-step state.
The caller supplies a problem template, material callbacks, options and
the current `NonlinearHeatControllerState3D`. The state owns the field,
time, next-step proposal and accepted/rejected counters. The template's
initial field is not used after a state is provided.

On success the call returns the attempts associated with the newly
accepted step and exactly its two accepted energy budgets. Rejected
proposals do not expose temperatures or budget data. The whole call
leaves the input state unchanged if a solve throws, if no retry can be
smaller, or if the attempt budget is exhausted. The exact final horizon
may have a smaller remaining step than the minimum; that final step
must pass without a smaller retry. This is a local error controller,
not a general guarantee on the global temperature error.

The separate `toxal::io` envelope reads/writes this state across process
restarts. It records the next width and counters plus a required
caller-supplied case ID, and embeds the normal native thermal v2 field.
An outer CRC over controller fields and temperatures rejects even a
spliced valid native v2 record with different temperatures. The native
CRC validates numerical content and matches exact mesh coordinates and
connectivity. Both CRCs detect accidental corruption, not authenticity.
Choose a case ID that changes whenever callbacks, material data, scheme
settings, tolerance or the horizon change; these are not serialized.
Serialization is streamed; use a temporary file and atomic replacement
at the call site if a durable save is needed. Current use is at accepted
macro-step boundaries on the same architecture/build.

The integrated tests compare uniform heating to analytical T(1)=302 K
and energy 8 J, with respective tolerances 0.02 K and 0.08 J. They
compare resumed and uninterrupted fields, steps and accepted budgets
exactly, and check wrong mesh/case, malformed header, truncation,
checkpoint splice, altered step metadata, failure state rollback and
the clipped final step. No native Windows cross-build equivalence
or adaptive restart on the 20M mesh is claimed.

The `toxal_adaptive_nonlinear_restart_3d` CTest (requires Python)
launches a complete run, an independent prefix writing an on-disk
checkpoint at accepted step three, and a separate process reading it.
It compares the joined trace byte for byte, including candidate widths,
rejection decisions, temperature fields and half-step energy rows.
In the Linux Release run that meant 176 accepted and 3 rejected macro
steps, a final analytical gap of 0.005685 K (0.284% of the 2 K excursion),
and source integral gap 0.02274 J (0.284% of 8 J). A syntactically valid
edit of the saved next width was rejected before publishing any result.
