# Milestone 1: Thermal endurance and verified recovery

The previous established maximum was a two-step 20,447,232-tetrahedron
solve at 8,000 MiB Linux virtual address space. **That is not a long
endurance pass.**

The next gate is a single uninterrupted 20,447,232-tetrahedron,
18-step solve with at least 3,600 solver-wall seconds. The harness checks
the manufactured temperature and independent wall energy and closure,
then requires an exact native v2 restart suffix and energy/CG ledger.
It verifies that a forced iteration limit publishes only the verified
initial state, and that a modified finite temperature is rejected before
a field or ledger can be published. A failed or interrupted run is
not a pass and its duration must not be summed with another run.

Build the current checkout in Linux Release and run
`verification/experiments/run_thermal_m1_endurance.sh BUILT_CHECKOUT NEW_OUTPUT_DIRECTORY`.
Run in an environment that retains a single process for the entire
verification, and allow room for about 1.5 GB of raw output. Do not upload
raw state on routine scheduled work. On the default configuration
the Linux virtual-space cap is 8,000 MiB. The `TOXAL_M1_SMOKE=1`
switch runs only a small validation of the harness and never reports
a milestone pass.

For a running or interrupted run, the optional read-only prefix audit is:

```sh
python3 verification/experiments/check_thermal_m1_progress.py \
    RUN_OUTPUT/full.progress RUN_OUTPUT/full.trace 27823752 --ledger RUN_OUTPUT/full.ledger
```

Each accepted-step progress marker follows the streamed energy/CG row
and the complete field flush. The witness independently checks the nodal
field, geometric wall flux, physical storage and energy terms, closure,
and CG convergence before these are exposed as accepted evidence. A partial
audit verifies only ledger rows paired with complete progress markers and
trace frames; it can ignore a trailing incomplete transaction. Older
traces without streamed ledger support can still be checked without
`--ledger`, but then only field markers are audited. A prefix is never
sufficient for M1. The full gate requires a separate solver-return record,
exact counts, and enough elapsed time from that same solve. Timing excludes
step callbacks, including flushing and checkpoint serialization. No flush
protects any local files from loss of the entire execution environment.

## Source quadrature cache

An exact run encoding retains structured repeated element Jacobians
without rounding. A bounded 32,768-run prefix forces dense fallback on
irregular grids; every determinant is still validated with the same
geometry routine and source callbacks are evaluated in the same order.
The actual 20.45M frontier geometry consists of only 95 equal-value
runs. The raw double payload was 163,577,856 bytes; run records use
1,520 bytes before spare vector capacity. This is a payload
comparison; whole-solver memory remains to be measured.

## Harness validation

Linux Release passed 52/52 CTest groups and 506/506 unit cases.
The explicit smoke mode ran four steps on 786,432 tetrahedra in
14.72 seconds of witness wall time, then passed the strict restart, cap, and
corruption controls. The restarted fields and diagnostic rows
matched exactly; the full field hash was
`777ef6b98f389ebc3f4b0c80f04f561b7d62be9564759bcecde3978cc894e688`.
The 20.45M two-step lower-cap recheck was interrupted by workspace
recovery; report its lower cap as unverified. No full M1 pass yet.

The streamed-evidence revision reproduced the same full trace hash in the
four-step smoke, including strict restart and both negative controls. The
solver clock recorded 11.44 seconds after excluding callbacks, versus 12.26
seconds on the enclosing witness clock. Five parser tests checked complete
and partial data, absent and extra trace bytes, repeated numbering, elapsed
time reset or short runtime, and nonfinite/numerically failing controls.

## Run lifetime and failure triage

Run the full command on a Linux host whose process and output directory
are expected to survive at least 90 minutes. Keep the output on that
host's persistent disk; the current auto-restored cloud checkout does
not provide that guarantee. A fresh process can check a checkpoint, but
it cannot supply missing continuous runtime. Keep the initial full and
restart controls in the same output directory and do not send raw
fields off-host.

The harness rejects ambiguous smoke settings, requires a fresh output
directory, and checks for 1,536 MiB free before the frontier run (128
MiB for smoke). `status.txt` records UTC entry into each stage and, for
failures observed by the launcher, the stage and exit code. A stage
with no completion or exit line can be an abrupt executor loss; the
journal cannot survive deletion of the output directory. Only
`M1_VERIFICATION_PASS` indicates that the continuous runtime and all
post-solve controls passed. `SMOKE_OK_ONLY` always means a small
non-acceptance run.

## Frontier lower-limit recheck (two steps, not M1)

On Linux Release at a 7,600 MiB virtual address-space limit,
20,447,232 elements completed two accepted steps. The solver clock
reported 421.643105575 s excluding callbacks and the enclosing solve
witness reported 444.934656744 s. Peak RSS was 7,619,244 KiB and peak
virtual size was 7,740,780 KiB. The prior 8,000 MiB run was not a matched
timing comparison, so these do not establish a runtime improvement.

| Check | Value |
| --- | ---: |
| Total CG iterations | 1,023 |
| Maximum true residual / allowed gate | 0.9681660441 |
| Independent nodal temperature error | 2.3884894e-11 K |
| Independent geometric wall energy error | 4.0692330e-11 J |
| Maximum energy closure error | 3.7411851e-11 J |

The complete 83,471,256-byte trace reproduced the prior SHA-256
`70fa441c3bbe770c3746fbb618c5677ecb13279f748c11fc1718f03f0d44102e`.
A fresh native v2 process under the same limit resumed from step 1
and reproduced both remaining field frames and the final energy/CG
row byte for byte. Its enclosing witness clock reported 211.430346947 s
and its peak RSS and virtual sizes were 6,471,216 and 6,586,912 KiB.
These independent process durations are not added for endurance credit.

Build as above. From a fresh output directory, compile the witness with
`-DTOXAL_WITNESS_CHECKPOINT_V2`, set `ulimit -v 7782400`, and run:

```sh
TOXAL_ENDURANCE_PROGRESS=frontier.progress ./solve \
    100000000 moving frontier frontier.trace 2 --save-v2 state.chk frontier.ledger 1
./solve 100000000 moving frontier resume.trace 1 --resume-v2 state.chk resume.ledger
tail -c 55647504 frontier.trace | cmp - resume.trace
tail -n 1 frontier.ledger | cmp - resume.ledger
```

For the continuous gate use the full launcher, not these two commands.

At the same cap, an iteration-limited fresh process was rejected after
one CG iteration, preserved exactly its initial field, and wrote no
accepted ledger row. A one-digit finite corruption in the native v2
checkpoint was rejected with a CRC-64 mismatch before either a field
or ledger was written. The original checkpoint hash was revalidated
after restoring that digit. The full acceptance gate is still open.

## Accepted-step observer and interruption check

The optional `on_accepted_step` callback receives the temperature and
the accepted-step energy/CG diagnostics after the solver's convergence
and balance guards, before the legacy field observer. It is not called
for frame zero or a rejected step. Throwing stops the solve before the
legacy observer sees that step. The endurance executable builds with
`TOXAL_WITNESS_STREAM_STEP_LEDGER` to check and flush the ledger at each
accepted step. Other baseline witnesses can retain return-time ledgers.

To verify interrupt handling without starting a long run, first finish
the M1 smoke, then run:

```sh
python3 verification/experiments/test_thermal_m1_interrupted_prefix.py \
    COMPLETED_SMOKE_OUTPUT FRESH_INTERRUPTION_OUTPUT
```

It stops only its own disposable Linux witness after two accepted steps,
checks the retained field and ledger prefix byte for byte against the
completed smoke, and verifies that no return marker was recorded.

In the Linux 786,432-element interruption control, three field frames
and two energy/CG rows survived a deliberate SIGTERM. Both were exactly
equal to the corresponding complete smoke prefix; there was no return
marker. The completed four-step smoke kept its earlier field and
ledger hashes and passed native v2 replay and negative controls.
All 52 CTest groups, 517 unit cases, and seven Python audit tests passed.

At the frontier scale of 20,447,232 elements, a 6,000 MiB virtual cap
allowed one accepted step but failed the next allocation with
`std::bad_alloc`. The witness left two complete field frames, one
committed energy/CG row, and no return marker. The accepted row showed
3.07e-11 J absolute closure, 3.44e-11 J independent wall-energy error,
and 509 CG iterations. That 234.01-second validated solver prefix is
not a successful two-step run and does not count toward the hour.

The same build completed both steps at a 6,500 MiB virtual cap:
441.897975200 solver seconds, 6,323,520 KiB peak RSS and 6,449,208 KiB
peak virtual size. The two streamed rows and all three frames matched
the earlier 7,600 MiB reference hashes. Its stored 6,000 MiB interrupted
prefix matched the corresponding bytes of this completed run. The
two-step qualified witness is not the continuous 60-minute acceptance.

## Bounded native restart at the frontier

The default mode still requires 18 accepted steps and at least 3,600
solver seconds from one call. Use the explicitly shorter profile for a
full-size native restart and negative controls without claiming endurance:

```sh
TOXAL_M1_MODE=frontier-replay TOXAL_M1_VA_CAP_MIB=6500 \
  verification/experiments/run_thermal_m1_endurance.sh BUILT_CHECKOUT NEW_OUTPUT_DIRECTORY
```

It checkpoints after step 1 of 2, starts a fresh process, and compares the
restored initial frame, subsequent field and accepted ledger bytes against
the uninterrupted run. It verifies a one-iteration CG rejection and a
finite one-digit mutation of the checkpoint. It preflights 1,152 MiB
available on disk and only emits `FRONTIER_REPLAY_ONLY` on success.
`TOXAL_M1_MODE=smoke` (or legacy `TOXAL_M1_SMOKE=1` with no mode set)
still emits only `SMOKE_OK_ONLY`.

The corruption control now streams the altered copy over the child's
standard input instead of opening the real checkpoint for writing.
A restart or kill during this probe cannot strand a deliberately damaged
canonical checkpoint. The launcher verifies the original checksum after
the test and the corrupted input must produce no accepted field or ledger.

Linux verified the bounded native replay at 20,447,232 elements under
6,500 MiB. Its two-step solver clock was 392.645035818 s
(413.891531629 s enclosing witness) and peak RSS/virtual were
6,323,752/6,449,208 KiB. The fresh restart took 214.320570388 s on its
witness clock and peaked at 5,284,204/5,403,940 KiB. The checkpoint,
field and ledger hashes matched the former 7,600 MiB evidence, and the
restart suffix matched exactly. The new streamed corruption control
rejected the altered input before publishing any field or ledger and
the original checkpoint hash remained unchanged. The iteration-cap
control retained only the initial frame. Eight Python audit tests and
the smoke passed. No solver source changed in this revision and the
full-hour gate is not satisfied.

## Timing accepted-step stages

Set `TOXAL_M1_PHASE_TIMINGS=1` to record `full.phases` during the
uninterrupted leg. The default still samples no phase clocks. The timer
separates endpoint loads, endpoint material refresh, step-operator
preparation, RHS construction, CG (including preconditioner
setup/application), and diagnostics. Mesh/prepared-state initialization,
callbacks, checkpoint I/O and inter-step cleanup are not attributed to
the six stages. The existing progress clock and acceptance criteria do
not change; timing rows do not certify a field, and a prefix audit
counts only rows corroborated by committed fields. A full audit rejects
missing, extra, nonfinite, out-of-order or implausibly long timing rows.

For a one-step **profile only**, use the witness compiled by the launcher
with the same contrast and cap (not a full endurance/restart claim):

    TOXAL_ENDURANCE_PHASES=full.phases TOXAL_ENDURANCE_PROGRESS=full.progress \
        bash -c 'ulimit -v 6656000; exec ./solve 100000000 moving frontier full.trace 1 --ledger full.ledger'
    python3 PATH/check_thermal_m1_progress.py full.progress full.trace 27823752 \
        --ledger full.ledger --phases full.phases --steps 1 --minimum 0

The uninterrupted default remains 18 steps with a checkpoint after step
16. In full mode only, `TOXAL_M1_FULL_STEPS=24` (allowed range 12–48)
keeps one uninterrupted process for more steps if the faster host
would otherwise fall short of 3,600 solver seconds. It reserves
additional disk for the extra frames and checks the last two steps
against the native restart. This never reduces the hour requirement
or upgrades the smoke/frontier-replay modes.

### One-step profile at the 20.45M frontier

Linux, 20,447,232 tetrahedra, 1e8 conductivity contrast, moving
time-dependent capacity/source/film, 6,500 MiB virtual ceiling. One
accepted step at 509 CG iterations took 230.276 s on the solver clock,
with peak RSS/virtual 4,937,948/5,063,716 KiB. The six in-step stages
summed to 199.240 s. Breakdown: 1.692 s endpoint loads, 8.653 s material
refresh, 1.244 s operator, 0.601 s RHS, 186.827 s linear solve
(93.8% of measured in-step time), and 0.223 s diagnostics. The linear
stage includes IC(0) setup and application; it does not yet distinguish
sparse matvec, preconditioner solves and vector updates. This is a
bottleneck sample, not a runtime comparison.

Independent max field error was 2.112e-11 K, geometric wall energy error
3.444e-11 J, and absolute balance residual 3.075e-11 J. The 3,600 s
audit explicitly rejected the short result. The separate 786,432-tet
smoke validated four timed steps, exact fresh v2 suffix recovery and
both rejection controls. Thirty-eight transient unit tests and nine
audit/launcher Python tests passed. No numerical algorithm was changed.

## Guarded short-row sparse multiply

The default CSR and streamed-row dot kernels preserve the signed sum's
original term order. For rows no longer than 64 entries, an ordinary
sum of rounded product magnitudes provides a cheap sufficient test:
accept the signed sum only when the magnitude sum is within
`[2^-900, 2^900]` and the signed result exceeds `2e-8` of that
magnitude. This is deliberately looser than the worst-case scaled
cancellation trigger of `1e-8`: with at most 64 nonnegative addends
and this exponent headroom, rounding in the positive magnitude sum and
the scaled estimator is far too small to consume the factor-of-two
margin. Ambiguous, nonfinite, zero and extreme rows use the prior
scaled check and exact fallback. No reassociation, approximate
reciprocals, or tolerance changes are involved.

Run the matched comparison with two versions of the same witness,
linked against Release `toxal_core` builds. Set the witness defines
`TOXAL_WITNESS_CHECKPOINT_V2`, `TOXAL_WITNESS_STREAM_STEP_LEDGER` and
`TOXAL_WITNESS_PHASE_TIMINGS`:

    python3 verification/experiments/compare_thermal_csr_path.py \
        BASE_WITNESS CANDIDATE_WITNESS OUTPUT --scale huge --steps 2 --repeats 2

The harness alternates process order on one logical CPU under an equal
virtual cap. It audits temperature, wall flux, energy and the CG
residual on each run; field and ledger digests must match exactly.
Reports keep all repetitions and separately record the solver and
linear-solve clocks. Broad pathological CSR/CG coverage plus 20,000
deterministic rows compare the optimized kernel with the unchanged
scaled path bit-for-bit (or like-for-like NaN propagation).

### Measured candidate, 2026-12-08

Linux Release / GCC 14.2, Xeon 8573C logical CPU 0, 6,500 MiB VA cap.
Each fresh process accepted two high-contrast dynamic steps. Every
same-size output trace and energy/CG ledger matched byte for byte.

| Tetrahedra | Before/after samples | Median solver (s) | Median linear stage (s) | CG iterations |
|---:|---:|---:|---:|---:|
| 786,432 | 3 / 3 | 6.350 → 5.231 | 4.372 → 3.280 | 336 |
| 6,291,456 | 2 / 2 | 89.633 → 87.138 | 69.930 → 67.205 | 644 |

Wide runs improved 17.6% overall and 25.0% in the linear stage; solver
ranges did not overlap (6.305–6.803 vs. 5.203–5.975 s). At 6.29M,
the 2.8% overall and 3.9% linear median changes are modest and
ranges overlap; no strong speedup claim at that size. No meaningful
peak RSS change at either size. Eighty-seven CSR, CG and transient
unit cases passed, including the 20,000-row equivalence test.

A separate 20,447,232-tet, one-step candidate check at the same cap
exactly matched the earlier frontier trace and ledger hashes at 509
iterations, with 2.112e-11 K field error, 3.444e-11 J geometric wall
error and 3.075e-11 J balance error. Its solver clock was 210.171 s,
including 162.654 s for the linear stage; peak RSS/virtual was
4,938,448/5,063,716 KiB. The older 230.276 s profile was not interleaved
with this check, so it is not a controlled speed comparison. One step is
not an endurance pass, and the hour target remains unverified.
The four-step wide smoke also preserved the prior full trace and ledger
hashes, matched the fresh native v2 restart suffix, and correctly
rejected the corrupt checkpoint and forced nonconvergence.

## Linear-solve phase split

The optional thermal timing observer also breaks the linear phase into
preconditioner setup (including cache lookup), CSR matrix-vector
products (including initial and true residual products), and
preconditioner applications (including finite-input checks and the two
triangular solves for IC(0)). Vector work, reductions, remaining
validation, solver bookkeeping and timer overhead are unclassified;
subtract the three disjoint totals from the parent linear time. The
count columns track CSR products, preconditioner calls and fresh IC(0)
factor builds. No inner clock is sampled without profiling.

In the launcher, `TOXAL_M1_PHASE_TIMINGS=1` now creates `full.cg`
as well as `full.phases`. For a manual witness use
`TOXAL_ENDURANCE_CG_TIMINGS=full.cg` together with
`TOXAL_ENDURANCE_PHASES=step.phases`; validate both with
`--phases step.phases --cg full.cg`. The CG child intervals must fit
inside their parent linear interval, and prefix records must agree with
the independently accepted field count. Forced linear failures do not
produce accepted rows.

At 20,447,232 elements, 6,500 MiB virtual cap, the one-step accepted
profile took 195.857 s on the solver clock. Of the 148.673 s linear
interval, IC(0) applications took 82.088 s (55.2%), CSR products
47.922 s (32.2%), and setup 1.096 s (0.7%); 17.568 s remains
unclassified. Counts were 509 preconditioner calls, 511 CSR products
and one factor build. Peak RSS/virtual was 4,938,156/5,063,728 KiB.
Temperature error was 2.112e-11 K; geometric wall error 3.444e-11 J
and balance residual 3.075e-11 J. Fields and the numerical ledger were
byte-identical to the previous frontier evidence. This is profiling,
not a matched speed comparison or an endurance result. The wide smoke
additionally verified exact v2 restart and both rejection controls.
Eighty-eight targeted solver tests and ten Python audit tests passed.

### Diagnostic FMA pilot (not a portable build setting)

The generic Linux CG object calls `fma` through libm. A diagnostic
archive replaced just that object, compiled with GCC
`-O3 -DNDEBUG -fPIC -mfma -ffp-contract=off`. Explicit `std::fma` calls
became hardware fused instructions; disabling implicit contraction kept
ordinary arithmetic separate. The stock archive and build flags were
unchanged. This pilot ran only on a CPU advertising AVX and FMA. Do not
apply `-mfma` globally or ship a build requiring it without verified
runtime dispatch and a portable fallback.

Three fresh processes for each version, in alternating order, each
accepted two steps on 786,432 tetrahedra. Median full solver time
4.608 → 3.645 s, linear time 2.775 → 1.818 s, and preconditioner
application time 1.872 → 0.943 s (49.6% lower). All six field and ledger
hashes matched; CG and setup counts were unchanged. The gain is for the
local diagnostic build on this fixture, not a claim for other CPUs,
for Windows, or for the full 20.45M case.

### Runtime dispatch for IC(0) application

On Linux x86-64 with GCC, the internal immutable IC(0) factor resolves
its kernel once using the compiler's runtime AVX and FMA predicates.
The two fused implementations cover compact 32-bit and native-width
indices. Only those functions carry the AVX/FMA target attribute, and
implicit contraction is disabled within them. They inline the same
explicit fused operations, division order and finite checks as the
portable triangular kernel. Factor assembly, the public IC(0)
implementation, sparse multiplication and solver stopping rules are
unchanged.

Other compiler/platform combinations use the portable kernel. To
force it everywhere, configure `-DTOXAL_ENABLE_X86_FMA_IC0=OFF`.
This changes only the dispatcher translation unit; no global
architecture flags are added. The local equivalence suites exercise
both index widths and overflow behavior, and compare the Linux
auto-dispatch and forced-portable builds. This is not a native
Windows test.

The runtime-dispatched and forced-portable builds were compared on
Linux/GCC 14.2 and Xeon 8573C logical CPU 0 under the same 6,500 MiB
address-space limit, with two steps per process and alternating order.

| Elements | Before/after runs | Solver median (s) | IC(0) apply median (s) |
|---:|---:|---:|---:|
| 786,432 | 3 / 3 | 5.391 → 4.142 | 2.128 → 1.056 |
| 6,291,456 | 2 / 2 | 79.841 → 61.697 | 34.291 → 18.973 |

The solver medians were 23.2% and 22.7% lower, respectively. The
temperature traces and energy/CG ledgers were byte-identical at both
sizes, with no meaningful change to peak RSS. One hundred targeted
tests passed in each build. The capable host chose the accelerated
variant only in the default build; the forced build selected portable,
and the disabled dispatcher's object contained no AVX FMA instruction.

At the 20,447,232-element frontier, one fresh process per backend at
the same cap took 196.624 s portable versus 159.348 s dispatched,
an observed 19.0% reduction in this pair. IC(0) application took
87.620 versus 49.677 s (43.3% lower); the CSR phase was essentially
unchanged (47.678 versus 47.496 s). Peak RSS was 4,938,572 versus
4,938,592 KiB. Both had 509 iterations, 511 matvecs and one factor
build. Output hashes matched each other and the preceding frontier
reference. This is a single paired step, not a sustained performance
median or an endurance pass. The dispatched wide four-step smoke
also recovered the exact v2 suffix and rejected corruption and a
one-iteration CG cap.

## Bounded four-step frontier stability check

`TOXAL_M1_MODE=frontier-stability TOXAL_M1_PHASE_TIMINGS=1
TOXAL_M1_VA_CAP_MIB=6500` runs four consecutive accepted steps on
20,447,232 tetrahedra. It saves the native v2 checkpoint after step 3,
checks the fresh one-step suffix exactly, and runs the original
iteration-cap and corruption rejections. The only success marker is
`FRONTIER_STABILITY_ONLY`; this is not an endurance pass, and the two-step
`frontier-replay` mode is unchanged.

All launcher modes now record `full.memory`. It distinguishes current
RSS/virtual size from process peak RSS/virtual size in KiB at each
committed frame, including the initial frame. A prefix audit ignores
an extra row whose field marker was not committed; a completed audit
rejects missing, extra or out-of-order rows, contradictory or decreasing
peaks and readings over the declared virtual cap. Linux sampled VmRSS
and getrusage peak RSS are independently accounted and may momentarily
disagree by a few pages; the virtual counters retain a strict bound.
These samples show
observed allocation behavior on this fixture, not a proof of
arbitrarily long memory stability.

For the eventual hour run, require a Linux host that can keep the
same process alive for more than one hour plus the fresh restart and
rejection checks. Use a single uninterrupted solve leg, a distinct
output directory with checked space, an explicit virtual limit, and
keep the phase/progress/memory ledgers until validation. Choose the
full step override from measured late-step intervals, with margin for
a faster run, then enforce both the 3,600 s and accepted-step gates.
An interrupted run is prefix evidence only; resurrecting it cannot
satisfy continuity.

### Allocation boundary and planning evidence

At 6,500 MiB three steps were committed in 439.880 solver seconds,
with no clean solver return. The step-3 checkpoint attempt then
failed with `std::bad_alloc`; the staged file was empty and did not
replace a canonical checkpoint. Current VA at that frame was
5,757,432 KiB. The checked mesh writer's face validation reserves
1,277,952 KiB for compact face records on this mesh; their sum
exceeds that ceiling. At 7,200 MiB the same four-step run completed
in 512.235 solver seconds. Peak VA reached 7,035,388 KiB after the
checkpoint (within 4 KiB of that sum), and peak RSS was 6,910,296
KiB. Errors stayed at or below 3.142e-11 K (temperature) and
4.258e-11 J (geometric wall energy). A 6,500 MiB two-step result
does not establish that the same cap can save a late checkpoint.

Use 7,200 MiB as the **observed** four-step minimum tested successful
budget, not a proven minimum or long-run bound. On a stable host of
similar size/speed, 36 steps is a planning starting point: late
solver intervals were 119–124 s, and allowing 15% faster per step
still points to about 36 steps. The actual 3,600 s stopwatch gate
remains authoritative. Plan for at least 2,014 MiB free at launcher
preflight and generous extra space. Reserve time for restart and
negative controls beyond the uninterrupted solver leg. Do not
transpose the failed 6,500 MiB prefix into the successful process or
launch the full test on a host with no process-continuity plan.

The 7,200 MiB run returned and the fresh native v2 restart recovered
the exact step-4 field/ledger suffix; the altered checkpoint and the
one-iteration limit both rejected. The checkpoint was 833,728,694
bytes. The 6,500 MiB prefix matched the first three steps of the
7,200 MiB trace and numerical ledger. The 3,600 s audit explicitly
rejected the shorter 7,200 MiB run. Eleven Python audit tests passed;
the numerical solver source is unchanged in this change.

### Bounding checkpoint face staging without weakening validation

Native checkpoint read and write now keep the original validation
rules but partition large face-key sorts. The least vertex of a face
selects a bin, so matching faces cannot straddle partitions. A histogram
counts records before allocating the staging array. For a compatible
bin distribution, the checkpoint sorter reuses a buffer of at most
16,777,216 face records (256 MiB with compact indices) rather than
staging all 81,788,928 records at once on the frontier mesh. Tetrahedron
geometry and duplicate validation remain unchanged and have their own
workspace. Winding, multiplicity and the original error precedence are
preserved across bins. If any single least-vertex bin is larger than
the staging target, the validator uses the original full staging path
rather than skipping validation or rejecting a valid high-valence mesh.
This is a bounded face-sort path where the histogram permits it, not a
global memory bound on all conceivable meshes.

The ordinary mesh validator and outward boundary output continue to use
the original sort. The checkpoint format and CRC do not change.

With partitioned validation, the formerly failing 6,500 MiB frontier
run completed all four steps and emitted the step-3 checkpoint. It
used 6,585,112 KiB peak VA and 6,459,820 KiB peak RSS. The previous
7,200 MiB run had reached 7,035,388 KiB peak VA, a 450,276 KiB
reduction in this measured envelope. The 6,500 MiB run had only
70,888 KiB of virtual headroom, so this is not a recommendation to
reserve no safety margin for a long process. Its four-step solver
clock was 567.335 s, not an endurance pass or evidence of a speedup.
The parameter and numerical gates were unchanged.

The 6,500 MiB run also passed the fresh native v2 one-step replay,
corrupted checkpoint and forced CG cap. Its checkpoint, complete field
trace and accepted energy/CG ledger matched the old 7,200 MiB test
byte for byte. Fifty-nine topology, checkpoint and transient unit
tests passed, including forced small bins and an oversized-bin
fallback that reproduces the original topology diagnostics.

### Optional early IC(0) release under a hard memory cap

`TOXAL_M1_EARLY_RELEASE=1` requests early retirement of obsolete IC(0)
factors and owned CSR matrices on an operator-cache miss. The default
is 0, which preserves the previous reuse policy. The selected setting
runs through the uninterrupted solve, fresh v2 replay, and both failure
controls, and is recorded in `status.txt`. This does not change the
minimum duration, minimum accepted steps, physical audit, or byte-exact
replay requirement. See [the opt-in's solver behavior and tradeoff](thermal-early-factor-release.md).
For an out-of-tree build, `TOXAL_M1_CORE_ARCHIVE` can specify the Release
static archive. It must match the headers in the supplied checkout.

The launcher verified both switch states with four steps on the wide
786,432-tetrahedron case. Fields, diagnostic ledgers, checkpoint and
fresh restart suffix agreed byte for byte. Both modes rejected a
CRC mutation and a forced CG iteration cap. These are smoke tests.

At 20,447,232 tetrahedra, four consecutive accepted steps completed
under 6,250 MiB with the option on, using a native v2 checkpoint
after step three. Measured continuous solver time was 587.350535 s;
witness time including callbacks was 609.962970 s. Peak virtual
memory was 5,729,188 KiB and peak RSS was 5,603,508 KiB. Compared with
the earlier 6,500 MiB default-policy frontier run, virtual peak
dropped by 855,924 KiB (about 836 MiB). The complete field history,
ledger and checkpoint were byte-identical. This is a memory result,
not a paired speed claim; the two runs took different times on the
host.

Independent maxima were 3.142e-11 K nodal error, 4.257e-11 J
geometric wall-energy error, 3.930e-11 J closure error, and 9.800e-14
true CG residual. These four steps are not sufficient for the one-hour
gate. A full 36-step setup was checked only through disk preflight:
the persistent volume had 1,071 MiB available versus 2,014 MiB needed.
A long-lived process and persistent backing space remain prerequisites.

The fresh 6,250 MiB v2 suffix matched both field bytes and ledger
bytes. Forced CG exhaustion published no new step; the CRC mutation
was rejected without publishing any field. The strict 3,600-second
check also rejected this run, as it should. The only positive
classification is `FRONTIER_STABILITY_ONLY`.

### Optional bounded storage for continuous runs

`TOXAL_M1_TRACE=bounded` records SHA-256 and the exact byte count for
each independently verified field, then keeps raw frames from the
checkpoint step onward. The default `all` still preserves every raw
frame. The collector rejects short or excessive streams. The completion
audit requires exactly one ordered manifest row per field and rehashes
every retained frame. Pre-checkpoint raw data is *not* reconstructible
from the manifest. The physical checks, energy/CG ledger, process
return, solver stopwatch, and memory limits are unchanged. A fresh
native v2 restart still requires a literal byte-for-byte suffix and
ledger match. The rejected cap run may only emit the checkpoint field.

On the 786,432-element four-step smoke run, all five recorded digests
match the independent default trace. The checkpoint, accepted and
restart ledgers, retained suffix, and capped prefix matched byte for
byte; both negative controls passed. Sixteen unit tests covered the
existing monitors plus partial streams, reordered or invalid manifest
entries, changed raw suffix, missing solver return and a short clock.

For a planned 36-step frontier run, preflight dropped from 2,014 MiB
to 1,174 MiB, with 1,229 MiB available post-deduplication. The estimate
includes the native textual checkpoint (mesh coordinates and indices,
field and header), both raw suffixes and the rejection prefix. The
directory stays locked against duplicate runs externally; neither
successful preflight nor a saved prefix is an endurance pass.

### Separate 30-minute runs

`TOXAL_M1_MODE=half-hour TOXAL_M1_TRACE=bounded` runs the same frontier
mesh, physical gates, fresh native v2 restart and two failure controls
with an independent 1,800 solver-second threshold. Its completion
marker is `HALF_HOUR_VERIFICATION_PASS`, never the M1 one-hour marker.
The optional `TOXAL_M1_HALF_STEPS` plans 12–32 steps (18 by default)
without weakening the stopwatch or validation gates. One-hour runs
still require 3,600 solver seconds and use their own override.

The first 36-step candidate on the bounded path was interrupted after
three accepted steps when the host boot identity changed. The persisted
verified prefix spans 429.921638 solver seconds with no return marker;
it is neither a 30-minute nor an hour pass. Do not stitch it into
another process's clock or treat an absent failure line as a pass.

For an end-of-day inventory, pass the distinct launcher output
directories to `verification/experiments/summarize_thermal_m1_runs.py`.
Only pass `--active PATH` after confirming the supervisor has the
single-run lock and that process belongs to that path. The summary
checks completed duration markers against exact step counts, solver
return, clock, progress, memory and ledgers, and does not count duplicate
copied runs, interrupted prefixes, or short diagnostic modes. It
summarizes launcher evidence and does not replace the launcher's
byte-exact restart and two rejection checks.

### Separate compact evidence and raw scratch

For disposable raw storage, combine bounded trace mode with the
optional `TOXAL_M1_DURABLE_DIR` set to a new directory on persistent
storage, and choose a different new raw output directory. The durable
directory receives flushed progress, digest, accepted energy/memory,
restart and failure ledgers, launcher status, and, after full positive
and negative checks, the hashes of the raw artifacts. The solver, raw
restart suffixes and native v2 checkpoint remain on raw scratch.
If scratch disappears, the manifest and logs remain inspectable but
the deleted byte streams cannot be replayed. This does not preserve
the solver process across a reset or change the duration gates.

Verified through the actual 786,432-tetrahedron four-step smoke and
both negative controls. Bounded suffix and fresh restart compared
byte for byte before hashing. The durable-only rollup still labels the
completed smoke diagnostic-only with zero endurance passes when the
raw directory is made temporarily unavailable. If raw scratch is
tmpfs, account for the raw allocation in host RAM as well as the
separate enforced virtual memory limit on the solver.

### First measured half-hour pass on the frontier mesh

A single supervised run of 20,447,232 tetrahedra returned normally
after 16 accepted steps and 2,035.234044788 solver seconds at a
6,500 MiB virtual limit (peak VA 5,756,344 KiB, RSS 5,631,056 KiB).
The independent gates verified 17 fields: worst nodal error
4.6701e-11 K, wall energy error 4.3698e-11 J, and closure error
3.9298e-11 J. The native v2 checkpoint at step 14 replayed two
fresh steps with a byte-identical field and ledger suffix. The
forced CG cap published no new step and a valid-format CRC mutation
was rejected before any output. This is one half-hour pass, not a
one-hour M1 completion. Elapsed solve-witness time including callbacks
was 2,059.184 s; the independent restart and negative controls came
after the continuous initial solver clock. Persistent raw artifacts
from this run were not uploaded. A separate hour attempt was launched
using bounded temporary raw storage and durable compact evidence.

### First verified one-hour pass

One uninterrupted solve returned normally after 34 accepted steps on
20,447,232 tetrahedra, with 4,765.293963557 seconds (79 minutes 25
seconds) of solver time at a 6,500 MiB virtual limit. Thirty-five
fields and all 34 ledger rows passed the independent gates. Peak
virtual and resident sizes were 5,729,180 and 5,603,336 KiB. The
largest nodal and independently checked geometric wall-energy errors
were about 6.83e-11 K and 7.02e-11 J. All 17 overlapping field digests
and 16 accepted ledger rows matched the separate completed half-hour
run exactly on a different host boot.

A fresh native v2 restart from step 32 reproduced the last two steps
with byte-exact field and ledger data. The CRC mutation was rejected,
and the one-iteration CG cap produced no new accepted frame or ledger
row. The final launcher marker is M1_VERIFICATION_PASS. The separate
half-hour remains one pass; it is not counted twice. No production
solver change was introduced by storing this evidence. Raw files are
not part of the private compact recovery ZIP.

After a completed bounded run, with the single-run supervisor lock
held, `verification/experiments/archive_thermal_m1_raw.py PROOF RAW
ARCHIVE.tar.zst` checks the exact path recorded by the launcher,
validates the named raw artifacts against its final digest listing,
and byte-compares the compressed archive against the originals.
Without `--release`, raw files are untouched. A release after verified
copy can free RAM-backed scratch between repeats, without discarding
the only validated copy. The separate compact proof is retained and
the large archive remains local.

A second independent half-hour test at the same 20,447,232-element
fixture and 6,500 MiB limit completed 16 accepted steps in
2,185.688006974 continuous solver seconds (36 minutes 25.7 seconds).
The 17 field digests, complete energy/CG ledger, fresh replay ledger,
and native checkpoint hash are identical to the first 16-step run,
even though the stopwatch differed. Both fresh replay and the capped
and corrupt failure controls passed again. This demonstrates repeatable
numerics, not a speedup. The guarded archive tool ran on the actual
test artifacts and revalidated the lossless 154 MiB local archive
before releasing only their duplicate scratch copies.

The second independent hour pass completed the same 34 accepted steps
in 4,444.198080898 continuous solver seconds (74 minutes 4.2 seconds)
on the same mesh and 6,500 MiB cap. All 35 field digests, the accepted
and replay ledgers, the native checkpoint, both raw suffixes and the
capped prefix matched the first hour run byte for byte. Both fault
controls passed. To avoid a duplicate large archive, hashes from the
existing verified archive members were recalculated and compared to
the new scratch bytes before releasing the new copies. The timings
are separate observations of the same solver configuration, not a
code speedup. The running inventory now has two hour and two
half-hour passes (the uncompleted hour candidates are not counted).


The third independent half-hour test completed 16 accepted steps
on the same 20,447,232 tetrahedra and 6,500 MiB virtual cap.
Its continuous solver runtime was 2279.221053528 s, peak
RSS 5630696 KiB, and peak virtual size
5756344 KiB. All 17 field digests, the original and
replay ledgers, the checkpoint SHA-256 and all raw state/suffix
digests exactly matched the earlier half-hour test. The fresh replay
and both rejection controls passed. A locally verified compressed
archive retains the full raw state; the recovery ZIP omits it.
The supervised total is two full-hour and three half-hour passes,
excluding interrupted attempts; timings are not a speedup claim.


The third independent full-hour test accepted 34 steps on the unchanged
20,447,232-tetrahedron fixture, with 6,500 MiB virtual cap and
4836.834684438 seconds of continuous solver runtime. The sampled
peaks were 5603604 KiB RSS and 5729180 KiB
virtual space. All 35 field digests, accepted and replay ledgers, native
checkpoint, and raw state/suffix artifact digests matched the prior full
run exactly. Both fresh restart and rejection controls passed. The
verified supervised inventory now totals three full and three
half-hour passes. This repeated measurement is not a speed claim.


The fourth independently supervised half-hour run completed 16 steps on
20,447,232 tetrahedra at 6,500 MiB, with 2267.447270518 seconds
of continuous solver runtime and measured peaks of 5630944 KiB
RSS and 5756344 KiB virtual space. All 17 field digests and
both ledgers, the native checkpoint and raw artifact digests equal the
last half-hour run. Fresh exact replay and the two failure controls
passed again. The completed inventory is three hour and four half-hour
runs; clock variation is not an algorithmic speedup.


The fourth independently supervised hour run completed 34 steps on
20,447,232 tetrahedra at 6,500 MiB, with 4638.512735240 seconds
of continuous solver runtime and measured peaks of 5603272 KiB
RSS and 5729180 KiB virtual space. All 35 field digests
and both ledgers, the native checkpoint and raw artifact digests match
the previous hour run. Fresh exact restart and both failure controls
passed. The completed inventory now has four hour and four half-hour
runs; timings of the unchanged fixture are not a solver speedup.


The fifth independently supervised half-hour run completed 16 steps on
20,447,232 tetrahedra at 6,500 MiB, with 2270.442103253 seconds
of continuous solver runtime and measured peaks of 5631156 KiB
RSS and 5756344 KiB virtual space. All 17 field digests
and both ledgers, the native checkpoint and raw artifact digests match
the previous half-hour run. Fresh exact restart and both failure controls
passed. The completed inventory now has four hour and five half-hour
runs; timings of the unchanged fixture are not a solver speedup.

### Resource preflight without launching the solver

Use the same mode, step plan, raw trace setting and virtual limit planned
for a real run, with `TOXAL_M1_PREFLIGHT_ONLY=1` and a fresh output
directory. For example, from a built checkout:

```sh
TOXAL_M1_MODE=full TOXAL_M1_FULL_STEPS=34 TOXAL_M1_TRACE=bounded \
TOXAL_M1_VA_CAP_MIB=6500 TOXAL_M1_PREFLIGHT_ONLY=1 \
bash verification/experiments/run_thermal_m1_endurance.sh . ./new-preflight-output
```

The launcher writes the available and required scratch MiB and then stops.
With a separate durable evidence directory, the launcher also requires a
32 MiB reserve for the logs and manifests before it builds or launches the
witness. When both output paths share a filesystem, it checks the combined
raw requirement and durable reserve against the same free space. The
reserve is a preflight guard, not a quota or a promise of future space.
A successful result is classified as `preflight_only` by the rollup, with
zero fields, steps and solver seconds. It cannot count as an endurance
pass and does not demonstrate allocation headroom, uninterrupted host
availability or actual solver completion. After a preflight, use a
different output directory for the real run. The normal run path
and the 3,600-second gate are unchanged.

On the Linux 8370C replay environment the 34-step frontier plan checked
1,333 MiB available against a 1,174 MiB requirement, at a planned
6,500 MiB virtual limit. No frontier solver process was started.
A clean Release build passed 662 unit tests and 126 CTest groups. Two
separate 786,432-tetrahedron, four-step smoke runs (bounded and
unbounded raw traces) used 8.676 and 8.834 solver seconds, with peak
RSS 275,428 and 275,496 KiB. Their five field digests, ledgers,
checkpoint SHA-256 and fresh replay suffix bytes matched across trace
modes. Both rejected the corrupted checkpoint and forced one-iteration
solve. A separate intentional interruption preserved two accepted
steps and their original prefix but produced no return marker. Neither
the resource check nor these diagnostic runs count as endurance passes.
