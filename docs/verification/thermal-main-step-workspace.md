# Transient heat step workspace at 9.44 million elements

The fixed-step kernel validates each Crank–Nicolson weighted load in the
previous order (Neumann, Robin, prescribed values, volume source), maintains
the same individual binary64 weights and ordered long-double sums, and
recomputes the individual weights when building the right-hand side instead
of materializing separate dense vectors. Per-energy finite-range checks
remain at the diagnostic. Boundary shift and current product buffers are
released before CG, and the existing RHS is overwritten with the correction
load. The boundary-coupling and constraint reaction arithmetic is unchanged.
The option layouts, solver tolerance and checkpoint format do not change.

The 128×128×96-box grid has 9,437,184 tetrahedra and 1,614,177 nodes,
50% more elements than the previous 6.29M test. For this case with dynamic
volume and Robin loads, the retired allocations at entry to CG amount to
five field-length vectors, or approximately 61.6 MiB of live double
storage. Heap behavior and the phase at which peak memory is reached
determine the whole-process difference.

## Uncapped results

At 10⁸:1 conductivity contrast, with a manufactured moving-reference field
and time-dependent heat capacity, previous and candidate emitted the same
38,740,248-byte field trace (SHA-256
`607471cb1d91eaaf31ca852a3442482fc4a2c0edbf479ef40277da494fc84323`)
and the same physical and CG metrics across both advanced steps. The
maximum field error was 8.92e-12 K, direct wall exchange error 1.41e-11 J,
and discrete balance error 1.34e-11 J. Both required 762 total CG iterations.
Peak RSS was 5,323,748 versus 5,273,308 KiB (~49.3 MiB lower); virtual peak
6,084,104 versus 6,033,664 KiB. Wall-time samples are reported in the CSV;
other workload overlap makes them unsuitable for claiming a speedup.

The 2,359,296-tetrahedra mixed fixed/time-dependent Robin fixture exercises
both dynamic conductivity and dynamic capacity. Its bit-identical traces
included full fields, diagnostics and CG history (SHA-256
`66903181e0ce06d9a6e2aebdb4e99617efa345156a8bd83fe63ad31885bc6539`).
The 786,432-element control supplied negative conductivity at the final
sample of the affected endpoint (3,145,728) and both archives rejected it,
leaving the same two valid frames only. At unit scale, a manufactured
affine field with variable capacity independently checks the sum of
simultaneous source, Neumann, Robin and Dirichlet contributions. All 52
CTest groups passed (484 unit cases).

Run `verification/experiments/run_main_step_workspace.sh PREVIOUS_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY [LINUX_VA_CAP_MIB]`
after building both archives with the same compiler and Release flags.
A virtual address-space cap is not an RSS limit and can differ by allocator
and platform.

An additional GCC/Linux probe compiled only the step translation unit with
`-mlong-double-64` for both versions, then linked it ahead of the corresponding
Release archive. On the 786,432-element moving-reference case these two
versions matched in field bits and diagnostics (direct exchange error
4.87e-12 J and balance 7.71e-12 J). This probes a binary64 diagnostic
accumulator; it does not constitute native Windows verification.

## Equal-budget negative control

Under the same 5,920 MiB Linux **virtual address-space** cap, the candidate
replayed all 38,740,248 bytes exactly against its uncapped trace. The
previous archive stopped with `std::bad_alloc` after its two valid
frames (25,826,832 bytes, exact prefix). It did not emit the second
evolved frame. The capped candidate peak was 6,033,664 KiB of virtual
space and 5,273,284 KiB of RSS. This discriminating cap applies to the
measured high-contrast moving-reference fixture, not all material models;
in the smaller mixed fixture virtual peak actually increased even though
RSS was slightly lower.
