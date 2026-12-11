# Direct Dirichlet projection for the transient heat solver

This candidate builds the Dirichlet-constrained thermal solve matrix
directly from the already canonical CSR left-hand side. A free row
keeps only free-column entries, and a constrained row gets its unit
diagonal. Removed free–constrained entries go into the prescribed
boundary-shift list in the original row/column order. The original
left-hand side remains available for heat-reaction diagnostics.

The projection counts the exact output sizes before reserving. It
does not build a volume-scale triplet buffer or a per-row tree, and
it does not re-accumulate already unique entries. With no constraints
it simply takes a copy of the canonical matrix. The test compares
the result and ordered coupling lists with the old triplet computation
for all 256 masks of a sparse matrix (including empty rows and a
subnormal entry), and checks invalid dimensions.

Operator preparation now borrows conductivity matrices when they
need no film terms and releases any adjusted-operator storage before
projection. The original static-then-time-dependent film sums are
still performed separately and in their original order. CG settings,
time stepping, cache identity, reaction computation, public API
and public matrix data layout are unchanged.

## Reproduction

Build the previous static-streaming revision (`8b95699`) and this
candidate as Release archives. Run from the candidate source tree:

```sh
verification/experiments/run_main_thermal_projection.sh \
    "$PREVIOUS" "$CANDIDATE" /tmp/thermal-projection-evidence
```

Both binaries use the previous public headers. The runner executes
two pairs, in alternating order, for each of the previously qualified
2,359,296-cell witnesses: all-static materials and both materials
time-dependent. Each has fixed and time-dependent Robin films and
an independently manufactured temperature and heat balance at
10,000:1 conductivity contrast. The trace includes all observed
fields, physical-energy diagnostics, and linear convergence data.
The last-sample negative conductivity injection must reject the last
endpoint and preserve exactly the valid two-field prefix.

## Verified results

Linux x86-64, GCC 14.2. All 52 CTest entries passed (473 unit cases).
The 2,359,296-cell results below are medians of two sequential trials
per executable, with launch order reversed on the second trial.

| Materials | Peak RSS, previous → projected | Reduction | Solve time, previous → projected | Max field error | Max signed reaction error |
| --- | ---: | ---: | ---: | ---: | ---: |
| static | 2,310.8 → 1,742.2 MiB | 24.6% | 25.30 → 24.75 s | 6.44e-10 K | 2.73e-07 J |
| dynamic | 2,177.5 → 1,720.7 MiB | 21.0% | 30.28 → 27.07 s | 7.64e-10 K | 2.83e-07 J |

All four traces matched byte for byte within each material case.
Both used 420 total IC(0)-preconditioned CG iterations. No broad
timing claim follows from two trials.

The negative conductivity injection failed on sample 9,437,184.
Both rejected the endpoint and kept the same 6,606,912-byte prefix
(SHA-256 `4f7fe6b44bffab8c3b086a6def00f297594b73f8974e67b7e960237d47119631`).

Both candidate cases completed with identical traces under **2100 MiB**
of virtual address space. Each previous executable threw `std::bad_alloc`
under the same limit after writing only the valid 6,606,912-byte prefix.
The virtual address-space limit is not peak RSS.

[Raw numerical measurements](thermal-main-dirichlet-projection.csv) ·
[Endpoint rejection](thermal-main-dirichlet-projection-fault.csv).

The [material-endpoint follow-up](thermal-main-endpoint-cache.md)
removes repeated and obsolete operator storage while retaining exact
cache identity.
