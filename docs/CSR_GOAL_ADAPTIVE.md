# Bounded adaptive goal-functional correction

The weighted CSR certificate in the preceding research track establishes
an interval containing `c^T A^{-1} b` for the represented finite symmetric
matrix, provided the caller's comparison-weighted coercivity witness is
strictly positive. This track uses those certificates to choose actual
native CG corrections. The new API does not require separate primal and
adjoint residual convergence if the desired functional interval is already
adequately narrow.

For the last accepted primal and dual approximations, compute exact-fused
residuals, then run at most the allowed inner CG iterations per side. If a
native CG limit result contains finite corrections, it may be evaluated; a
nonfinite/breakdown result is not adopted. Candidate points are formed by
representable FMA updates of the primal only, dual only, or both, over the
finite dyadic trial scale list. Every candidate is verified from scratch
using the unchanged T01 goal certificate. In the final iteration-budget
fragment, the larger weighted residual is attempted first.

The algorithm retains an intersection of all **accepted** certified
intervals. Within a round all candidates start from the same committed
pair; the chosen pair is the one yielding the narrowest strictly improved
intersection, with deterministic traversal-order tie-breaking. Rejected
trials change neither committed pair nor published intersection. If two
independently certified intervals are disjoint, fail closed with
`CertificateConflict`; no endpoint is then considered qualified. The
last-certificate object describes the last accepted pair and is separate
from the cumulative intersection.

A reported width uses an outward upper bound on full width, so
`GoalMet` implies the requested **absolute full-width tolerance**.
`RoundLimit`, `IterationBudget`, `Stagnation`, or `InnerBreakdown`
return the last still-certified interval when one exists, not a claim
of goal tolerance or of solver convergence. `CertificateUnavailable`
means no initial enclosure could be established.

Maximum rounds, per-side inner counts, total native CG iteration budget,
and backtracks are all bounded. Up to two native CG correction solves and
3*(backtracks+1) candidate certificates per round are performed. Reported
native iterations and certificate evaluations include rejected candidates.
The baseline comparison runs are separate and explicitly reported.
The existing standalone CG and T01 certificate APIs are unchanged.

## Reproduce

```sh
bash verification/experiments/csr_goal_adaptive/run.sh CHECKOUT NEW_OUTPUT
```

The scoped native suite and actual adaptive benchmark run at O1/O2.
Independent Python Fraction elimination solves each represented SPD problem
exactly and checks all published intersections, widths, acceptance choices
and counters. Budget-matched control runs are numerical examples rather
than a general improvement guarantee. Requires the T01 numerical
assumptions: nearest binary64 rounding, gradual underflow, no unsafe
fast-math, positive declared comparison weights.

This certificate is for a finite represented model, not measurement,
continuum discretization, physical hardware or production qualification.

## Verified numerical outcomes

Fresh exact-parent scoped native O1/O2 replays each passed 81/81 tests
(75 retained, six new), and executed 64 declared synthetic cases with
dimensions 4--32 and per-case iteration budgets 2, 6, 20, or 80.
All 64 exact-rational goals and every committed interval were independently
enclosed. Fourteen cases met the requested full width of 1e-7 (largest
accepted width 2.5633e-8); fifty remained honestly budget-limited. Across one
replay, the 166 accepted rounds included 30 primal-only, 12 dual-only, and
124 joint corrections; native CG consumed 1024 iterations and the
certifier was evaluated 1366 times. Six scientific CSVs were byte-identical
across both builds.

Median interval width reduction from the initial enclosure was 872x.
This does not establish superiority over ordinary CG: for controls using
no more than the realized adaptive CG work, the adaptive interval was
narrower/tied/wider in 26/9/29 cases versus primal-only CG, and 12/8/44
cases versus balanced primal/adjoint CG. Restart and extra certificate
costs are not included in those iteration comparisons. A continuous CG
solve with the same budget can be preferable. The distinctive result is
transactional, bounded, verified goal enclosure rather than a universal
convergence or performance improvement.
