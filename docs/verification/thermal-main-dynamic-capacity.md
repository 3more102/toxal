# Selected reaction rows and conservative variable-capacity qualification

Transient Dirichlet reactions now evaluate only the constrained rows of the
unmodified left-hand operator. Save only the matching physical RHS entries
before boundary elimination. Both the whole CSR product and the new
single-row operation use the same ordered fast dot product and the same
exact binary64 fallback on cancellation or overflow. This changes neither
the matrix used by CG nor the order of summing constraint reactions. The
unit test includes finite rows, subnormals, cancellation of individually
overflowing terms, an empty row and NaN propagation, plus invalid indices
and input lengths.

## Physical control

A two-layer slab has a conductivity ratio of 10⁸:1 and positive volumetric
capacity `C(x,y,t)=c(x)(1+y)(1+t/4)`. The P1 exact temperature is
`T=300+2t+(40+20t) phi(x)`, where `phi(0)=0` and `phi'=1/K`.
Matched Robin exchange is imposed at the right wall. The time-dependent
volume source is manufactured from the derivative of **C×T**, not C×T′.
A moving reference `r=300+2t` changes this source by
`-(C r)' = - C r' - C' r`. The benchmark prescribes and tests the
referenced formulation; it does not add an automatic reference transformation.

Both Crank–Nicolson steps independently check all nodal temperatures,
heat content, signed weak reaction, right-wall Robin exchange, integrated
source, and geometric left-wall heat flow. The geometric result uses P1
boundary-tetrahedron gradients rather than the assembled residual. The
two endpoint samples integrate the time-linear conservative source exactly
for this problem.

The wrong-reference negative control drops `C' r`, i.e. produces a
different model. It still passes the solver's **discrete energy closure**
with a residual below 1 μJ, but the independent analytical field check
rejects it. The other negative control solves the correct absolute model
and tests rejection by the optional closure limit before its first evolved
field is emitted. These exercise distinct failure modes; a good balance
alone cannot validate model inputs.

## Running it

Build the baseline and candidate in Release, then run:

```bash
verification/experiments/run_main_dynamic_capacity.sh PREVIOUS_CHECKOUT CANDIDATE_CHECKOUT NEW_OUTPUT_DIRECTORY
```

The Linux runner compares full raw binary64 field traces between versions
and exact reported metrics except for time and memory. It checks all four
cases in both versions, including the exact number of fields emitted on
rejection. For peak memory it reports process RSS and virtual address
space separately. The solver timer excludes mesh and fixture creation;
single samples are not a general speedup claim.

## Scale and discrimination

The large grid has 6,291,456 tetrahedra (128×128×64 boxes),
1,081,665 nodes, and 8,385 prescribed nodes. The diagnostic dot product
visits only those 8,385 rows, skipping 99.22% of the previous reaction
matrix-vector rows. This removes about 16.44 MiB of dense reaction-specific
vector storage at the diagnostic stage (two full-length vectors versus
one packed vector). It does not reduce the amount of matrix data assembled
or the number of rows in each CG iteration, and a process-wide memory
peak can occur before diagnostics.

On this grid the two versions produced identical 25,959,960-byte field traces
(SHA-256 `aad2eb2b1cfc0fdf7877413589c0042c4ca831a66085d4d3b36c3072d7bc7dcf`)
and identical reported numerical diagnostics. Max temperature error was
4.64e-11 K, direct signed wall-flux error 1.39e-11 J, and closure error
2.18e-11 J. The wrong-reference control had 13.14 K field error despite a
5.33e-9 J closure; the correct absolute 10⁸:1 control stopped on its first
evolved step at -1.81e-3 J closure. See the CSV for raw memory and timing samples;
they do not establish an end-to-end speedup. All 52 CTest groups (483 unit cases)
passed with the candidate.
