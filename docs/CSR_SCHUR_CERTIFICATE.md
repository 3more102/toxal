# Finite CSR Schur-complement response and sign certificate

For a symmetric block system [A B; B^T C], eliminate the interior A to
obtain the finite response S = C - B^T A^-1 B. Given arbitrary trial interior
solutions X, the earlier block response certificate provides L_K <= K <= U_K
in Loewner order with a strictly positive interior comparison witness. It
follows that C-U_K <= S <= C-L_K. This implementation preserves the matrix
order through floating-point subtraction: each exact represented subtraction is
enclosed with the integer product accumulator; off-diagonal rounding enclosures
are dominated by outward diagonal row padding. The resulting represented
symmetric bounds satisfy L_S <= S <= U_S.

An optional positive port weight vector provides a sufficient PSD witness
for L_S: each row's weighted diagonal must dominate the weighted absolute
off-diagonal sum, checked by exact accumulator sign. An optional nonzero
direction z provides a separately outward-enclosed scalar z^T S z.
A strictly negative upper directional bound certifies a negative direction.
These checks cannot confuse failure to certify with an indefinite matrix.
A singular response can remain undetermined near rounding boundaries. An
interior that is SPD but lacks the chosen positive comparison witness is
also deliberately not certified. This is not complete inertia determination.

Native benchmark: deterministic dyadic 2/8/24 interior rows and 2/4/8 ports,
five signed diagonal shifts around a weighted singular network, with zero,
perturbed and exact interior trials. The independent Python rational
elimination checks both Loewner differences and exact probe bounds;
status claims are checked using exact PSD elimination or a negative probe.
No physical passivity, equipment, continuum, measurement, or general solver
performance guarantee is implied.

Replay:
```bash
verification/experiments/csr_schur_certificate/run.sh . /tmp/toxal-schur
```

Observed deterministic benchmark results (135 declared matrices):
zero trial: 45/45 sign abstentions, median probe width 1079.048828125;
perturbed trial: 8 negative directions verified, 37 abstentions, median
width 26.846801758; exact dyadic trial: 18 negative directions verified,
18 nonnegative witnesses, 9 zero-shift abstentions, median width
1.447730824e-13. Each replay independently checks 288 PSD differences,
1,620 additional directional enclosures, and 630 rational RHS solves.
The zero-shift abstentions are expected: exact trial solutions do not
guarantee a trustworthy binary64 sign near a singular port response.
