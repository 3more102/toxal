# Binary log-scattering composition for coherent repeated optical cells

This opt-in normal-incidence finite model repeats a passive scalar
nonmagnetic layer sequence with the same real exterior reference index
at each cell port. Adjacent cells remain coherent, with no extra
spacer or phase randomization. The forward and reversed unit-cell
log-stack solves establish the two reflection amplitudes and reciprocal
transmission. Repetitions use binary exponentiation of the scattering
star product, logarithmic transmission amplitude and principal phase.
No full repeated layer list or exponentially growing transfer matrix is
needed. Cost after the base solves is O(log N), with constant-size state.

For consecutive cells A,B the internal coherent denominator is
D=1-r_AR*r_BL. The reciprocal t is t_A*t_B/D, so its logarithmic
magnitude and phase add/subtract directly, even when linear transmitted
power underflows. Reflection corrections are t_A²*r_BL/D and
t_B²*r_AR/D added to the original outer reflections. Exponentiate
only those round-trip correction magnitudes, never invert a tiny t.
The returned R/T and logarithmic T are numerical finite-model results.

Important numerical limitation: near a resonant almost-closed coherent
cavity, a binary64 base reflection may have lost the information needed
to resolve D. The code **withholds** such responses rather than claiming
a transmission from false subtraction. A heuristic uncertainty screen
propagates reflection errors and log-amplitude/phase errors through each
composition. For excessive feedback condition, accumulated diagnostic
or failed passive energy sanity checks, no response is exposed.
The diagnostic is not an interval error certificate and does not
guarantee all exact resonances are detected. Large N amplifies phase
uncertainty even if the number of compositions is small. The same
finite passive scalar domain and phase-resolution policy as the
ordinary logarithmic stack apply. Repetition count is a positive
64-bit integer; no hardware, continuum or material-validation claim.

Independent replay uses 100-digit unscaled complex characteristic
matrix powers, rather than the scattering composition. Moderate-N
cases also build the actual repeated layer list and compare the existing
native one-pass logarithmic response. Requires mpmath.

```bash
verification/experiments/optical_repeated_stack_log/run.sh . /tmp/toxal-repeated-stack
```

Observed 84-case benchmark: 62 resolved responses, 13 diagnostic
abstentions, nine near-cavity abstentions; 13 resolved linear-power
underflows retained finite log(T). Forty-six resolved moderate-N cases
also matched expanded native stack evaluation. The largest resolved
declared repetition count was 1,000,000,000, with 41 star compositions,
finite log(T)=-502654824.60036 and zero linear T. Maximum absolute
independent reference errors: log(T) 1.016e-8 (including that large
attenuation), wrapped phase 2.521e-8 rad, complex reflection 1.128e-11.
Maximum resolved expanded-stack discrepancy 2.256e-11. These are
benchmark observations, not universal error bounds or claims that
all large repetitions can be resolved.
