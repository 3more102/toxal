# Generation 5 wave 1 integrated research preview

Seven individually verified research tracks integrated into the exact Generation 4 research RC. The default branch is unchanged.

- Native CMake/Ninja build: 138 actions. Full CTest: 170/170 passed (235.60 s local).
- Independent wave 1 gate: all seven benchmark drivers linked against the identical integrated core; two replays, 51 scientific CSV hashes identical. Timing files explicitly excluded.
- Native spectral order: 12 eigensolves, 288 shifts, 72 prefix audits per replay; 222 resolved shifts, 66 explicit near-singular abstentions.
- Spectral sensitivity: 21 cases, independent projector/derivative comparisons and degeneracy checks.
- Functional certificates: 56 native cases, 112 independent sparse primal and 96 dual solves per replay, plus exact rational checks.
- Coupled diffusion: 18 assembled operators, 72 actual CG solves, 36 inverse actions.
- Thermal reduced basis: 3 refined fixtures, 62 independent sparse full solves, 170 greedy predictions, 36 heldout route checks.
- Passive dispersion: 22 native fits per replay, weighted-J independent rank and holdout checks; ambiguous models withheld.
- Local Lorentz: 40 midpoint and 40 exact local multi-step runs, independent 70-digit solution, max observed exact component error 1.33e-15.

Run `bash verification/ci/generation5_wave1.sh CHECKOUT BUILD NEW_OUTPUT` after a successful Release build; the preceding Generation 4 research gate remains available. The recorded evidence is software numerical verification of declared synthetic models, not physical testing, production certification or GPU performance. Compact reference CSVs have only line-ending normalization.
