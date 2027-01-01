# Piecewise passive finite thermal RC semigroup with capacity jumps

Each segment defines finite capacities, conductance graph, sink and signed source power, duration. Between segments the explicit model applies instantaneous enthalpy-conserving jump: x_i^+ = (C_i^-/C_i^+) x_i^-. The jump conserves declared signed relative heat C*x in exact arithmetic; it is not a temperature-hold or physical material-transition assertion. Zero-duration segments can still enact the jump; no hidden ambient shift or extra energy is inserted.

Each constant segment uses native affine uniformization. The carried temperature truncation estimate multiplies by the largest positive capacity ratio at a jump, then adds the local segment estimate by substochastic semigroup contraction. Prior temperature truncation into integrated sink is bounded by duration times sum(sink) times the carried estimate before adding local sink truncation. Explicit limits on segment count, total slices, total charged operator work and final accumulated estimates return empty field and ledger if not reached. The per-segment ledger reports before/after jump stored energy, observed jump numerical defect, final stored energy, injected/sink heat and cumulative temperature/sink truncation estimates. Final observed balance subtracts sink and adds the explicitly reported jump rounding defect.

The estimates are numerical evaluations of analytical truncation expressions for the declared piecewise finite model; they exclude floating-point rounding, physical modeling, and continuum discretization error. Signed values are relative to a fixed declared reference. No physical testing, universal stability/speed, or certified floating-point bounds are claimed.

Run the scoped native and independent SciPy/mpmath checks:
```sh
bash verification/experiments/scheduled_driven_graph/run.sh . NEW_OUTPUT O2
```
Reproducible native output contains final field and separate segment ledger. Independent references use augmented matrix exponentials and explicit capacity conversion. Earlier homogeneous and affine native controls are retained.
