# G6T03 — grounded steady passive graph reduction

For a finite conductance graph, balance is `L x = q`, where each positive edge contributes a symmetric conductance, and sinks are nonnegative conductances to a fixed zero reference. Every connected component must contain a sink. Eliminating node u with pivot p = s_u + sum_j g_uj gives:

- g_ij += g_ui g_uj / p for each neighbor pair
- s_i += g_ui s_u / p
- q_i += g_ui q_u / p
- x_u = q_u / p + sum_i (g_ui / p) x_i

These are the Schur complement and its affine reconstruction in exact arithmetic. The algorithm avoids subtracting nearly equal positive conductances in the reduction itself, preserves graph passivity analytically, and selects minimum current degree with original-index tie breaking. It uses sparse adjacency maps, bounded active edge count, and explicit work budget. All-eliminated graphs are supported; ungrounded components, representational failures and budget exhaustion return no partial model.

The result is **steady-state only**: original transient capacities, initial states and time constants are not preserved. Reduction uses long-double working arithmetic and binary64 reduced graph exports; it is not a rigorous interval enclosure, and extreme dynamic ranges can lose small increments. Work is an operation ledger, not measured execution time; peak active edges is a graph storage proxy, not total process memory or a universal scalability claim. Retained solution is supplied by the caller; no dynamics, hardware, fabrication or safety certification is implied.

## Reproduction

From source root: `bash verification/experiments/passive_graph_kron/run.sh . /tmp/kron O2`.
Needs C++20 compiler and Python with SciPy/NumPy. Driver performs genuine native star-mesh reductions and reconstruction; benchmark-only dense reduced solve is not part of the API. Independent Python assembles the original SPD matrix directly, solves it and compares Schur matrix/source by elimination through SciPy dense solves. Four graph families, four node counts (8–64), four retained counts (0,1,2,4), three common scale factors (1e-100,1,1e100) give 192 cases.
