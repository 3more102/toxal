# Source-free passive finite thermal RC graph uniformization

Positive capacities and undirected positive pair conductances, plus nonnegative sink conductances to zero reference, define the Metzler generator A=-C^-1 K. For lambda at least the maximum loss rate, P=I+A/lambda is nonnegative substochastic in exact arithmetic. The exponential solution is exp(-mu) sum (mu^k/k!) P^k x, mu=lambda t. Divide the time interval into slices with mu<=16. At the kth included term the omitted scalar Poisson mass is bounded by p_(k+1)/(1-mu/(k+2)) whenever mu/(k+2)<1. The exact-arithmetic substochastic contraction propagates local truncation bounds additively. Returned truncation bound is a numerical estimate of this analytical truncation contribution only, not a certified floating-point error interval. Native long-double arithmetic and outward final conversion reduce, but do not eliminate, rounding error. Weighted signed heat content excludes external thermal physics or ambient nonlinearities.

Inputs may have signed relative temperature, disconnected vertices, and zero time. Duplicate edges, nonpositive capacities/conductances and invalid numerics reject. Slice, term and total operator work budgets fail closed (empty field). No physical validation, unconditional accuracy, or speedup is claimed.

Run scoped native tests and independent SciPy dense matrix exponential comparison:
```sh
bash verification/experiments/passive_graph_uniformization/run.sh . NEW_OUTPUT O2
```
The scientific output includes each node, capacity, sink, time, initial and final states, truncation estimate, slice/term work and weighted heat.
