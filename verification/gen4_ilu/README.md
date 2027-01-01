# GMRES with a fixed second ILU sweep

The opt-in solve_gmres_refined_ilu0 reuses the original right ILU(0)
factor B and applies z = Bv + B(v - ABv). In exact arithmetic the
residual operator for this map is (I - AB)^2. Poor factors can amplify
errors. The default solver and option layouts are unchanged.

## Reproduction

Run from the repository root on commit containing this directory.
The base was de2630cffea3aca83b1096e9d082f3f92775ffe1.
Test host was Linux on Intel Xeon Platinum 8573C with g++ 14.2.0.
Only the listed translation units and targeted tests were compiled.

```sh
sources="src/linalg/csr_matrix.cpp src/linalg/incomplete_lu.cpp src/linalg/gmres.cpp"
g++ -std=c++20 -O2 -Iinclude $sources tests/test_main.cpp tests/test_gmres.cpp -o gmres_test
./gmres_test
g++ -std=c++20 -O2 -Iinclude $sources verification/gen4_ilu/benchmark.cpp -o bench
./bench > rerun.csv
```

## Findings

All 17 targeted tests passed. The benchmark has 20 synthetic matrices,
two restart values per matrix and two solver variants. Each pair uses
one warm-up per variant then five measured solves per variant in
alternating order, including setup. CSV timings are microseconds.
The manufactured constant field uses independently assembled boundary
loads. The final solve per row is checked against that field and the
recomputed CSR residual. All calls must report convergence.

Across 40 paired configurations Arnoldi steps fell in every case
(1295 total to 720). Maximum relative residual was 9.91e-11 or less
and max absolute solution error was below 4.14e-9 across both modes.
The second sweep improved median time in 24 of 40 pairs. The median
paired time ratio was 0.989, ranging from 0.764 to 1.327. Summing
per-case medians yielded 101.18 ms vs 101.65 ms. Shared host load
was uncontrolled. These timings do not justify changing defaults.
Peak memory was not measured. Broader tests on irregular meshes and
poorly conditioned factors remain open.
