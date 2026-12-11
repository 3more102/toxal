# Restarted GMRES workspace

The restart length is an upper bound on Arnoldi iterations per cycle. GMRES
now allocates a basis vector only when it will enter the next Arnoldi step,
and stores only rows 0 through j+1 of each reached Hessenberg column j.
Reached buffers stay available across restarts in the same solve. A short
cycle no longer allocates full-length state vectors for directions it never
uses. With the largest reached cycle length k and system size n, the large
buffers scale as O(nk + k²), plus O(restart) metadata. If a solve reaches the
full configured restart length, it still pays for the full basis; the new
storage strategy is not a guarantee that an arbitrary system fits in memory.

Two-pass orthogonalization, right Jacobi preconditioning, restart and
iteration limit behavior, convergence on the true residual, and subnormal
range handling are unchanged. An independent five-point nonsymmetric stencil
checks the true residual and exact manufactured solution in the Linux
allocation witness. The binary trace covers both preconditioners, an exact
initial guess, and a deliberately limited solve.

On arithmetic breakdown after the solution update, a non-finite iterate or
non-finite recomputed residual reports positive infinity, not the previous
iterate's finite residual. This signals a failed solve, not a usable field.
A breakdown before updating the iterate keeps that iterate's measured norm.

The source for the host-side witness is
`verification/experiments/verify_gmres_workspace.cpp`. From the repository
root, compile it against the baseline and candidate GMRES source with the
same optimized compiler flags:

```sh
c++ -std=c++20 -O3 -DNDEBUG -Iinclude -Isrc/linalg \
  verification/experiments/verify_gmres_workspace.cpp \
  src/linalg/gmres.cpp src/linalg/csr_matrix.cpp -o gmres-witness
./gmres-witness 256 3 result.trace 160
(ulimit -v 71680; ./gmres-witness 256 3 capped.trace 160)
```

The cap is a Linux process virtual-address ceiling, not an RSS cap.
Actual application memory also depends on the operator and the number of
directions needed. Timing covers the solve, exclusive of matrix assembly,
and should not be generalized across problems or hardware.

## Matched Linux check

The case has 65,536 unknowns and converges in 37 Arnoldi steps at restart 160.
On Intel Xeon Platinum 8573C with GCC 14.2, four alternating matched pairs on
one logical CPU reduced whole-process median peak RSS from 96,540 to 41,196
KiB (57.3%). At a 70 MiB virtual-address cap, the baseline threw
`std::bad_alloc`; the new solver converged with byte-identical traces.
The median paired solve-time change was −24.1% unpreconditioned and −11.2%
with Jacobi (three solves in each sample). A separate restart-12 control
matched numerical traces as well and showed no meaningful difference in
peak RSS or timing: it used the configured directions across restarts.
The worst observed manufactured-solution error at restart 160 was
8.41e−11; independent true residual norms were below 4.56e−9.
