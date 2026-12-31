# In-process partitioned CSR owner/ghost CPU operator

A distinct extension to existing native row-parallel CSR multiplication.
It is an owner/ghost decomposition of a square canonical CSR operator,
with explicit contiguous owner ranges in the declared row numbering.
It is **not MPI, distributed memory, network measurement, GPU,
Schwarz preconditioning, or recycled PCG**.

Construct once with strictly increasing row boundaries and bounded
worker count (1–32) and logical record budget. Each owner stores its
native row slice as canonical local CSR with a sorted mapping of global
columns. Own values occupy owned slots, unique foreign columns occupy
ghost slots. A per-receiver deduplicated schedule identifies source
owner and source slot. The sorted global-to-local map preserves the
original row accumulation order and native CSR exact-fallback policy.
No global full input copy per worker; local buffer sizes equal owned
plus unique foreign values.

A reusable bounded CPU pool performs separate synchronized phases:
1. refresh owned values from supplied immutable global input;
2. exchange each ghost once from the immutable owned source slot;
3. native local CSR product and copy disjoint output rows;
4. reduce input/output dot and output L2 norm using fixed globally
   indexed 256-row tiles, compensated long-double tile sums and
   deterministic ordered tile merge. Tile boundaries do not depend on
   partition or worker count. Deterministic for same data/row ordering
   and arithmetic environment, not a cross-platform bit guarantee.
Instance calls serialize via mutex; independent instances permitted.
Worker errors are collected and rethrown after phase completion, and
the pool remains reusable. Finite inputs/coefficient/output required;
non-nearest rounding rejected, not silently changed on caller.

Metrics: count of unique ghost copies, directed interacting owner pairs,
max partition row/nonzero/ghost counts, logical bytes of one binary64
ghost copy per receiver. Persistent logical payload counts explicit
CSR indices, coefficients, row offsets, global-column maps, owned
slots, local value buffers and three indices per ghost record; excludes
container capacity/allocator overhead, temporary assembly, thread
stacks, pool structures and caller arrays. Record budget is a bounded
logical structural budget, not machine memory cap. RSS separately
observed in isolated processes. No network latency/bandwidth claim.

Independent study uses diagonally dominant dyadic SPD five-point
structured-grid operators under natural and deterministic shuffled row
numberings. Native full products match original CSR for every row;
independent SciPy reconstructs the grid, verifies full-vector bit digest,
samples, dyadic reductions, owner/ghost/neighbor and payload metrics.
A native fixture performs repeated plain CG for one SPD model using this
operator's p^T A p, compares independent sparse true answer and verifies
fixed-row-order iteration/solution reproducibility; no new preconditioner
or production CG integration claim. CPU speed may improve or degrade
depending on workload, locality, synchronization, hardware and
contention; actual observations reported without universal speedup.
