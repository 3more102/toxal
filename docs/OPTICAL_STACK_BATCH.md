# Deterministic CPU optical stack batch

The native optical stack batch API evaluates independent existing
normal- and oblique-incidence passive dielectric stack cases using
bounded C++20 CPU-thread work lanes. Each case is a typed variant
owning its layers; results are returned in exactly input order.
The caller must keep the input span and its case data immutable during
the synchronous call. Numerical operations within each optical solve
are unchanged. This is not a GPU, accelerator, full-vector Maxwell
solver or parallelization of individual optical solves.

Use OpticalStackBatchOptions workers=1 for a serial batch, 0 for
automatic (at most 8), or 1..32 requested lanes. The actual launched
lane count also respects the reported hardware concurrency and
number of chunks; a lane includes the calling thread. Linux/container
CPU quotas and competing workloads can be lower than reported
hardware concurrency, so set the limit appropriate to the deployment.
The chunk size is 1..1024 consecutive independent requests per
reservation. At most 1,048,576 requests are accepted in a batch.
Empty batches return no results and no worker lanes.
A dynamic atomic chunk allocator gives distinct case indices to
workers; no floating-point reduction or shared mutable solver state
is introduced. The thread handles use RAII joining even if later
thread creation fails. Internal result/diagnostic storage is O(number
of cases), in addition to caller-owned layer sequences.

An invalid or failed case does not publish partial results. Workers
capture native exceptions, finish their requested work and join.
OpticalStackBatchError then reports the lowest failed input index
deterministically, with the original exception available through
cause(). This may evaluate other cases before returning the error.
It does not retry, silently reorder, or change native per-case
semantics. Callers must still validate physical model assumptions,
accuracy, and the appropriate number of CPU lanes. Timing and
memory depend on hardware, workload, request size and system load.

The exported CMake package finds and links standard thread support.
No optional GPU library or OpenMP installation is required.
