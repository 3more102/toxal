# Compact streaming assembly for native 3D Maxwell
The frequency-domain Nedelec edge formulation continues to assemble the existing
complex system in its real block representation [R,-I;I,R]. Element matrices,
materials, edge orientation, boundary constraints, load, GMRES and field
reconstruction are unchanged. The former matrix construction materialized each
local contribution in 2 (lossless) or 4 (lossy) triplets. The new internal
builder makes one structural lookup per complex coefficient, stores one real
accumulator and the two signed imaginary accumulators, and emits canonical
sorted CSR directly. Negative imaginary contributions are accumulated
independently so duplicate order and sign rounding do not change. Geometry/
material validation still precedes deferred duplicate overflow at finalization.

The generalized lossless PEC cavity stiffness and mass now use the existing
native StreamingCsrBuilder, retaining original local contribution order and
dropping only exact accumulated zeros. No change is made to cavity eigenvalue
algorithms, accuracy, ports, PML, or supported material/boundary conditions.

## Reproduce
Build a static core with the normal CMake flow, then compile the standalone
allocation benchmark against that actual library:
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF
    cmake --build build
    c++ -O2 -std=c++20 -Iinclude verification/benchmark_maxwell_streaming_3d.cpp build/libtoxal_core.a -o maxwell-assembly-bench
    ./maxwell-assembly-bench results --require-resource-bound
    python verification/verify_maxwell_streaming_3d.py results reference.csv

The resource regression checks maximum single default C++ new/new[] allocation
request at 3072 synthetic tetrahedra against max(1 MiB, 12*final nnz) bytes.
The specific observed baseline fails and compact implementation passes; this
is a fixture-level regression, not a general memory bound. The instrumented
peak excludes allocator overhead, explicit malloc, over-aligned allocations
and RSS. Compare raw timing only as noisy wall-clock observations, not a
guaranteed speedup. Independent oracle constructs exact affine tetrahedron basis
moments and uses SciPy complex sparse direct solving. It checks full/selective
PEC, natural lossless/lossy and heterogeneous passive material fixtures. These
are educational normalized weak-source simulations, not an antenna, calibrated
device, regulatory, physical-hardware or fabrication qualification.
