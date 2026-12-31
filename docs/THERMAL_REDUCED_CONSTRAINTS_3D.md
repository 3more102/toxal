# Reduced essential-constraint assembly for native steady 3D diffusion
On the native three-dimensional P1 tetrahedral scalar diffusion path, known
prescribed identity rows cannot contribute to free equations. The implementation
counts and retains only unprescribed rows during volume and Robin matrix
assembly. All conductivity, source, and boundary coefficient validation and
quadrature callbacks still execute, including fully prescribed cells. Gauge
vertices chosen by the later nullspace compatibility check remain eligible
until that decision. Fixed-column RHS corrections use the original individual
triplet sequence, not rounded coalesced entries.

The compact solver remaps ascending free DOFs and uses the existing native
CG/preconditioner on the reduced free/free CSR. The full reported solution is
lifted in reverse order, preserving exact prescribed values and the original
pure-Neumann gauged iterate versus zero-mean physical field distinction.
The residual on omitted exact identity rows is zero. It releases assembly
triplets before CG allocation. Entirely fixed or entirely unpinned systems
use the prior native path, including all existing option validation.
The 2D and transient public solver entry points are not changed by this patch.

## Reproduce
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF
    cmake --build build
    c++ -O2 -std=c++20 -Iinclude verification/benchmark_thermal_reduced_3d.cpp build/libtoxal_core.a -o thermal-reduced-bench
    ./thermal-reduced-bench results --require-bound
    python verification/verify_thermal_reduced_3d.py results reference.csv

The allocation fixture checks largest single default C++ new/new[] request
against half the former full volume-triplet capacity for selected
boundary-dense meshes. Original implementation fails this specific benchmark;
candidate passes. This is not a general memory or RSS guarantee: the
instrumentation does not count allocator metadata/over-aligned/explicit malloc.
A separate affine-tetra sparse direct oracle reconstructs the physical field,
gauged field and spectral condition of the actual reduced free matrix versus
hypothetical full identity-row system. Conditioning ratios do not imply
equivalent CG iteration improvements (the pinned rows started with zero
residual). Timing on a shared host is observational, not controlled speedup.
All material/source values are illustrative passive solid conduction data;
no fluid, hardware, manufacturing or physical device certification.
