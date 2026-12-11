# M4: Common 3D heat-conduction baseline

This is a reproducible **Toxal baseline**, not a comparison result yet.
Neither COMSOL Multiphysics nor Ansys Mechanical was run for this fixture.
Ansys Fluent CFD benchmarks are not substitutes for a Mechanical thermal run.

## First common case

Steady 3D heat conduction through a 0.5 m × 0.5 m × 0.5 m homogeneous cube
with conductivity 2 W/(m K), no internal heat and insulated y/z faces.
Face x=0 is prescribed 400 K; face x=0.5 m convects to 300 K with
h=12 W/(m² K). The analytical temperature is T(x)=400−150x K (x in m).
The convection boundary is at 325 K and exports 75 W; prescribed-temperature
reaction is −75 W outward. The purpose of this exactly P1-representable
case is to validate mesh transfer, normalization and measurement, not to
establish performance on complex industrial simulations.

Run on Linux Release:

    python3 verification/experiments/run_thermal_m4_baseline.py \
        build/toxal-run examples/projects/convecting_wall.toxal OUTPUT \
        --mesh-runner build/toxal_gmsh_diffusion_3d --shared-only --sizes 8 16 32 48 \
        --repeats 5 --memory-limit-mib 1200

OUTPUT must not exist. The run emits Gmsh 2.2 ASCII linear tetrahedra with
physical names for all six cube faces and the volume. Without `--shared-only`, coordinates and connectivity come from the
audited native Toxal project field, whose guard stops at 196,608 tets.
With `--shared-only`, a deterministic generator splits each cube into six
tets along the low-to-high body diagonal. That mode does not change or
bypass the project guard; it measures only the separately supported Gmsh
import path. The Gmsh solver imports the exact exported mesh and the
untimed audit checks the round-trip hash. It uses separate solver defaults; do
not compare the two Toxal code paths as solver-only timings. Maximum
analytical error is checked on every node of a separate untimed VTK
audit for each path and grid. Every timed invocation checks extrema,
convection, fixed reaction and closure. The import path checks the actual
number of free temperature unknowns. The report also gives dimensionless
temperature and balance errors normalized by the 75 K span and 75 W
reference heat flow; absolute acceptance gates remain unchanged.

The optional Linux address-space cap applies equally to both child paths
and excludes the Python harness. Run logs and a failure journal remain
if a fresh process fails; a failed run cannot enter a median. Internal
phase times on the import path are mesh read, problem binding, assembly
plus solve, and diagnostics. Assembly and iterative solve are not
separated, and phase instrumentation is not a process-tree memory
measurement. Timing samples exclude VTK; the untimed audits include it.

## Rules for a matched comparison

- Use identical linear tetrahedral connectivity and node coordinates,
  boundary groups and temperature unknowns. For an importer that needs a
  different file format, convert without remeshing and compare sorted
  node/connectivity records accounting for any ID renumbering. Report the
  active temperature unknown count, not mesh size alone.
- Same computer, CPU affinity/threads, memory budget and numeric precision.
  Record program version, discretization, algorithm, preconditioner, stopping
  options and actual resource use. Give both vendor defaults and a tuned run
  if they differ; neither should be represented as the other's default.
- Require the same independent nodal accuracy and absolute energy gates
  (2e-7 K and 2e-7 W for this case). Report each unsuccessful run and use
  at least five successful fresh-process samples before comparing medians
  and spread.
- Compare end-to-end launch/import/solve/report separately from solve-only.
  The current wall timer includes fresh CLI initialization and the respective
  native mesh construction or Gmsh import; it excludes VTK export and audit.
  RSS is Linux wait4 for the native direct process. For vendor wrappers
  and child processes, measure process-tree or job high water with the same
  scope for all products before making a cross-product RAM claim.
- A win means better measured wall time or RAM at equal accepted accuracy,
  with the tradeoff in the other metric disclosed. It is workload- and
  hardware-specific. After the common case, test transient conduction,
  nonlinear anisotropy and the high-contrast M1 fixture separately.

## Initial Toxal measurements

Five trials per path on one logical CPU of a Linux Xeon Platinum 8573C
gave the following for the **shared-mesh import** path. These are local
end-to-end medians, not cross-product or solve-only results.

| P1 tetrahedra | Active unknowns | Wall time median | Peak RSS median | Audited max error |
|---:|---:|---:|---:|---:|
| 3,072 | 648 | 0.0191 s | 17,340 KiB | 3.27e-10 K |
| 24,576 | 4,624 | 0.1494 s | 37,560 KiB | 5.93e-10 K |
| 196,608 | 34,848 | 1.3979 s | 206,684 KiB | 1.35e-9 K |

The largest five runs took 1.382–1.419 s and reached at most
1.25e-10 W absolute balance defect. All three round-trip Gmsh checksums
matched. On the same largest grid, building the structured mesh natively
had a median of 1.152 s and 188,924 KiB RSS, with a separate solver
configuration. Full benchmark JSON records all samples and file hashes.

## Phase-separated, fixed-budget repeat

Toxal 0.8.0 / GCC 14.2 Release, Xeon Platinum 8573C pinned to logical
CPU 0, five fresh imported processes per mesh, cap 1,200 MiB virtual
address space per process. All four mesh hashes survived the actual
Gmsh import/VTK audit/export round trip. The independent generator
also matched the native project mesh byte for byte for 8/16/32
subdivisions. No licensed competitors were run.

| Tetrahedra | Free DOFs | End-to-end median (s) | Range (s) | Assembly + solve median (s) | RSS median (KiB) |
|---:|---:|---:|---:|---:|---:|
| 3,072 | 648 | 0.01748 | 0.01686–0.01768 | 0.00530 | 16,644 |
| 24,576 | 4,624 | 0.13172 | 0.12913–0.14159 | 0.05680 | 35,596 |
| 196,608 | 34,848 | 1.36791 | 1.20702–1.49291 | 0.64126 | 188,220 |
| 663,552 | 115,248 | 5.18182 | 4.76695–5.77813 | 2.72307 | 641,856 |

At 663,552 tets, the mesh-import median was 1.87830 s, problem binding
0.01755 s, and diagnostics 0.53246 s. Medians of separate phases need
not sum to the median total. The largest absolute errors across the four
meshes were 1.35e-9 K nodal and 1.47e-10 W energy closure. The largest
grid had 340 CG iterations and a 3.812e-10 W true residual. A 64 MiB
negative test rejected the 196,608-tet native audit with no result; the
native project also rejected the 663,552-tet request by design. Neither
is a failed imported measurement or a sample in the table.

## Measuring Gmsh 2.2 reader changes

Build the reference and candidate at the same Release optimization and
with the same compiler. Use the reference executable from the
phase-timing baseline and the candidate Gmsh executable:

    python3 verification/experiments/compare_thermal_m4_importers.py \
        BASELINE_BUILD/toxal_gmsh_diffusion_3d \
        CANDIDATE_BUILD/toxal_gmsh_diffusion_3d OUTPUT --size 48

The harness generates a single input, caps both processes to the same
address space and alternates their order to reduce drift bias. Before
timing, it compares independently audited nodal errors, exact VTK hashes
and the numerical diagnostics of both readers. Timed runs do not write
VTK. Results are for Toxal on this Gmsh 2.2 fixture, not MSH 4.1 or a
cross-product speed comparison.

On the same 663,552-tet fixture at the 1,200 MiB cap (115,248 active
unknowns), five interleaved samples per binary cut median import time
from 1.62986 s to 1.06265 s (34.8%). Median end-to-end time went from
4.83174 s to 4.30611 s (10.9%); median peak RSS was unchanged at
634,848 KiB. Both audited VTK files were byte identical, with
1.14e-9 K maximum nodal error, 1.47e-10 W energy closure and the same
340 CG iterations. The read phase improvement does not imply faster
assembly or CG. Sixteen parser unit cases and twenty-two targeted CTest
checks passed; native Windows and competing products were not run.

## Shared transient fixture: heated slab with fixed-temperature ends

The common mesh is a 0.5 m cube with linear tetrahedra and boundary
names `xminus`, `xplus`, `yminus`, `yplus`, `zminus`, `zplus`.
Import the exact node positions and tetrahedra. Use one scalar
temperature unknown per node; prescribe 300 K on both x faces; keep
the four other faces adiabatic. The initial field is 300 K throughout.
Conductivity is 2 W/(m K), volumetric heat capacity 20 J/(m³ K), and
constant volumetric generation 3,200 W/m³. The study is 16 fixed
Crank–Nicolson steps of 0.015625 s to 0.25 s; disable automatic time
stepping or higher-order elements for a matched comparison.

With `L=0.5`, the temperature rise above 300 K is the steady
quadratic `Q x (L-x)/(2k)` minus
`4 Q L²/(k π³) * Σ[m odd] sin(m π x/L) exp[-(k/C)(m π/L)² t]/m³`.
The heat-content oracle integrates that series analytically over the
cube. Source input over the horizon is 100 J. Net boundary energy is
the change in analytical heat content minus that source; it is
negative. Use 50 K (steady center rise) and 100 J as normalizers.
For each n-axis mesh the fixed gates are `60/n² + 0.03` K nodal
maximum and `90/n² + 0.05` J for heat history and integrated boundary
exchange. The Toxal harness additionally requires discrete closure
within 2e-8 J, independently reconstructs final P1 heat from all
tetrahedra and checks the imported mesh's exact round-trip hash.
The ledger's every positive-time heat sample is checked against the
series.

    python3 verification/experiments/run_thermal_m4_transient.py \
        build/toxal_gmsh_transient_heat_3d OUTPUT --sizes 8 16 32 \
        --repeats 5 --cap-mib 1200

The timed interval includes import, problem binding and the complete
solve including spatial assembly, but not writing VTK or energy CSV.
The CLI supplies a separate transient phase and end-to-end metrics.
The audit run writes both files, and each trial must exactly reproduce
the numerical summary. The named fixture can be regenerated without a
solver by calling `structured_wall(n)` and
`export_msh(path, pts, cells, n, boundary_names=WALL_NAMES)` from the
two experiment modules. Keep the same solver timing scope and physical
gates for any future vendor run. No vendor programs have been executed
for this workload.

Linux/GCC Release on a Xeon 8573C (one pinned logical CPU, 1,200 MiB
virtual cap) gave five fresh-process samples per grid:

| Tetrahedra | Free DOFs | End-to-end median (s) | Transient median (s) | Median peak RSS (KiB) | Nodal max error (K) | Peak heat-history error (J) |
|---:|---:|---:|---:|---:|---:|---:|
| 3,072 | 567 | 0.01581 | 0.00793 | 17,516 | 0.37458 | 0.51161 |
| 24,576 | 4,335 | 0.11739 | 0.08452 | 37,020 | 0.10203 | 0.12052 |
| 196,608 | 33,759 | 1.28505 | 0.99418 | 198,968 | 0.02933 | 0.03559 |

The 196,608-tet elapsed range was 1.25610–1.31817 s. Its final
heat and cumulative boundary-exchange errors were each 0.02314 J;
worst reconstructed discrete per-step imbalance was 2.11e-12 J.
The fixed timestep means these changes reflect combined space/time
accuracy, not a claim of a separately isolated spatial order.
Twenty-two relevant CTest cases and three analytical Python tests
passed. An otherwise conservative run with source changed to
3,201 W/m³ was rejected by the independent physics gate.

## Portable result acceptance gate

Use this separate gate to check the shared transient fixture on another
engine before comparing runtimes. It needs only Python's standard
library; it does not launch a solver or require Linux-specific timing
interfaces. Supply these four UTF-8 CSV files with a header:

| File | Columns |
|---|---|
| `nodes.csv` | `node,x_m,y_m,z_m,temperature_k` |
| `tetrahedra.csv` | `n1,n2,n3,n4` |
| `boundary.csv` | `group,n1,n2,n3` |
| `ledger.csv` | `step,time_s,heat_content_j,source_in_j,wall_in_j` |

Export all nodes with temperatures at the final time, all actual P1
tetrahedra, and the six actual named boundary groups. Numeric node IDs,
row order and vertex permutations may change. The coordinates still
have to map one-to-one to the shared grid within 2e-12 m per component,
and every tetrahedron and tagged triangular face must match the
reference exactly after that mapping. The ledger contains 16 rows
for steps 1..16, absolute heat content and **per-step** source and
wall energies. Use positive heat entering the domain for both signed
input columns; wall heat therefore has a negative sign. For constrained
nodes, use the discrete thermal reactions, not an unrelated or
double-counted continuous flux estimate.

The checker compares all nodal values, fixed faces, complete heat
history, wall exchange, prescribed source energy, and per-step
conservation. It independently integrates the final P1 field and
compares it to the ledger. Report missing outputs, do not fill them
from the fixture or reconstruct them from the balance you intend to
test. A verified packet does not establish solver settings, platform,
resource use, or a performance comparison.

    python3 verification/experiments/verify_thermal_m4_result.py PACKET --size 32

A separate local tool creates a witnessed *Toxal* control packet from
the current solver's actual VTK and energy output. The control's
boundary tags follow the input fixture; this is not a converter for
another product's exported boundaries. Native samples can be repeated as:

    python3 verification/experiments/test_thermal_m4_result.py         build/toxal_gmsh_transient_heat_3d --packet OUTPUT --size 32

The CTest group runs one actual local solve and checks acceptance of
renumbering/reordering and rejection of missing or nonfinite nodes,
duplicate connectivity, different boundary groups, wrong time grid,
conservative-but-wrong source, and a final field inconsistent with
its ledger. No vendor execution is asserted by this gate.
