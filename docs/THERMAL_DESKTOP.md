# Toxal Thermal desktop

The desktop edits native schema-1 isotropic and schema-2 constant-anisotropic thermal box projects. It uses Qt 6 for the controls and the installed `toxal-run` process for project validation, canonical persistence, mesh generation, solving and VTK creation.

## Development installation

Build and install the Toxal C++ SDK from this revision. In a Python 3.10+ virtual environment, install the optional desktop client. The regression configuration uses Python 3.12 and PySide6 Essentials 6.8.3.

~~~sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
cmake --install build --config Release --prefix ./toxal-sdk
python -m pip install ./desktop "PySide6-Essentials==6.8.3"
toxal-desktop
~~~

On a minimal Linux system, Qt needs the platform runtime libraries supplied by the distribution. Ubuntu offscreen CI installs `libegl1`, `libgl1`, `libfontconfig1` and `libxkbcommon0`. An interactive X11 or Wayland session additionally needs its Qt platform plugin dependencies. [Qt Linux platform requirements](https://doc.qt.io/qt-6/linux-requirements.html).

The desktop launcher can also be opened from the environment's executable directory.
In **Study → Locate solver**, select the installed solver you trust:
`toxal-sdk/bin/toxal-run` on Linux or `toxal-sdk/bin/toxal-run.exe` on Windows.
The desktop verifies that it starts and reports a Toxal SDK version before
replacing your current selection. A failed check or cancelling the picker
keeps your current choice. On launch, an explicit `--runner PATH` takes
priority for that session without changing the saved choice. Otherwise the
desktop uses the saved selection if its file still exists, then searches next
to the Python executable, next to the launcher and on PATH, in that order.
An unchecked selection saved by an older desktop keeps its previous priority
between the launcher directory and PATH until you select it again.
The launcher also accepts an optional project path.

Check a staged installation without opening a window:

```sh
python -m toxal_desktop --version
./toxal-sdk/bin/toxal-run --version
```

The first command reads the desktop wheel's installed metadata without
importing Qt. The second reports the native SDK version. These numbers refer
to independently packaged pieces and need not be equal. On Windows use the
installed `toxal-run.exe` and keep `python -m toxal_desktop --version` for
console output.

If the desktop does not start or cannot find its solver, run the installed
preflight from the same Python environment and desktop session:

```sh
python -m toxal_desktop --check-install --runner ./toxal-sdk/bin/toxal-run
```

On Windows, pass the installed `toxal-run.exe` (quote paths with spaces).
Point it at a solver you trust: the check executes only its `--version`
command and does not use a runner from the project, saved preferences, or
PATH. Qt initialization runs separately, so a missing platform plugin can
be reported even if Qt aborts. The command checks both prerequisites, does
not open a project or solve, and exits with `0` if both pass or `1` if either
fails. It reports the Qt platform it actually initialized; an `offscreen`
pass does not verify an interactive display.

## Create, solve and inspect a study

1. Choose **New**. Enter a project ID under **Project**, box dimensions in metres under **Geometry**, and grid subdivisions under **Mesh**.
2. Choose **Isotropic** or **Anisotropic tensor** under **Material**. For an anisotropic material, enter Kxx, Kyy, Kzz, Kxy, Kxz and Kyz in global Cartesian axes. In **Boundaries**, choose a condition per box side and enter the displayed SI values. **Study** controls heat generation, iteration budget, tolerances and preconditioner.
3. Choose **Save** to keep a native project. **Open** restores all supported settings by asking the solver to read the file. Saving uses the C++ canonical writer. **Save As** preserves any capitalization of `.toxal`. If Toxal appends `.toxal` and the resulting file already exists, it asks before replacing it; declining keeps your edits and current project path.
4. Choose **Solve** (F5). The desktop submits an immutable working copy and displays progress while the process runs. **Cancel solve** (Esc) stops the job. Errors appear in the diagnostics panel. Editing the model clears the previous field.
5. Choose XY, XZ or YZ and use the slider to select a nodal plane. Click a colored sample to read its actual coordinates in metres and nodal temperature in kelvin. The scale covers the entire computed field. The display uses nearest nodal samples. Cell heat flux and generation are available through **File → Export result VTK**.
6. Choose **File → Export visible slice CSV…** to save the displayed box plane as
   `x_m,y_m,z_m,temperature_K`. Each row is a solved node (not a screenshot pixel
   or an interpolated value). Changing plane or slider changes what is exported;
   editing the model or starting another solve disables export until there is a
   new accepted result. This export does not apply to the separate imported-mesh
   dialog; use VTK there.
7. For the shipped wall, the cold face is 325 K and the convective heat rate is 75 W. The status panel also reports the mesh size, CG iteration count and signed heat balance. [Model equations and supported scope](THERMAL_PROJECT.md).

For box study exports, an unavailable destination leaves the displayed result
intact. Choose an existing, writable folder and export again without rerunning
the solve. VTK, CSV and study ZIP exports keep the extension you typed
regardless of case. If Toxal adds the extension and the resulting file already
exists, it asks before replacing that file.

**Thin slices.** The viewer preserves the box aspect ratio by default. Turn on **Fill plot (not to scale)** to stretch the displayed plane and make individual nodes easier to probe. Coordinates, temperatures, and CSV and VTK exports are unchanged.

**File formats and scope.** The client reads schema-1 and schema-2 canonical responses from `toxal-run show PROJECT` and accepts solver response protocol `TOXAL_RESULT 1`. It reads temperatures from the solver's private VTK file and checks its coordinates against the structured grid. Save, open and solve use argument arrays with no shell. The project file contains no executable commands or external output paths. The viewer supports structured box slices, with the full VTK available for external visualization.

The desktop is a separately installed development client. Free-form CAD editing, arbitrary mesh viewing, resumable jobs, recovery after a machine failure, signed installers and user acceptance testing remain open. Qt dependency provenance, license choice and distribution obligations require the owner's review before bundling. [Qt for Python commercial use](https://doc.qt.io/qtforpython-6/commercial/index.html).

## Installed-client verification

~~~sh
python desktop/tests/test_desktop.py ./toxal-sdk/bin
~~~

The tests run Qt with the offscreen platform plugin. They exercise actual widget actions, native save/open (including a Unicode path), a separate solver process, all three slice directions, analytical temperature probes, VTK export, invalid input, cancellation, a subsequent solve and failure to launch the solver. They also verify that edits invalidate the result and that a failed save preserves the original project. Hardware-rendered visualization and interactive user usability are separate qualification work.

### Clean wheel installation and first solve

With a staged SDK installation and Python 3.12, prepare the platform's wheels:

~~~sh
python -m pip wheel --no-deps --wheel-dir wheelhouse ./desktop
python -m pip download --only-binary=:all: --dest wheelhouse "PySide6-Essentials==6.8.3" "shiboken6==6.8.3"
python verification/verify_desktop_first_run.py ./toxal-sdk ./wheelhouse
~~~

The verifier then works offline. It archives and unpacks the staged SDK in a temporary folder, compares the extracted layout and file hashes, and runs the native solver from the unpacked copy. The temporary archive is verification evidence, not a published installer. It creates a new virtual environment in a
relocated path containing spaces and non-ASCII characters, installs the wheel without access to an
index, checks dependencies, and uses a fresh preferences directory. It copies
the full staged SDK without modifying its layout, discovers the relocated solver
from a clean process PATH, and opens the installed convection wall sample with
the Qt client. This preserves the executable-to-library relationship for shared
SDKs, including nondefault binary/library directories. No compiler or source
checkout is used by the
isolated solve. It checks the complete 108-node temperature field against
`T(x) = 400 − 150 x` kelvin for `x` in metres. Temporary files are removed.
The verifier also exports a study bundle with a non-ASCII filename through the installed desktop. It
checks the exact member list, verifies the manifest sizes and SHA-256 hashes,
then runs the archived project with the same installed solver. The VTK must
match byte for byte and the solver summary must match line for line.
Successful trials report the installed versions and SHA-256 of the tested
native executable and desktop wheel. These identify those exact files, not
all shared runtime dependencies or their provenance. They also exercise the
preflight with working dependencies, missing Qt, and missing or incorrect
solvers. On Linux the check also verifies a Qt platform startup failure.

### Independent first-user trial

The CI wheelhouse is a test input, not a redistributed Qt bundle or signed
installer. For a human trial, use a clean Windows or Linux desktop with no
previous Toxal configuration. The owner supplies the exact tested revision,
the platform-specific SDK and wheelhouse, and their SHA-256 checksums through
a trusted channel. Check the supplied hashes before using the files. A hash
from the same untrusted download does not establish who supplied it.

1. From a new working directory outside the source checkout, create a fresh
   Python 3.12 environment. These Linux commands use the current desktop wheel
   filename as an example; use the exact filename supplied for the trial:

   ~~~sh
   python3.12 -m venv pilot-venv
   ./pilot-venv/bin/python -m pip --isolated --disable-pip-version-check install --no-index --only-binary=:all: --find-links ./wheelhouse ./wheelhouse/toxal_thermal_desktop-0.1.0-py3-none-any.whl "PySide6-Essentials==6.8.3" "shiboken6==6.8.3"
   ./pilot-venv/bin/python -m pip check
   ./pilot-venv/bin/python -m toxal_desktop --check-install --runner ./toxal-sdk/bin/toxal-run
   ~~~

   On Windows, run `-m venv pilot-venv` with Python 3.12 (for example,
   `py -3.12 -m venv pilot-venv` if the Python launcher is installed), then
   use `.\pilot-venv\Scripts\python.exe` in place of
   `./pilot-venv/bin/python`. No environment activation or administrator
   access is needed when Python and the OS runtime dependencies are already
   installed. For a nondefault SDK layout, use the supplied executable's
   actual path (with `.exe` on Windows). Quote paths with spaces.
2. Launch `python -m toxal_desktop` with that same environment's Python.
   Under **Study → Locate solver**,
   choose the native solver from the staged SDK. Keep the SDK directory intact:
   copying just the executable can leave its shared library behind. Open
   `share/toxal/projects/convecting_wall.toxal` under the same SDK.
3. Press **F5**. Check that the solve completes and shows 108 nodes, with a
   400 K hot face, 325 K cold face, and 75 W of convective heat flow.
4. Select **File → Export study bundle…** into a new writable directory. Run
   the [archive verification and exact replay](#verify-an-exported-box-study)
   commands using the installed Python and the same native executable.

Keep one record per OS and CPU architecture:

| Record | What to capture |
| --- | --- |
| What was tested | Exact commit, SDK and wheelhouse identities and hashes, OS release, CPU architecture, Python version, desktop and solver versions |
| Install and launch | Offline install and `pip check` outcome; preflight status and reported Qt platform; whether a person could open the desktop without help |
| First study | Visible node count, temperature range and convective power; export and replay outcomes |
| Decision | Pass, fail or blocked for each step; elapsed time, any assistance needed and the earliest diagnostic. Redact local paths when sharing diagnostics; use only the shipped sample. |

The clean-install automated check also verifies and restores the exported ZIP
using the installed wheel, verifies that an existing file cannot be overwritten,
and re-solves the restored wall to compare the field and solver summary.

An automated offscreen pass does not satisfy this human trial, prove support
for every desktop distribution, or qualify commercial redistribution.

### Verify an exported box study

From the Python environment with the desktop wheel installed, use the exported
ZIP directly. No Qt window, manual extraction or solver is needed to check its
declared file sizes and SHA-256 hashes:

```sh
python -m toxal_desktop.study_bundle "my study.zip"
```

To reproduce its numerical output, explicitly select a trusted build of the
same native solver. Keep a shared SDK in its installed layout, and on Windows
use the path to `toxal-run.exe`:

```sh
python -m toxal_desktop.study_bundle "my study.zip" --runner /path/to/toxal-run
```

Replay runs the saved stationary box model in a temporary directory and
requires the solver summary and VTK output to match the archive byte for byte.
The original ZIP is not modified. A different build or platform may serialize
results differently and fail this exact comparison. A matching archive hash
does not authenticate the author; exact replay is not independent physics
validation. Use `toxal_desktop.mesh_bundle` instead for imported Gmsh studies.

To recover the saved input from a trusted study ZIP, use **File → Restore
project from study ZIP…** and select a new output path. The current project
and unsaved edits stay open. Use **File → Open** when ready to edit the new
file. The same operation is available without the desktop:

```sh
python -m toxal_desktop.study_bundle "my study.zip" --restore-project "restored.toxal"
```

This checks the entire ZIP before publishing the project. It never overwrites
an existing file or runs the solver. Use a writable folder on a filesystem
that supports hard links (for example, NTFS on Windows or ext4 on Linux).

For a CI script, add `--json` to any box-study command. The verifier writes
one JSON object to stdout with `schema_version: 1`, `mode` (`integrity`,
`exact_replay`, or `restore_project`), and `ok`. A success exits 0 and includes `vtk_sha256`; a refused
verification exits 1 and includes an `error` string instead. Invalid CLI
arguments still use argparse diagnostics and exit 2; handle that exit before
parsing JSON.

### Inspect an external mesh

Choose **File → Inspect Gmsh mesh…** and select a Gmsh 2.2 or 4.1 ASCII mesh.
The installed runner checks the tetrahedra and reports the mesh counts, bounds,
volume, minimum quality and named physical groups in a separate details panel.
It leaves the current project and any completed thermal result unchanged.
Cancel an ongoing inspection with **Esc**. This is inspection only: it does not
open STEP/CAD geometry, attach the mesh to a project, or run a thermal solve.


## Solve steady heat on an imported Gmsh mesh

In **Study → Solve imported Gmsh mesh…**, open a first-order tetrahedral Gmsh
2.2 or 4.1 ASCII file (up to 16 MiB and 196,608 tetrahedra). Inspect it first
with **File → Inspect Gmsh mesh…** if you do not know its physical surface tags.
Use mesh coordinates in metres. Enter one conductivity in W/(m·K) and at least
two distinct positive exterior surface tags with a temperature in kelvin for each.
Use **Add temperature surface** for additional boundaries (up to 16 total).
Remove an extra row with **Remove last added surface**.
All other faces are insulated; there is no source, time stepping, or per-region
material assignment. For the packaged reference source mesh
`examples/gmsh_diffusion_3d/two_layer_wall.msh`, enter conductivity 2, surface
101 at 400 K and surface 102 at 300 K. The temperature is 400 − 100 x K
for x in metres, and the expected heat flux is (200, 0, 0) W/m².

The native CLI verification also shears this wall by mapping `(x,y,z)` to
`(x,y+x/2,z−x/4)`. A constant tensor built as `A diag(2,3,4) Aᵀ`, where
`A` is the shear matrix, leaves `T = 400 − 100 x` K exact but drives a
nonparallel heat flux of (200, 100, −50) W/m² along the sheared wall. The
suite checks the full cell flux, signed cap heat rates (−200 and +200 W),
lateral insulation and residuals on two 12-tet meshes. A negative control
drops the x-to-y/z coupling: global balance still passes, but the cell flux
does not. The reported group heat rates here are raw P1 flux integrals,
not weak-form Dirichlet reactions or measurements.

The dialog solves a private copy of the mesh and shows its SHA-256, solver
summary, and individual nodes' coordinates and temperatures. Select a
zero-based result tetrahedron to inspect its physical volume tag and signed
P1 heat-flux components in the global X/Y/Z axes (W/m²). This cell vector
is not boundary power. Editing the solve inputs clears both result probes.
Export the field and cell flux to VTK to visualize the mesh in ParaView.
Changing any input, cancellation, or a failed solve disables imported-result
export until a fresh successful solve. This dialog does not edit, save or
replace the open box project or its accepted result. No native CAD import,
meshing, or conversion to a structured project is provided by this dialog.

**Export nodal temperatures to CSV…** writes one row per accepted mesh node,
with its zero-based result index, coordinates in metres and temperature in
kelvin. These are native nodal values, not a plane slice, interpolation or
cell flux. Start another solve or edit the settings and export is disabled
until there is a fresh successful result. Use the study ZIP for provenance
and replay, or VTK for mesh connectivity.

**Export cell heat flux to CSV…** writes the zero-based tetrahedron index,
original physical volume tag and signed Cartesian heat-flux components in
W/m². The indices refer to the same cell order as the result probe and VTK.
This is the native vector field, not a surface-integrated heat flow in
watts. Like the node CSV, it is available only for the accepted result.

**Export reproducible study ZIP…** saves the exact accepted mesh snapshot,
boundary tags and temperatures, conductivity, raw solver summary, VTK field,
and a versioned SHA-256 manifest. Two-surface ZIPs retain version 1; studies
with additional surfaces use version 2 and require the updated replay tool.
Verify the archive and repeat the solve locally:

```sh
python -m toxal_desktop.mesh_bundle imported-study.zip --runner /path/to/toxal-run
```

The command requires a trusted installed runner selected by the user. It
validates the archived entries before running the solver, and succeeds only
if both regenerated outputs match exactly. Use the same build and platform
for bitwise repeatability; a mismatch on another platform is not a tolerance-
based physics comparison. The manifest detects accidental changes, not who
created an archive. The tool never executes a program named by the archive.
The regenerated VTK still undergoes the same structural and numeric checks
as the desktop viewer, but replay does not keep the coordinate and cell
buffers used by interactive probes.

### Optional STEP conversion before opening the thermal dialog

The separately installed **Gmsh 4.15.2** executable can convert one solid from
a STEP file into a Toxal-compatible mesh. The converter requests metre
coordinates with Gmsh's [OpenCASCADE STEP import option](https://gmsh.info/doc/texinfo/gmsh.html#index-Geometry_002eOCCTargetUnit).
It gives each exterior CAD surface a distinct physical group, prints the
resulting IDs, and puts the volume in physical group 1. Check which physical
IDs correspond to your intended boundaries before running the thermal study.
Converted group IDs belong to this conversion, not to the original CAD system.

```sh
python -m toxal_desktop.step_mesh block.step block.msh --size-m 0.025 \
  --gmsh /path/to/gmsh --runner /path/to/toxal-run
```

Open `block.msh` under **Study → Solve imported Gmsh mesh…**. Alternatively,
use **File → Convert STEP with Gmsh…** in Toxal: pick the source STEP and the
trusted installed Gmsh executable, enter the target spacing in metres, then
convert. Review the printed physical surface IDs and choose **Open steady heat
study…**. Conversion and solving take place in separate temporary workspaces
and leave the open box project untouched. You can cancel a conversion, and a
failed or cancelled conversion cannot be exported or handed off for solving.
The imported-study ZIP replays the accepted mesh, not the STEP-to-mesh conversion.

Both entry points use the external Gmsh mesher, not a bundled CAD kernel.
They support one solid, ASCII STEP up to 16 MiB, and at most
196,608 output tetrahedra. Very fine requests are refused; the size and time
checks are not a hard process memory quota. In case of failure, a previously
exported mesh is not replaced. No assembly contact or multi-material model is created.

Independent real-tool test (requires both executables and the installed
Python package): `python verification/verify_step_mesh.py --gmsh /path/to/gmsh
--runner /path/to/toxal-run`. It generates STEP in millimetres, then checks
metre dimensions, volume, face tags, affine temperature and heat flux on
two meshes, plus refusal of out-of-scope input.

To run the optional real STEP desktop test locally, set `TOXAL_TEST_GMSH` to
the trusted Gmsh executable before running the desktop tests. CI provisions
a version- and hash-pinned official binary for Linux and Windows and runs
that same test.

With the pinned Gmsh executable installed, desktop CI also converts a hollow
cylinder from STEP on two mesh spacings (0.18 m and 0.09 m). The test finds the
two end caps by their coordinates, applies 400 K and 300 K, and compares every
node with the analytical axial solution `T(z) = 400 − 100 z` K. It checks that
refinement lowers RMS error and that the steady energy imbalance is below
(10^{-8}) W. This is a check of a curved single solid with insulated side
walls, not a verification of arbitrary CAD or nonlinear physics.

For STEP-converted studies, each temperature boundary is selected from the
validated exterior surface groups in the accepted conversion. The menu shows
the physical tag, available group name and triangle count. It starts with no
boundary selected and rejects using the same surface twice. Standalone imported
Gmsh meshes still take explicit numeric tags.

The conversion report and surface tooltips show the approximate CAD bounding
coordinates (X, Y, Z, in metres) for each tag. These are OpenCASCADE bounding
boxes, which may extend slightly past a face. They identify candidate faces
without changing the mesh, solver conditions, or insulated-boundary defaults.
