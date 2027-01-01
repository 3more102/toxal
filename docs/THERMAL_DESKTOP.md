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
Point it at a solver you trust: this executes its version command and two
small, disposable stationary thermal reference solves, never a user project,
runner from saved preferences, or PATH search. Each reference has a different
conductivity, geometry, mesh, and heat-flow sign. The checker verifies the
versioned result, exact declared nodal lattice, tetrahedral counts, volume,
analytical nodal temperatures and Fourier flux, and signed face heat rates.
It reports the selected executable SHA-256 as a build identifier, not a
signature or trust guarantee. Temporary fixtures are cleaned up, and no
existing project is changed. It exits with `0` only when Qt and both solves
pass or `1` if either fails.

For native-only diagnosis when Qt is missing, use:

```sh
python -m toxal_desktop --check-solver --runner ./toxal-sdk/bin/toxal-run
```

This works without importing Qt and is also the solver portion of
`--check-install`. Qt initialization remains isolated in a subprocess, so a
missing platform plugin is reported even if Qt aborts. The command reports the
platform it initialized; an `offscreen` pass does not verify an interactive
display. This is a fixed analytical installation smoke, not a full numerical
validation, source authenticity, security sandbox or commercial signoff.

## Create, solve and inspect a study

1. Choose **New**. Enter a project ID under **Project**, box dimensions in metres under **Geometry**, and grid subdivisions under **Mesh**.
2. Choose **Isotropic** or **Anisotropic tensor** under **Material**. For an anisotropic material, enter Kxx, Kyy, Kzz, Kxy, Kxz and Kyz in global Cartesian axes. In **Boundaries**, choose a condition per box side and enter the displayed SI values. **Study** controls heat generation, iteration budget, tolerances and preconditioner. Opening a scalar project initializes its tensor option with the same conductivity on all three diagonals and zero coupling. Opening an anisotropic project leaves the inactive scalar field blank, so switching it to isotropic requires an explicit value. Neither mode inherits conductivity from the previously open file.
3. Choose **Save** to keep a native project. **Open** restores all supported settings by asking the solver to read the file. Saving uses the C++ canonical writer. **Save As** preserves any capitalization of `.toxal`. If Toxal appends `.toxal` and the resulting file already exists, it asks before replacing it; declining keeps your edits and current project path. The desktop writes the canonical project to a private staging file before committing it; if the destination is changed, removed, or created while saving, the app tries to detect that before replacement and keeps your edits in the editor. This is a best-effort check, not a file lock.
   **File → Reload project from disk…** reads the open file again without saving. It asks before discarding unsaved edits, and a missing or invalid file leaves the editor unchanged. If the editor is clean and the disk file is unchanged, the last solved result stays visible. Reload is unavailable during a solve or background heat-flux export.
   Before saving or solving, invalid box lengths, mesh subdivisions and conductivity entries are highlighted in the editor. For a tensor, each diagonal must be positive and each cross term must be smaller in magnitude than the geometric mean of its two diagonals. Even if all pairs pass, the six entries together must define a positive-definite tensor. The editor checks these conditions on the parsed binary values, preserves valid spellings, and leaves numerically marginal but positive tensors to the native solver’s conditioning checks. The grid limit is 196,608 tetrahedra (6 × X × Y × Z), not a fixed maximum of 32 per axis. The **Mesh** page previews nodes, tetrahedra and free temperature unknowns while you edit, before a solve. It flags over-limit meshes without launching the runner and updates the free count as fixed faces change. This estimate does not validate the physical inputs. The native runner still validates every project.
   **Study** also checks the inputs before starting the solver: the iteration limit is 1–100,000, relative tolerance is in [0, 1), and absolute tolerance is nonnegative. At least one tolerance must be positive. Heat generation must be finite and may be negative for a heat sink. Save and Solve focus the invalid field without handing an invalid value to the solver.
   Scrolling past a conductivity, boundary-condition, or preconditioner
   selector does not change the model unless that selector has focus. Click
   or Tab to focus it; the arrow keys and wheel still work while focused.
4. Choose **Solve** (F5). The desktop submits an immutable working copy and displays progress while the process runs and while the result is checked. **Cancel solve** (Esc) stops either stage; a cancelled or rejected result does not replace the previous valid result. Errors appear in the diagnostics panel. Editing the model clears the previous field.
5. Choose XY, XZ or YZ and use the slider to select a nodal plane. Click a colored sample to read its actual coordinates in metres and nodal temperature in kelvin. The scale covers the entire computed field. The display uses nearest nodal samples. Cell heat flux and generation are available through **File → Export result VTK**.
   For nearly uniform fields, the node label and volume-average summary use round-trip temperature precision if their normal formatting would make the field limits look equal. These digits describe the computed values, not measured or solver accuracy.
   To copy one node, click **Copy node CSV** or use the standard Copy shortcut while the plot has focus. This copies one headerless `x_m,y_m,z_m,temperature_K` row at the full precision of the slice export, not the rounded on-screen label. If you change to a plane without a selected node or edit the model, there is no node to copy.
   To save a temperature profile through the box, select a node and choose **File → Export probe line CSV…**. A YZ slice exports an X line, XZ exports a Y line, and XY exports a Z line. The other two coordinates stay fixed at the node you selected. The file contains every solved node along that line, from the minimum to the maximum coordinate, with the same columns and precision as the slice CSV. This is nodal data, not interpolation. The action is not available during a solve or when there is no selected node on an accepted field.
6. Choose **File → Export visible slice CSV…** to save the displayed box plane as
   `x_m,y_m,z_m,temperature_K`. Each row is a solved node (not a screenshot pixel
   or an interpolated value). Changing plane or slider changes what is exported;
   editing the model or starting another solve disables export until there is a
   new accepted result. This export does not apply to the separate imported-mesh
   dialog; use VTK there.
   If a new solve replaces the accepted result while a filename dialog is open, result exports ask you to retry rather than writing the new data under the earlier selection. Slice export also checks that the selected plane and level stayed the same.
7. For the shipped wall, the cold face is 325 K and the convective heat rate is 75 W. The status panel also reports the mesh size, CG iteration count and signed heat balance. [Model equations and supported scope](THERMAL_PROJECT.md).

   In a box with convection but no prescribed-temperature face, fixed-temperature
   heat flow must be exactly zero. A contradictory solver report is rejected and
   the previous accepted result for those inputs remains available. This check
   does not verify individual reactions when a prescribed temperature is present.

When you revisit a plane, the slice area-average can reuse its already
computed value. Only 32 recent slices of the current solved field are retained;
edits, clearing the view and re-solving invalidate them, even for an identical grid.

The result summary and **File → Copy study summary** include the accepted
study's initial and final CG residual norms and its stopping cutoff, in watts.
The cutoff is the larger of the staged absolute tolerance and the relative
tolerance multiplied by the initial residual; the label identifies which
term set it. This is a linear-system convergence diagnostic, not a bound on
temperature error or the signed heat balance defect.

The summary distinguishes mesh nodes prescribed by fixed-temperature faces
from free temperature unknowns. Shared edges and corners are counted only once.
For example, a box one cell thick along X with both X faces fixed has zero
unknowns: its temperatures are prescribed and zero CG iterations does not
measure solver performance. With free nodes, the summary includes the maximum
absolute free-node residual from the runner's separately reassembled thermal
equations, not the CG norm or a mesh-error estimate. If no nodes are free, a
nonzero free-node or CG residual is inconsistent and the desktop leaves the
previous accepted result in place. The native solver, exports and project
format are unchanged.

The study summary also reports signed watts per prescribed-flux and
convecting face, including explicitly prescribed zero flux. This exposes
flows that cancel in the net heat balance. Negative means heat entering the
box. Convection is integrated over the accepted temperature field; the
fixed-temperature contribution remains an aggregate nodal reaction, not a
per-face estimate. The solver and archived result format are unchanged.

Box entity IDs must be distinct and case-sensitive, begin with an ASCII
letter, and use at most 64 ASCII letters, digits, underscores or hyphens.
Invalid or repeated IDs open and focus the offending field before
the native run. The project on disk is not changed.

For box study exports, an unavailable destination leaves the displayed result
intact. Choose an existing, writable folder and export again without rerunning
the solve. VTK, CSV and study ZIP exports keep the extension you typed
regardless of case. If Toxal adds the extension and the resulting file already
exists, it asks before replacing that file. For this added-extension prompt,
if the destination changes on disk while you decide, the save or export
stops. Choose the name again to confirm the current destination. The metadata
check is best effort, not a filesystem lock.

**Compare colors between solves.** After a nonuniform result, select
**Lock temperature colors** to keep its full-field temperature limits while
editing and re-solving the current project. The viewer and PNG use that
same scale. Values outside it use the nearest end color; the displayed
counts describe the visible slice, not the whole box. Node probes, slice
averages, extrema and numeric exports still use actual solved temperatures.
Unlock to return to automatic limits. Open or create another project to
reset the reference; it is not stored in the project file.

**Compare the same physical slice.** An edit immediately clears the field,
probe and result exports. After the next accepted solve on exactly the same
grid coordinates, the desktop returns to the previous slice. If **Track probe**
was enabled, the same node is selected with its new temperature. Without
tracking, only the slice is restored. A different solved grid, opening or
reloading a changed project, or creating a new project discards that position.

**Thin slices.** The viewer preserves the box aspect ratio by default. Turn on **Fill plot (not to scale)** to stretch the displayed plane and make individual nodes easier to probe. Coordinates, temperatures, and CSV and VTK exports are unchanged.

**File formats and scope.** The client reads schema-1 and schema-2 canonical responses from `toxal-run show PROJECT` and accepts solver response protocol `TOXAL_RESULT 1`. It reads temperatures from the solver's private VTK file and checks its coordinates against the structured grid. Save, open and solve use argument arrays with no shell. The project file contains no executable commands or external output paths. The viewer supports structured box slices, with the full VTK available for external visualization.

The desktop is a separately installed development client. Free-form CAD editing, arbitrary mesh viewing, resumable jobs, recovery after a machine failure, signed installers and user acceptance testing remain open. Qt dependency provenance, license choice and distribution obligations require the owner's review before bundling. [Qt for Python commercial use](https://doc.qt.io/qtforpython-6/commercial/index.html).

## Installed-client verification

~~~sh
python desktop/tests/test_desktop.py ./toxal-sdk/bin
~~~

The stationary box VTK check verifies each tetrahedron's vertex orientation as well
as its corner set. Equivalent positive permutations are accepted; reversed signed
volume is rejected even when the temperature and flux arrays are unchanged.
A rejected candidate does not replace the last accepted study or its export.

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
checks the exact member list, verifies the version-2 manifest sizes and
SHA-256 hashes, and compares the recorded runner fingerprint against the
staged executable. It then runs the archived project with the same installed
solver: the VTK and solver summary must match exactly. The same clean install
also exports a PNG with a non-ASCII filename and verifies the image size,
selected plane, physical aspect mode, and analytical temperature limits.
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

### Read a narrow temperature scale

The thermal color scale and study summary retain extra digits when the usual
rounding would give a non-uniform field identical minimum and maximum labels.
On a narrow view that cannot fit two labels, the legend displays the positive
temperature span instead; hover over the plot or read its accessible
description for both full-precision endpoints. This changes display only:
the solve and exported VTK and CSV values stay the same.

### Correct a boundary-condition error

Changing a box face from one condition to another does not carry numbers
between incompatible units. For example, a convection coefficient in W/(m²·K)
never becomes an outward flux in W/m². A newly selected condition requires
its own values before **Save** or **Solve**. Switching back restores that
face's previous inputs for that condition in the current editing session.
Only active conditions are saved. Opening a project, creating a project, or
reloading changed data resets the drafts.

For a stationary box, **Save** and **Solve** open the **Boundaries** page and
focus the offending input when a face value is invalid. Heat flux can be signed
(outward positive); a convection coefficient must be positive, and absolute
temperatures on fixed or convecting faces must be nonnegative in kelvin.

If two fixed-temperature faces share an edge, assign them the same temperature
or change one condition; the message names both faces. Opposite faces do not
share an edge and may have different temperatures. For an otherwise insulated
or prescribed-flux box, add one fixed-temperature or convecting face to define
an absolute temperature. These desktop checks do not replace native validation
or modify an existing saved file.

### Interpret a zero-iteration solver warning

If the stationary solver accepts its starting guess with a **nonzero**
initial residual, Toxal shows a warning above the results and includes
it in **Copy study summary**. This can happen when the absolute CG
tolerance is large relative to the heat load: the reported temperature
may be uniform even though heat is entering the box. Check the expected
heat-flow scale, lower the absolute tolerance, and solve again. The
warning does not change the project settings, the exported field, or
whether the solver reports convergence. An exactly zero initial
residual does not trigger it (for example, with equal ambient
temperatures and no sources). No warning is not proof of accuracy.

### Check a result that converged with a large residual

A solver can meet its configured CG cutoff and still leave a sizeable error
in the heat equations. After one or more iterations, the box summary flags
the reassembled global heat imbalance and maximum free-node residual if
either exceeds 1% of the largest reported heat power magnitude. The reference
includes individual prescribed-flux and film faces, so opposite faces do not
disappear through cancellation. An unreported/zero power scale provides no
percentage reference. The warning appears in the copied summary and points
to the tolerance that governed CG termination; it does not alter exports or
predict temperature accuracy. Compare against expected heat flows and solve
again with a stricter setting when needed.

### Read the volume-average temperature

The accepted structured box result and **Copy study summary** show its
volume-average temperature, not the arithmetic mean of the mesh nodes or
the mean of the displayed slice. For the native uniform tetrahedral grid,
each tetrahedron contributes its four-node mean with the same volume
weight. This integrates the computed piecewise-linear temperature field;
mesh discretization error relative to the physical temperature remains.
The value does not replace the temperature range or the point probe, and
does not change the VTK or solver result format.

### Find the hottest or coldest solved box node

After a box solve, choose **Study → Find hottest box node** or
**Find coldest box node**. The viewer retains XY, XZ or YZ, goes to the
selected node's level, and moves the probe there. Use **Copy node CSV**
to record its actual coordinates and temperature, or move the probe
with the arrow keys. The command searches the full solved grid, not
just the currently visible plane. If several nodes tie, the first in
the solver's x-fastest VTK order is selected. This is an extremum of the
computed nodal field, not a guarantee about the real part.

### Read the selected slice's area-average temperature

The **Slice area-average** readout follows the selected XY, XZ or YZ
grid plane. It integrates the solved piecewise-linear temperature over
the native rectangular plane: each rectangle is split along the
low-low to high-high diagonal, with each triangle's area multiplying
its vertex mean. It is not the unweighted mean of the nodes, the
volume-average temperature, or an average of the displayed pixels.
Switching to **Fill plot** changes only the drawing, not this value.
It does not interpolate between mesh levels or change exports.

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
The original ZIP is not modified. New exports use box-study manifest v2
and record the SHA-256 of the executable used for the accepted run, without
recording its filesystem path. Manifests from earlier exports (v1) still
verify, restore and replay in the current reader. Older readers do not
recognize v2. Neither the project schema nor the numerical result protocol
changes.

On an exact replay mismatch, the verifier reports when the selected binary
differs from the archived one, even when both print the same version.
Different binaries are not automatically refused: identical outputs still
count as exact replay by default. To require both exact output and the
recorded executable bytes, add `--require-same-runner` to the replay command.
This refuses older v1 archives and mismatched executable fingerprints before
launching the solver, and checks the executable again after it exits. With
`--json`, a successful strict replay adds `"runner_fingerprint_verified": true`.
Matching executable bytes do not identify shared
libraries, compiler flags, runtime state or authorship. The desktop checks
the executable before and after the solve to catch ordinary replacements;
this is not an attestation. Archive integrity is not independent physics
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

To recover the exact archived VTK file for plotting without solving again:

```sh
python -m toxal_desktop.study_bundle "my study.zip" --restore-vtk "restored.vtk"
```

This verifies all archive members before saving, refuses to overwrite an
existing VTK, and works with older bundles without a recorded solver
fingerprint. It checks integrity against the manifest, not the physics or
provenance of the archived field.

For a CI script, add `--json` to any box-study command. The verifier writes
one JSON object to stdout with `schema_version: 1`, `mode` (`integrity`,
`exact_replay`, `restore_project`, or `restore_vtk`), and `ok`. A success exits 0 and includes `vtk_sha256`; a refused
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

Box exports recheck the destination immediately before committing the VTK,
slice CSV, cell-flux CSV, or study ZIP. If another application modified or
created that destination while Toxal was preparing it, the export stops and
the accepted study stays available for export to a different destination.
This is a best-effort change check before the atomic save, not a filesystem lock.

Box editor fields reject pasted values longer than 100 characters during Save
or Solve. The editor selects the full value for correction instead of accepting
a truncated prefix that may change a dimension, subdivision count, or
temperature. Use a shorter equivalent decimal or scientific notation.
