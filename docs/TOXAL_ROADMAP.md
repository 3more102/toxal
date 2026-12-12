# Toxal commercial-readiness roadmap

These are milestone targets, not shipped capability or delivery guarantees.
The initial product scope is reproducible, source-verified **3D thermal
simulation**. Additional physics are released one at a time with explicit
validity ranges. No solver is suitable for every physical problem.

Work in roughly one-hour execution batches. Each batch ends with a measured
result, a passing regression checkpoint, or an identified blocker. Publish
verified changes to the review branch; do not publish partial failures. Model
capabilities and distribution gates may need more than one batch.

| Delivery order | Milestone | Exit gate |
| --- | --- | --- |
| 1 | Product and developer naming | Use the Toxal command, desktop, package and SDK names throughout. An installed consumer builds; prior project and checkpoint inputs still load and retain numerical results. |
| 2 | Non-box geometry | Add repeatable cylinder, hollow tube and fin reference cases. Preserve physical volume and boundary names from externally generated meshes. Validate two refinement levels against independent solutions, and reject unsupported mesh data clearly. |
| 3 | Thermal solver qualification | Verify steady and transient cases with prescribed variable materials, boundary flux, heat balance and restart. Report errors, wall time and peak memory against the same baseline; do not infer vendor superiority. |
| 4 | Complete desktop study workflow | Open, review and solve a supported model; inspect field and diagnostics; export the exact solved project and results together. Test cancel/edit/failure states and repeat on installed Windows/Linux builds. |
| 5 | Distribution beta | Validate clean installation, no-install demo if practical, run documentation and dependency/license review before redistribution. Record Windows and Linux CI results and limitations for each build. |

The first three batches are (1) complete naming, compatibility and installed
build checks; (2) automate the hollow-cylinder import and analytical check;
(3) bind each desktop result to its own input/output files and verify the
reproducible study export.

First geometry validation: an annular cylinder under axial heat conduction,
with tagged end caps and an insulated inner and outer wall. Use the analytic
axial field, the exact annular cross-section, mesh-quality checks, and a
separate conservation check. An externally meshed model is not native CAD
editing. The initial supported GUI geometry stays explicit until crosschecked
import and boundary assignment are implemented.

Follow-on increments: verified electrothermal studies, then structural
mechanics, then broader electromagnetic and fluid problems. Each ships with
reference problems, convergence/error evidence and documented limitations.
Keep reviewed builds on GitHub; only a separately approved release may change
the default branch or publish installers.

## Measured thermal frontier checkpoint

The [Linux endurance run](https://github.com/3more102/toxal/actions/runs/48898950027)
at `05d412b543bc636c3ee7f5fc8aaadb58ea06ac2b` passed on the hosted
Ubuntu 24.04 runner: **20,447,232 tetrahedra**, **48 accepted steps** and
**4,250.48 seconds** in one uninterrupted solver invocation. The checker
verified 49 fields (including initialization) and 48 energy ledger rows.
Peak resident memory was 5,314,980 KiB; peak virtual memory was 5,437,124 KiB
under the 6,500 MiB virtual-memory cap. The resumed field and ledger suffix
matched byte for byte; a corrupted checkpoint and a forced iteration-limit
step were rejected. This is one manufactured Linux fixture, not evidence
of Windows endurance, general thermal qualification or vendor performance.

## Reproduce a desktop study

After a successful study, choose **File → Export study bundle**. The archive
contains the exact solved `project.toxal`, `solution.vtk`, the solver's raw
`solver-result.txt`, and `manifest.json` with byte lengths and SHA-256
hashes. Keep the archive together as a record of that run. A later model
edit, a cancelled solve, or a failed output check disables both exports.
Export is atomic and does not overwrite the open project.

After extracting to a private directory with your usual archive tool,
use the same Toxal build to replay:

```sh
toxal-run solve project.toxal --vtk replayed.vtk
```

The headless desktop test exercises the installed solver and verifies
byte-identical VTK and text results on replay. It also makes a test process
return a valid summary but no VTK file; the UI rejects that run and will
not export a previous result. This feature does not expose live instrument
control, native CAD import, or an operational certification claim.
