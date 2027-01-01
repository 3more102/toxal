# Desktop main-window bounded native-process output qualification

The main desktop window invokes the verified native runner asynchronously for box
solve and Gmsh mesh inspection. Previously it read the entire stdout/stderr
buffers after process exit, even though structured result and mesh parsers
reject oversized reports. A long-running noisy or malfunctioning runner could
therefore accumulate output before the application had a chance to reject it.

The main-window invocation now owns a separate capture with limits of 4,096
bytes (structured solve stdout), 35,651,584 bytes (mesh inspection stdout,
34 MiB), and 65,536 bytes (diagnostic stderr). The two stdout limits are the
existing protocol limits, not newly reduced capacities. Qt ready-read signals
drain captured streams; if the next chunk would exceed the corresponding cap,
the invocation is killed and the previous accepted study remains available.
No prefix of rejected output is parsed or admitted. A final drain before
completion handles bytes emitted immediately before exit. Callbacks are
associated with their originating process and ignored when the job no longer
owns the window. A subsequent normal study starts with a new capture.

This bounds Python-retained stream data, not peak application memory: Qt and
the operating system can transiently buffer one read chunk, and the existing
mesh parser can allocate decoded records. It is not a timeout mechanism,
process sandbox, general security guarantee, or a change to the numerical
solver. The separate imported-mesh/STEP dialogs and synchronous runner calls
are outside this specific main-window change.

## Reproducibility and observed evidence

Tested on Linux with Python 3.12.16, PySide6 Essentials/Shiboken 6.12.1, Qt
offscreen platform, and native Toxal runner built from the exact Generation 8
review release (parent tree 4b78d72c535d35ea43b4768604fdc3cae4afa285).
The native runner was not rebuilt or modified for this desktop-only change.

* Four pure capture tests pass; include exact production protocol boundaries,
  stderr overflow, a deliberately non-convertible oversized chunk, and 800
  seeded randomized chunk/interleaving trials against an independent oracle.
* Four targeted actual Qt tests pass. After an actual native solve, new noisy
  stdout/stderr child processes that would sleep 30 seconds are rejected early;
  the previous field and exportable VTK remain, and another actual native solve
  succeeds. The same real QProcess path rejects an oversized mesh response.
  Existing field validation responsiveness and cancellation tests also pass.
* In two direct negative-control replays, an actual child emitted 1 MiB stdout
  and stayed alive. At an 800 ms observation, the original desktop had an
  active process holding 1,048,576 unread QProcess stdout bytes; modified
  desktop had already released the job with an explicit output-limit
  diagnostic and no pending job. This is not a universal timing or total-RSS
  benchmark; it demonstrates the specific reproduced defect and corrected
  behavior on this host.
* Full desktop suite: 147 discovered, 145 passed, 2 skipped (optional Gmsh).
  Imported tensor suite: seven discovered, six passed, one skipped (optional
  Gmsh). Actual native oblique tensor case reports 12 tetrahedra and exact
  replay; max observed temperature error 2.84e-13 K and max flux error
  1.17e-12 W/m². Numerical code unchanged; no laboratory claim.

Replay after installing the declared desktop dependencies and building the
native runner:

```sh
export PYTHONPATH=desktop
export QT_QPA_PLATFORM=offscreen
python desktop/tests/test_process_capture.py
python desktop/tests/test_desktop.py path/to/native/runner/bin
python desktop/tests/test_imported_tensor_study.py path/to/native/runner/bin
```

The Gmsh optional tests require a real executable supplied through
TOXAL_TEST_GMSH; it was not available for this qualification. No screenshots
or interactive OS GUI validation claimed beyond the actual Qt offscreen
execution.
