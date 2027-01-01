# Imported-mesh desktop process output qualification

The imported-mesh steady thermal solve runs in its own dialog, also used after
STEP-to-mesh conversion. Previously the dialog deferred reading QProcess
stdout/stderr until exit, although the structured summary parser already had a
4 KiB cap. A long noisy process could therefore leave arbitrarily large unread
Qt output. The main-window capture limits now also apply to this dialog.

- Read each stream during execution and once more before parsing a short-lived
  process result. Structured stdout is limited to 4,096 bytes; diagnostic
  stderr is limited to 65,536 bytes.
- Kill a running child and reject the invocation at the first violation.
  Neither partially received summaries nor fields become accepted output.
- Keep error, completion and read callbacks associated with their exact
  invocation so delayed notifications cannot release a newly started job.
- Following a failed/cancelled invocation, restore the idle controls. A new
  successful native solve is required before re-enabling result exports;
  never make a failed solve appear current.

The cap limits *retained stream data*, not whole-process memory, OS pipe
buffers, disk files, a solver runtime deadline or hostile-executable sandbox.
The solver, numerical model, result grammar, VTK and bundle schemas are
unchanged; parser and collector share the existing summary cap.

Run the actual POSIX Qt regression using an installed desktop and Runner:
```sh
python desktop/tests/test_imported_process_capture.py /path/to/sdk/bin
```
It exercises long noisy stdout and stderr children, exact diagnostic boundary
and boundary+one, failed starts, ordinary nonzero exit messages, cancellation,
delayed prior callbacks and repeated native reference-wall recovery. The
original and changed dialogs are also compared with actual Qt buffers while a
noisy child is still active. CI registers the POSIX test separately; the
ordinary desktop and tensor workflow gates remain cross-platform.
