# Commercial engineering review: installed product workflow
This owner-review candidate joins the laminate-sensitivity CLI, bounded desktop
solver-output handling, and installed functional solver preflight. It preserves
the existing thermal solver and its CLI contracts. It does **not** certify
physical predictions or claim production deployment, Windows validation, or
readiness for commercial redistribution.

## Start with a fresh installed SDK
From a checkout on a supported C++20/Python host:
```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure -j 2
cmake --install build --config Release --prefix "$PWD/toxal-sdk"
python -m pip wheel --no-deps -w wheels desktop
python -m pip download --only-binary=:all: --dest wheels 'PySide6-Essentials==6.8.3' 'shiboken6==6.8.3'
python verification/verify_desktop_first_run.py "$PWD/toxal-sdk" "$PWD/wheels"
```
The last command archives and relocates the SDK, installs the desktop in an
isolated environment, checks prerequisite failure modes, opens the reference
wall, solves it with the installed Runner, compares the field, and verifies
study ZIP recovery and exact replay. Keep the whole SDK together.

After installation in your chosen environment:
```sh
python -m toxal_desktop --check-solver --runner "$PWD/toxal-sdk/bin/toxal-run"
python -m toxal_desktop --check-install --runner "$PWD/toxal-sdk/bin/toxal-run"
python -m toxal_desktop --runner "$PWD/toxal-sdk/bin/toxal-run"
```
The first command does not need Qt. A version string is not sufficient:
two disposable modeled wall solves, their summary and nodal/cell data must
agree with analytical checks. The second command additionally checks Qt.
Use the actual packaged Windows executable path on Windows; this review's
local execution is Linux only. If the preflight fails, do not substitute
a dummy executable or assume the installed solver works.

The asynchronous desktop output guard fails explicitly when solver/mesher
streams exceed their protocol budgets, preserving the preceding accepted
field. This is bounded retained output, not an unrestricted hostile-program
sandbox or a whole-process memory limit.

The extended installed Runner also supports:
```sh
"$PWD/toxal-sdk/bin/toxal-run" laminate-sensitivity "$PWD/toxal-sdk/share/toxal/projects/two_phase.thermal-laminate"
```
See [laminate CLI](CLI_LAMINATE_SENSITIVITY.md) for input format, units,
structured results, limits and failure modes; [desktop guide](THERMAL_DESKTOP.md)
for the graphical thermal workflow; and [bounded output verification](verification/DESKTOP_BOUNDED_PROCESS_OUTPUT.md)
for the desktop streaming contract.

## Verification and next release gates
The existing CI workflow runs native CTest and the clean-offline first-run
exercise. This integration adds pure capture and preflight protocol tests
to the desktop job, and installed Linux analytical and mutation tests to
the same job. Hosted CI outcomes must be checked independently; committing
these gates is not evidence that hosted execution passed.

Local verification records report actual incremental native relinking and
test execution separately from a clean rebuild. They are not a sign-off for
shared-library or Windows builds, real-device predictions, or customer
support. Before a commercial pilot, establish license/redistribution terms,
signed installer provenance, clean multi-platform and shared-library gates,
accessibility and physical validation for each supported target use,
fault-reporting policy, versioned releases and supported solver models.
