#!/usr/bin/env bash
# From repository root, with cmake, Python, the installed desktop and Gmsh on PATH.
set -euo pipefail
work=$(mktemp -d "$PWD/gen4-run.XXXXXXXX")
echo "Artifacts in $work"
mkdir "$work/tmp"
export TMPDIR="$work/tmp" QT_QPA_PLATFORM=offscreen
export TOXAL_TEST_GMSH="$(command -v gmsh)"
test -x "$TOXAL_TEST_GMSH"
cmake -S . -B "$work/build" -DCMAKE_CXX_FLAGS=-O1
cmake --build "$work/build" -j "${JOBS:-4}"
ctest --test-dir "$work/build" -j "${JOBS:-4}" --output-on-failure
cmake --install "$work/build" --prefix "$work/stage"
sdk="$work/relocated sdk"
mv "$work/stage" "$sdk"
cmake -S tests/package_consumer -B "$work/client" -DCMAKE_PREFIX_PATH="$sdk" \
    -DTOXAL_GMSH_EXECUTABLE="$TOXAL_TEST_GMSH"
cmake --build "$work/client" -j "${JOBS:-4}"
ctest --test-dir "$work/client" --output-on-failure
for file in test_desktop test_imported_process_capture test_imported_tensor_study; do
    python3 "desktop/tests/$file.py" "$sdk/bin"
done
python3 desktop/tests/test_process_capture.py
python3 desktop/tests/test_solver_smoke.py
python3 verification/gen4_linux/capture.py "$sdk/bin/toxal-run" "$work/desktop.png"
