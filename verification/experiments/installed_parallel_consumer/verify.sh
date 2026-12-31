#!/usr/bin/env bash
set -euo pipefail
build=$(realpath "${1:?Read-authorized completed producer build}")
out=$(realpath -m "${2:?Independent new output dir}")
cmake_bin="${CMAKE_BIN:-cmake}"
ctest_bin="${CTEST_BIN:-ctest}"
here="$(dirname "$(realpath "$0")")"
test ! -e "$out"
mkdir -p "$out"
"$cmake_bin" --install "$build" --prefix "$out/original-install" > "$out/install.log" 2>&1
# Verify actual relocatability without any source/build-tree configuration.
mv "$out/original-install" "$out/relocated-sdk"
"$cmake_bin" -S "$here/consumer" -B "$out/consumer-build" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$out/relocated-sdk" \
  -DCMAKE_FIND_USE_PACKAGE_REGISTRY=FALSE -DCMAKE_FIND_USE_SYSTEM_PACKAGE_REGISTRY=FALSE \
  -DCMAKE_EXPORT_COMPILE_COMMANDS=ON > "$out/config.log" 2>&1
"$cmake_bin" --build "$out/consumer-build" --verbose > "$out/build.log" 2>&1
"$ctest_bin" --test-dir "$out/consumer-build" -V > "$out/ctest.log" 2>&1
"$out/consumer-build/verify_installed_parallel" > "$out/repeat.log"
