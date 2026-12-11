#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: $0 BUILT_CHECKOUT NEW_OUTPUT_DIRECTORY wide|huge|max" >&2
    exit 2
fi
build=$(realpath -e "$1")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
profile=$3
case "$profile" in
    wide) all=4; save=2 ;;
    huge) all=10; save=6 ;;
    max) all=4; save=2 ;;
    *) exit 2 ;;
esac
mkdir "$2"
cd "$2"
"${CXX:-c++}" -std=c++20 -Wall -Wextra -Wpedantic -O3 -DNDEBUG -I"$build/include" \
    "$here/verify_main_dynamic_capacity_3d.cpp" "$build/build/libtoxal_core.a" -o soak
run() (
    if [[ -n "${TOXAL_RESTART_VA_CAP_MIB:-}" ]]; then
        [[ "$TOXAL_RESTART_VA_CAP_MIB" =~ ^[1-9][0-9]{1,5}$ ]]
        ulimit -v "$((TOXAL_RESTART_VA_CAP_MIB*1024))"
    fi
    exec ./soak "$@"
)
run 100000000 moving "$profile" full.trace "$all" --save state.chk full.ledger "$save" >full.csv 2>full.err
sha256sum state.chk >state.chk.sha256
sha256sum --check state.chk.sha256
run 100000000 moving "$profile" resume.trace "$((all-save))" --resume state.chk resume.ledger >resume.csv 2>resume.err
run 100000000 moving "$profile" fault.trace 1 --fault state.chk fault.ledger >fault.csv 2>fault.err
# Native v1 must reject a checkpoint truncated near the end without
# publishing a field or opening the diagnostic ledger.
cp --reflink=auto state.chk truncated.chk
truncate -s -256 truncated.chk
rc=0
run 100000000 moving "$profile" truncated.trace 1 --resume truncated.chk truncated.ledger >truncated.csv 2>truncated.err || rc=$?
printf '%s\n' "$rc" >truncated.exit
test "$rc" -eq 1
test ! -s truncated.trace
test ! -e truncated.ledger
grep -Fi 'checkpoint' truncated.err
rm -- truncated.chk
python3 "$here/check_main_capacity_soak.py" . "$profile"
sha256sum state.chk
