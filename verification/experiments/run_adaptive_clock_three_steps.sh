#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 3 || ! $3 =~ ^[0-9]+$ ]]; then
    echo "usage: $0 PROBE NEW_OUTPUT_DIR CPU" >&2
    exit 2
fi
probe=$(realpath -e "$1")
[[ -x $probe ]]
out=$2
cpu=$3
mkdir -- "$out"
printf 'source_revision=%s\n' "$(git -C "$(dirname "$0")" rev-parse HEAD)" > "$out/host.txt"
uname -smr >> "$out/host.txt"
grep -m1 'model name' /proc/cpuinfo >> "$out/host.txt"
printf 'cpu=%s\nvirtual_cap_KiB=1048576\n' "$cpu" >> "$out/host.txt"
run() {
    local label=$1
    shift
    (ulimit -v 1048576; taskset -c "$cpu" "$probe" "$@") > "$out/$label.csv" 2> "$out/$label.time"
    [[ $(wc -l < "$out/$label.csv") -eq 3 && $(wc -l < "$out/$label.time") -eq 1 ]]
}
for grid in ordinary rounded; do
    for scheme in cn be; do
        run "32-$scheme-$grid" 32 "$scheme" "$grid"
    done
done
run 64-cn-rounded 64 cn rounded
run 64-be-rounded 64 be rounded
run 64-cn-rounded-repeat 64 cn rounded
cmp -- "$out/64-cn-rounded.csv" "$out/64-cn-rounded-repeat.csv"
sha256sum "$out/64-cn-rounded.csv" > "$out/PASS.sha256"
