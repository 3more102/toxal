#!/bin/bash
set -euo pipefail
a=$(realpath "$1");b=$(realpath "$2")
manifest(){
 (cd "$1";find . -type f -path './*.raw/*.csv' -print0 | sort -z | xargs -0 sha256sum)
}
manifest "$a" >"$a/SCIENCE_SHA256SUMS"
manifest "$b" >"$b/SCIENCE_SHA256SUMS"
test "$(wc -l <"$a/SCIENCE_SHA256SUMS")" -eq 21
cmp "$a/SCIENCE_SHA256SUMS" "$b/SCIENCE_SHA256SUMS"
expected="$(dirname "$(realpath "$0")")/generation6_wave1_expected.sha256"
(if [[ -f "$expected" ]];then cd "$a";sha256sum -c "$expected" >&2;fi)
cat "$a/SCIENCE_SHA256SUMS"
