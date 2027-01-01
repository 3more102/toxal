#!/usr/bin/env bash
set -euo pipefail
a=$(realpath "$1"); b=$(realpath "$2")
cmp "$a/SHA256SUMS" "$b/SHA256SUMS"
for f in "$a" "$b";do (cd "$f/run1";sha256sum -c ../SHA256SUMS);done
