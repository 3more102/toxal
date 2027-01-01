#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../.." && pwd);base=$(realpath "$1");out=$(realpath -m "$2")
mkdir -p "$out";cd "$root"
for name in target_floor strict_prefix reverse_ties;do
 case "$name" in
  target_floor) sed 's/if(remainder)exact::add_word(target,0,1U);/if(remainder)exact::add_word(target,0,0U);/' src/fem/mesh_refinement_3d.cpp ;;
  strict_prefix) sed 's/return true;$/return true;/' src/fem/mesh_refinement_3d.cpp | python3 -c 'import sys; s=sys.stdin.read(); a=s.index("bool exact_bulk_ge"); b=s.index("} // namespace",a); print(s[:a]+s[a:b].replace("return true;","return false;")+s[b:],end="")' ;;
  reverse_ties) sed 's/return left < right;/return left > right;/' src/fem/mesh_refinement_3d.cpp ;;
 esac > "$out/$name.cpp"
 g++ -std=c++20 -O2 -Isrc/fem -Iinclude -c "$out/$name.cpp" -o "$out/$name.o"
 g++ -std=c++20 -O2 -Iinclude -Itests tests/test_main.cpp tests/test_exact_dorfler_3d.cpp "$out/$name.o" "$base/mesh3d.o" -o "$out/$name"
 if "$out/$name" > "$out/$name.log" 2>&1;then echo "Mutant survived $name";exit 1;fi
 grep -q '^\[FAIL\]' "$out/$name.log"
 echo "Rejected $name"
done
