#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: $0 PREVIOUS_STATIC_OWNER_CHECKOUT RESTORED_CHECKOUT NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
previous=$(realpath -e "$1")
restored=$(realpath -e "$2")
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir "$3"
cd "$3"
unset TOXAL_STATIC_MATERIALS TOXAL_CAPACITY_MEMORY_CSV
"${CXX:-c++}" -O3 -DNDEBUG -std=c++20 -DTOXAL_WITNESS_CHECKPOINT_V2 -I"$restored/include" \
    "$here/verify_main_dynamic_capacity_3d.cpp" "$restored/build/libtoxal_core.a" -o solve
"${CXX:-c++}" -O3 -DNDEBUG -std=c++20 -I"$previous/include" \
    "$here/verify_main_checkpoint_v2_3d.cpp" "$previous/build/libtoxal_core.a" -o old-inspect
"${CXX:-c++}" -O3 -DNDEBUG -std=c++20 -I"$restored/include" \
    "$here/verify_main_checkpoint_v2_3d.cpp" "$restored/build/libtoxal_core.a" -o new-inspect

# Recreate a small, exact verified restart without copying the lost 760 MB file.
./solve 100000000 moving wide wide.full.trace 2 --save-v2 wide.chk wide.full.ledger 1 >wide.full.csv
./solve 100000000 moving wide wide.resume.trace 1 --resume-v2 wide.chk wide.resume.ledger >wide.resume.csv
grep -q '^786432,100000000,moving,pass,3,' wide.full.csv
grep -q '^786432,100000000,moving,pass,2,' wide.resume.csv
frame=$((65*65*33*8))
tail -c "$((2*frame))" wide.full.trace | cmp - wide.resume.trace
tail -n 1 wide.full.ledger | cmp - wide.resume.ledger
TOXAL_CHECKPOINT_PROFILE=wide ./old-inspect wide.chk --to-v2 wide.old-rewrite.chk >wide.old-inspect.csv
cmp wide.chk wide.old-rewrite.chk
rm -- wide.old-rewrite.chk
TOXAL_CHECKPOINT_PROFILE=wide ./new-inspect wide.chk --verified >wide.new-inspect.csv
sha256sum wide.chk wide.full.trace wide.resume.trace wide.resume.ledger

# Fixed regression fingerprint from the previous 20.45M validated run.
(ulimit -v $((8000*1024)); ./solve 100000000 moving frontier frontier.trace) >frontier.csv
grep -q '^20447232,100000000,moving,pass,3,' frontier.csv
printf '%s  frontier.trace\n' 70fa441c3bbe770c3746fbb618c5677ecb13279f748c11fc1718f03f0d44102e | sha256sum -c -
cat frontier.csv
