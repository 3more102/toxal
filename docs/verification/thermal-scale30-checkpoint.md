# 30.08M thermal checkpoint and recovery probe

The scale witness uses the existing manufactured mixed-boundary transient
case: 30,081,024 tetrahedra, 5,108,787 nodes, and 5,069,184 free temperature
unknowns. A four-step run (not a soak) saves native v2 after the third
accepted step. A fresh process must reproduce the fourth step's field and
ledger, reject a one-iteration CG cap without publishing a new step, and
reject a syntactically valid one-digit edit of the checkpoint with a CRC-64
failure.

## Memory and storage

With the former checkpoint validation, the host accepted three steps at
a 7,800 MiB per-process address-space cap, then `std::bad_alloc` occurred
while opening the checkpoint payload. The staged file was empty; no
checkpoint was committed. All four valid prefix fields and three ledger
rows exactly matched the prior reference. The live virtual size was
7,844,768 KiB, leaving 142,432 KiB until the cap. Compact duplicate-key
staging alone had a theoretical 470,016 KiB reservation, and the old bounded
face target could use 256 MiB of packed face records.

The checkpoint validator now applies least-vertex partitioning to both
canonical tetrahedra and faces and defaults to 4,194,304 records (64 MiB
at 16 bytes per packed record, with counts released before key staging).
Equal keys remain in one bucket and no mesh validity check is skipped.
The usual non-checkpoint mesh validator is unchanged. Exceptional input
with more than the target's records sharing a least vertex still falls
back to full exact staging. Binning trades extra scans for a lower typical
peak; it is not a universal hard memory bound. A second attempt with
binning wrote part of the payload to tmpfs but was killed (137) before
commit. That exit did not provide a formal host kill reason. The uncommitted
part was not treated as evidence of a successful checkpoint.

The scale probe therefore streams the canonical v2 byte sequence through
a FIFO to one zstd compressor, atomically promoting the closed compressed
staging file only after both producer and consumer succeed. The option
below keeps it on a distinct disk-backed path instead of charging all
uncompressed checkpoint bytes to tmpfs during the solve. The normal
file-based writer path and checkpoint format are unchanged. On reading,
the decoder streams bytes to the existing checked native v2 reader.
Both compressed and native SHA-256 digests are retained; CRC-64 remains
the in-format corruption check, not an authenticity signature.

## Reproduce

Build the Linux Release static core. Use a new raw directory, a distinct new
checkpoint directory, and authorize suitable host memory. Keep the run
exclusive. The compressor has a separate 512 MiB file-size limit when
using an external store, whose parent must have 528 MiB free. Do not use
cloud- or network-mounted storage unless its availability and performance
are independently established.

```bash
TOXAL_SCALE_CORE_ARCHIVE="$PWD/build/libtoxal_core.a" \
TOXAL_SCALE_EARLY_RELEASE=1 TOXAL_SCALE_VA_CAP_MIB=7800 \
TOXAL_SCALE_CAPACITY=dynamic TOXAL_SCALE_STEPS=4 TOXAL_SCALE_RECOVERY=1 \
TOXAL_SCALE_CHECKPOINT_STORE=/path/to/disk/new-checkpoint-dir \
bash verification/experiments/run_thermal_scale30_probe.sh "$PWD" /tmp/new-scale30-dir
python3 verification/experiments/verify_scale30_repeat.py /tmp/new-scale30-dir
```

The verify command requires Python 3.11+ and GNU sha256sum. The runner uses
Linux, a POSIX FIFO, and zstd. Nothing is uploaded. Do not count interrupted
prefixes or a 30M four-step success as the independent full-hour gate.

## Measured Linux result (December 9, 2026)

The disk-backed streamed run produced all five fields and four accepted
steps at 7,800 MiB virtual cap. Its five field digests and full step
ledger match the previous no-checkpoint four-step run byte for byte.

| Check | Result |
| --- | ---: |
| Continuous solver time (exclusive of callbacks) | 797.971 s |
| Witness solve wall time (includes checkpoint callback) | 833.310 s |
| Peak RSS / virtual memory | 7,773,184 / 7,844,772 KiB |
| Maximum temperature / wall energy / balance defect | 3.052e-10 K / 4.076e-11 J / 7.650e-11 J |
| Native payload / compressed stored checkpoint | 1,242,568,166 / 188,043,660 bytes |
| Fresh step-4 replay witness wall / peak RSS | 236.193 s / 7,224,648 KiB |

In the first streamed invocation, the main solve and compressed checkpoint
completed, but zstd's CLI refused the symlink from the raw run directory to
the disk store. After resolving the regular path, the separate recovery
helper verified the already completed run, without repeating or changing
its solve. The fresh replay reproduced its field suffix and fourth ledger
row exactly. A forced one-iteration cap emitted only the previously
accepted field; the one-digit CRC control emitted no field. The helper's
success marker and exit status are separate from the original solve log.
If verification is interrupted after a complete scale pass, the recovery
helper can be used on the same artifact set before any recovery outputs
exist; do not remove or overwrite earlier evidence to force a retry.

Linux Release passed 561 unit cases and all 18 configured CTest groups
(examples off). There were 22 focused ASan/UBSan passes (changed mesh
translation unit and test sources instrumented, leaks off), 20 Python
audit cases, four invalid-configuration controls, and exact native stream
replay on the smaller 786,432-tetrahedron smoke mesh. Windows, longer 30M
endurance, and commercial products were not measured. Different host
allocations and checkpoint storage paths are not a controlled speed
comparison.
