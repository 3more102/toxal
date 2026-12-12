#!/usr/bin/env python3
"""Check a four-step 30M probe against the established two-step trajectory.

Use after run_thermal_scale30_probe.sh returns successful. The baseline digests
are the archived final headers/ledger for the 2026-12-08 04:34 UTC control.
"""
import csv, hashlib, json, subprocess, sys
from pathlib import Path

from check_thermal_m1_progress import inspect_ledger, inspect_memory, inspect_progress

if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Usage: python3 verify_scale30_repeat.py COMPLETED_RUN_DIR (without -O)")
raw = Path(sys.argv[1])
status = (raw/'status.txt').read_text().splitlines()
expected = {'SCALE_PROBE_MULTI_STEP_PASS', 'steps=4',
            'cells=30081024', 'capacity=dynamic', 'cap_mib=7800', 'early_release=1'}
assert expected.issubset(status), status
if 'recovery=1' not in status:
    assert 'exit_code=0' in status, status
steps = 4
cap_mib = 7800
frame = 129*129*307*8
trace = raw/'scale.trace'
ledger = raw/'scale.ledger'
try:
    # Reapply the live run's numerical gates to the archived files before
    # spending time hashing data. A matching prefix proves only that prefix.
    with (raw/'scale.progress').open(newline="") as f:
        lines = f.readlines()
    if lines and not lines[-1].endswith("\n"):
        raise ValueError("Truncated final progress line")
    frames_count, solver_seconds, _ = inspect_progress(
        csv.reader(lines), trace.stat().st_size, frame, steps=steps, minimum=0)
    with ledger.open(newline="") as f:
        inspect_ledger(csv.reader(f), steps, full=True)
    with (raw/'scale.memory').open(newline="") as f:
        peak_rss, peak_virtual = inspect_memory(
            csv.reader(f), frames_count, full=True, cap_kib=cap_mib*1024)
except (OSError, ValueError) as error:
    raise SystemExit(f"Invalid scale evidence: {error}") from error
rows = list(csv.DictReader(lines))
with trace.open('rb') as f:
    prefix = hashlib.sha256()
    frames = []
    for i in range(5):
        h = hashlib.sha256()
        left = frame
        while left:
            chunk = f.read(min(left, 1024*1024))
            assert chunk
            h.update(chunk)
            if i < 3:
                prefix.update(chunk)
            left -= len(chunk)
        frames.append(h.hexdigest())
assert prefix.hexdigest() == '168adb436dae516ea18685824b5c97ea74ecf61cb867f7f96f370a0915afac44', (
    'Archived field prefix differs from the established two-step trajectory')
ledger_prefix = b''.join((raw/'scale.ledger').read_bytes().splitlines(keepends=True)[:2])
ledger_hash = hashlib.sha256(ledger_prefix).hexdigest()
assert ledger_hash == '407619f930b2dfc44caa2a1b06e4b706fe284da01e660ac5c4427832f555b683'
start = [x.split('=', 1)[1] for x in status if x.startswith('started=')][0]
finish = [x.split('=', 1)[1] for x in status if x.startswith('finished=')][0]
out = {
    'scope':'4-step manufactured scale probe, not a 30M endurance or recovery claim',
    'tetrahedra':30081024,
    'nodes':129*129*307,
    'free_dof':128*129*307,
    'started':start,
    'finished':finish,
    'accepted_steps':steps,
    'solver_seconds':solver_seconds,
    'max_field_error_K':max(float(r['field_max_error']) for r in rows),
    'max_wall_energy_error_J':max(float(r['wall_energy_error']) for r in rows),
    'peak_rss_kib':peak_rss,
    'peak_virtual_kib':peak_virtual,
    'virtual_cap_mib':cap_mib,
    'prior_two_step_field_prefix_sha256':prefix.hexdigest(),
    'prior_two_step_ledger_prefix_sha256':ledger_hash,
    'five_frame_sha256':frames
}
if 'recovery=1' in status:
    recovery_status = (raw/'recovery.status').read_text().splitlines()
    assert {'SCALE_PROBE_V2_RECOVERY_PASS', 'exit_code=0'}.issubset(recovery_status)
    assert not any(line.startswith('failed_phase=') for line in recovery_status)
    proof = subprocess.run(
        ['sha256sum', '-c', 'recovery-artifacts.sha256'], cwd=raw,
        capture_output=True, text=True, check=True)
    assert len(proof.stdout.splitlines()) == 6, proof.stdout
    def file_sha(path):
        with path.open('rb') as f:
            return hashlib.file_digest(f, 'sha256').hexdigest()
    with trace.open('rb') as f:
        f.seek(3 * frame)
        suffix_hash = hashlib.file_digest(f, 'sha256').hexdigest()
    assert (raw/'resume.trace').stat().st_size == 2 * frame
    assert file_sha(raw/'resume.trace') == suffix_hash
    last_row = (raw/'scale.ledger').read_bytes().splitlines(keepends=True)[-1]
    assert (raw/'resume.ledger').read_bytes() == last_row
    assert (raw/'cap.trace').stat().st_size == frame
    assert file_sha(raw/'cap.trace') == frames[3]
    assert not (raw/'cap.ledger').read_bytes()
    assert (raw/'corrupt.trace').stat().st_size == 0
    assert not (raw/'corrupt.ledger').exists()
    assert 'CRC-64 mismatch' in (raw/'corrupt.err').read_text()
    with (raw/'resume.csv').open() as f:
        resume = next(csv.reader(f))
    assert resume[:5] == ['30081024', '100000000', 'moving', 'pass', '2']
    assert int(resume[-1]) <= 7800*1024
    out['scope'] = '4-step manufactured scale and native v2 recovery probe; not an endurance test'
    out['recovery'] = {
        'checkpoint_at_accepted_step': 3,
        'started': next(x.split('=', 1)[1] for x in recovery_status if x.startswith('started=')),
        'finished': next(x.split('=', 1)[1] for x in recovery_status if x.startswith('finished=')),
        'resumed_steps': 1,
        'exact_suffix_and_ledger': True,
        'forced_iteration_limit_rejected': True,
        'corrupt_checkpoint_rejected': True,
        'restart_witness_wall_seconds': float(resume[-3]),
        'restart_peak_rss_kib': int(resume[-2]),
        'restart_peak_virtual_kib': int(resume[-1]),
        'checkpoint_zstd_sha256': file_sha(raw/'state.chk.zst'),
        'native_checkpoint_sha256': (raw/'native-state.sha256').read_text().split()[0]
    }
print(json.dumps(out,indent=2))
