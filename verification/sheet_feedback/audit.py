"""Paired Linux audit for the PCB_SHEET_1 CLI with independent strip solutions."""
import csv
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
DEMO = HERE.parents[1] / "examples/pcb_sheet/demo.pcb1"
MESHES = ((1, 2), (6, 4), (12, 8), (24, 16), (48, 32))
MAX_ERROR = 2e-6


def strip(nx, ny, h, alpha, target, profile):
    """Construct a laterally uniform layer per row. Solve the row equations."""
    width, height, ambient = .06, .04, 25.
    foil, trace, rho = 35e-6, .0003, 1.72e-8
    pitch = height / ny
    resistance = rho * width / (foil * trace)
    current = math.sqrt(target * width * pitch * 20 / resistance)
    deck = [f'PCB_SHEET_1 {width} {height} {nx} {ny} {ambient} {h}',
            'CORE .0016 .36', '1', f'FOIL {foil} 395 {rho} {alpha}', str(ny)]
    watts = []
    for j in range(ny):
        y = (j+.5)*pitch
        amps = current if profile == "uniform" or j < ny//2 else current/2
        watts.append(amps**2 * resistance)
        deck.append(f'TRACE 0 0 {y} {width} {y} {trace} {amps}')
    deck.extend(['0', 'END'])
    sink = h * width * pitch
    load = [w * (1 + alpha*(ambient-20)) for w in watts]
    if profile == "uniform":
        rise = [load[0] / (sink - alpha*watts[0])] * ny
    else:
        # Integrate the finite-volume equations across the full width.
        # A tridiagonal sweep along y has no x-grid or CSR dependency.
        g = (.0016*.36 + 395*foil*trace/pitch)*width/pitch
        d = [sink + (1 if j in (0, ny-1) else 2)*g - alpha*w
             for j, w in enumerate(watts)]
        for j in range(1, ny):
            d[j] -= g*g/d[j-1]
            load[j] += g*load[j-1]/d[j-1]
        rise = [0.]*ny
        rise[-1] = load[-1]/d[-1]
        for j in reversed(range(ny-1)):
            rise[j] = (load[j]+g*rise[j+1])/d[j]
    return '\n'.join(deck)+'\n', [ambient+t for t in rise for _ in range(nx)]


def run(exe, path, method, root):
    args = [exe, str(path)] + (['--affine'] if method == 'affine' else [])
    with (root / 'out.json').open('wb') as output:
        start = time.perf_counter_ns()
        pid = os.posix_spawn(exe, args, os.environ,
                             file_actions=[(os.POSIX_SPAWN_DUP2, output.fileno(), 1)])
        _, status, usage = os.wait4(pid, 0)
        elapsed = time.perf_counter_ns() - start
    if status:
        raise RuntimeError(f'CLI failed with wait status {status} on {path.read_text()}')
    result = json.loads((root/'out.json').read_bytes())
    return result, dict(wall_ns=elapsed, cpu_us=round(1e6*(usage.ru_utime+usage.ru_stime)),
                        peak_rss_KiB=usage.ru_maxrss)


def main():
    exe = str(Path(sys.argv[1]).resolve())
    rev = subprocess.check_output(
        ['git', 'log', '-1', '--format=%H', '--', 'examples/pcb_sheet/main.cpp'],
        cwd=HERE.parents[1], text=True).strip()
    jobs = itertools.product(MESHES, [18, 30], [.002, .00393], [12, 40, 70], ['uniform', 'step'])
    rows = []
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        path = root / 'case.pcb1'
        for i, ((nx, ny), h, alpha, target, profile) in enumerate(jobs):
            data, ref = strip(nx, ny, h, alpha, target, profile)
            path.write_text(data)
            methods = ['cached', 'affine']
            if i % 2:
                methods.reverse()
            for method in methods:
                result, timing = run(exe, path, method, root)
                field = result['temperature_C']
                maximum = max(abs(x-y) for x, y in zip(field, ref, strict=True))
                history = result['coupled_residual_W']
                power = result['joule_W']
                balance = result['balance_W']
                expected_power = h*.06*.04*(math.fsum(ref)/len(ref) - 25)
                passed = (maximum < MAX_ERROR and abs(balance) <= 1e-13 + power*1e-8
                          and abs(power-expected_power) < 1e-7
                          and history[-1] <= 1e-15 + power*1e-10
                          and all(map(math.isfinite, [*field, *history, power, balance]))
                          and (method != 'affine' or len(history) == 1))
                rows.append(dict(case=f'strip-{i:03}', method=method, source_commit=rev,
                                 deck_sha256=hashlib.sha256(data.encode()).hexdigest(),
                                 nx=nx, ny=ny, cooling=h, alpha=alpha, target=target, profile=profile,
                                 reference_peak_C=max(ref), computed_peak_C=max(field),
                                 max_abs_error_K=maximum, rel_inf_error_rise=maximum/(max(ref)-25),
                                 expected_W=expected_power, joule_W=power, balance_W=balance,
                                 cg_iterations=result['cg_iterations'], residuals_W=json.dumps(history),
                                 **timing, status='pass' if passed else 'fail'))
        for method in ('cached', 'affine'):
            result, timing = run(exe, DEMO, method, root)
            print('demo', method, timing, result['cg_iterations'], max(result['temperature_C']),
                  result['balance_W'])
    with (HERE / 'results.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    for method in ('cached', 'affine'):
        group = [r for r in rows if r['method'] == method]
        print(method, len(group), 'max error K', max(r['max_abs_error_K'] for r in group),
              'max |balance| W', max(abs(r['balance_W']) for r in group),
              'CG', sum(r['cg_iterations'] for r in group),
              'CPU us', sum(r['cpu_us'] for r in group),
              'wall ns', sum(r['wall_ns'] for r in group),
              'peak RSS KiB', max(r['peak_rss_KiB'] for r in group))
    if any(r['status'] != 'pass' for r in rows):
        raise SystemExit('failed verification, see results.csv')


if __name__ == '__main__':
    main()
