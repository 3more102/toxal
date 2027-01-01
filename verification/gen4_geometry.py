"""Compare native tetrahedral summaries against exact binary-coordinate geometry."""
import csv
import itertools
import math
import subprocess
import sys
from verify_gmsh_small_dihedrals import exact_quality


def cases():
    for exponent, height, shear, turn, offset in itertools.product(
            (-260, 0, 250), (0, -4, -12, -20, -28, -34, -38, -40),
            (-0.5, -0.125, 0, 0.25, 0.75), (0, 1, 2, 3), (0, 2)):
        points = [(0, 0, 0), (1, 0, 0), (shear, 1, 0), (1 + shear, 1, 2.**height)]
        if turn == 1:
            points = [(-y, x, z) for x, y, z in points]
        elif turn == 2:
            points = [(z, x, y) for x, y, z in points]
        elif turn == 3:
            points = [(y, -z, -x) for x, y, z in points]
        points = [tuple(math.ldexp(v + offset, exponent) for v in p) for p in points]
        ref = exact_quality(dict(enumerate(points)), [(0, 1, 2, 3)])
        for order in itertools.permutations(range(4)):
            yield (exponent, height, shear, int(turn), offset, ''.join(map(str, order))), [
                points[i] for i in order], ref


def main():
    rows = list(cases())
    inputs = ''.join(' '.join(str(x) for p in pts for x in p) + '\n' for _, pts, _ in rows)
    output = subprocess.run([sys.argv[1]], input=inputs, capture_output=True,
                            text=True, check=True).stdout.splitlines()
    failed = 0
    with open(sys.argv[2], 'w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow('id scale_pow2 height_pow2 shear rotation shift order volume_rel ratio_rel angle_rel status'.split())
        for i, ((params, _, ref), line) in enumerate(zip(rows, output, strict=True)):
            errors = [math.inf] * 3
            if line != 'rejected':
                volume, ratio, angle = map(float, line.split())
                errors = [abs(v-r)/r for v, r in zip((volume, ratio, math.degrees(angle)), ref)]
            ok = all(e <= 1e-10 for e in errors)
            failed += not ok
            writer.writerow([i, *params, *errors, 'PASS' if ok else 'FAIL'])
    print(len(rows), 'cases,', failed, 'failures')
    return int(bool(failed))


if __name__ == '__main__':
    sys.exit(main())
