"""Analytic and malformed-input gates for the installed CLI."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

CLI = sys.argv.pop(1)
SINGLE = """PCB_SHEET_1 .04 .03 1 1 25 20
CORE .0016 .4
1
FOIL .000035 400 1.7e-8 .0039
1
TRACE 0 0 0 .04 .03 .0005 1
1
POWER .02 .015 .1
END
"""


def solve(data, *flags, valid=True):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory, 'case.pcb1')
        path.write_text(data)
        proc = subprocess.run([CLI, str(path), *flags], capture_output=True, text=True, timeout=30)
        if not valid:
            if (proc.returncode != 1 or proc.stdout or not proc.stderr.startswith('PCB sheet: ')
                    or len(proc.stderr.splitlines()) != 1):
                raise AssertionError(f'expected clean rejection, got {proc!r}')
            return
        if proc.returncode:
            raise AssertionError(proc.stderr)
        return json.loads(proc.stdout)


class SheetTests(unittest.TestCase):
    def test_self_heating(self):
        result = solve(SINGLE)
        cold = 1.7e-8 * .05 / (.0005 * .000035)
        expected = (.1 + cold * (1 + .0039 * 5)) / (.04 * .03 * 20 - cold * .0039)
        self.assertAlmostEqual(result['temperature_C'][0], 25 + expected, places=8)
        self.assertLess(abs(result['balance_W']), 1e-10)

    def test_two_cell_conductance(self):
        case = SINGLE.replace('1 1 25', '2 1 25').replace('1\nTRACE 0 0 0 .04 .03 .0005 1', '0')
        a, b = solve(case)['temperature_C']
        self.assertAlmostEqual(b - a, .1 / (.02*.03*20 + 2*.0016*.4*.03/.02), places=8)
        self.assertAlmostEqual(a+b-50, .1/(.02*.03*20), places=8)

    def test_diagonal_split(self):
        for nx, ny in ((2, 2), (7, 5), (19, 29)):
            data = SINGLE.replace('1 1 25', f'{nx} {ny} 25').replace('.0039','0')
            result = solve(data)
            self.assertAlmostEqual(result['joule_W'], 1.7e-8*.05/(.0005*.000035), places=12)
            self.assertLess(abs(result['balance_W']), 1e-9)

    def test_cache_equivalence(self):
        data = Path(__file__).with_name('demo.pcb1').read_text()
        self.assertEqual(solve(data), solve(data, '--rebuild'))

    def test_affine_ambient_and_multiple_traces(self):
        # Different temperature coefficients and non-reference ambient.
        data = SINGLE.replace('25 20', '55 20').replace(
            '1\nFOIL', '2\nFOIL .000035 400 1.7e-8 .002\nFOIL').replace(
            '1\nTRACE', '2\nTRACE 1 0 0 .04 .03 .0005 2\nTRACE')
        result = solve(data, '--affine')
        cold = 1.7e-8 * .05 / (.0005 * .000035)
        slope = cold * (.002 + 4 * .0039)
        rise = (.1 + 5 * cold + 35 * slope) / (.024 - slope)
        self.assertAlmostEqual(result['temperature_C'][0], 55 + rise, places=10)
        self.assertAlmostEqual(result['joule_W'], 5 * cold + slope * (35 + rise), places=12)
        self.assertLess(abs(result['balance_W']), 1e-12)

    def test_strong_stable_feedback(self):
        data = (SINGLE.replace('25 20', '0 20').replace('.0039', '.01')
                .replace('.0005 1', '.0005 6.16').replace('.015 .1', '.015 0'))
        result = solve(data, '--affine')
        cold = 1.7e-8 * .05 * 6.16**2 / (.0005 * .000035)
        self.assertAlmostEqual(result['temperature_C'][0], .8*cold/(.024-.01*cold), places=9)
        self.assertEqual(len(result['coupled_residual_W']), 1)

    def test_affine_scaled_dominance(self):
        # On this grid the local Joule slope exceeds the air sink on
        # trace cells. Lateral diffusion keeps the entire sheet stable.
        data = Path(__file__).with_name('demo.pcb1').read_text().replace('48 32', '96 64')
        affine = solve(data, '--affine')
        reference = solve(data)
        self.assertEqual(set(affine), set(reference))
        self.assertEqual(len(affine['coupled_residual_W']), 1)
        self.assertLess(affine['coupled_residual_W'][0], 1e-10)
        self.assertLess(abs(affine['balance_W']), 1e-9)
        self.assertEqual(len(affine['temperature_C']), len(reference['temperature_C']))
        self.assertLess(max(abs(x-y) for x, y in zip(
            affine['temperature_C'], reference['temperature_C'])), 1e-6)

    def test_affine_zero_load_and_zero_feedback(self):
        case = SINGLE.replace('.0039', '0')
        self.assertEqual(solve(case), solve(case, '--affine'))
        zero = case.replace('.0005 1', '.0005 0').replace('.015 .1', '.015 0')
        self.assertEqual(solve(zero, '--affine')['temperature_C'], [25])

    def test_affine_fail_closed(self):
        solve(SINGLE, '--affine', '--rebuild', valid=False)
        solve(SINGLE, '--unknown', valid=False)
        # Excessive feedback, excessive temperature and malformed input.
        for change in ('.0005 15', '.0005 10', '.0005 nan'):
            with self.subTest(change=change):
                solve(SINGLE.replace('.0005 1', change), '--affine', valid=False)
        # Positive diagonal entries alone cannot protect against an
        # unstable global mode. Use a high in-plane conductance.
        unstable = (SINGLE.replace('1 1 25', '2 1 25').replace('.0016 .4', '.01 100')
                    .replace('.0005 1', '.0005 15'))
        solve(unstable, '--affine', valid=False)

    def test_reference_pair(self):
        case = Path(__file__).with_name('reference.pcb1').read_text()
        joule20 = 2**2 * 1.7e-8 * .02 / (35e-6 * .0005)
        sink = 20 * .02**2
        g = .0016 * .4 + 400 * 35e-6 * .0005/.02
        effective = sink - joule20*.0039
        total = (.025 + 2*joule20*(1+.0039*5)) / effective
        difference = .025 / (effective + 2*g)
        for mode in ([], ['--rebuild'], ['--affine']):
            with self.subTest(mode=mode):
                result = solve(case, *mode)
                a, b = result['temperature_C']
                self.assertAlmostEqual(a+b-50, total, places=7)
                self.assertAlmostEqual(a-b, difference, places=7)
                self.assertAlmostEqual(result['joule_W'], total*sink-.025, places=9)

    def test_numeric_token_boundaries(self):
        # Each missing separator below used to admit a different deck.
        for old, new in [('.04 .03', '.04.03'), ('1 1 25', '1+1 25'),
                         ('20\nCORE', '20CORE'), ('1\nPOWER', '1POWER'),
                         ('.015 .1', '.015 1e-4000'),
                         ('1 1 25', '1.000000000000000000001 1 25'),
                         ('1 1 25', '9999999999999999999999e-22 1 25'),
                         ('1 1 25', '0'*128 + '1 1 25'),
                         ('25 20', '+-0 20'), ('25 20', '0\x00 20'),
                         ('END', 'END ' + 'X'*4096)]:
            with self.subTest(old=old, new=new[:24]):
                solve(SINGLE.replace(old, new), valid=False)

    def test_decimal_integer_compatibility(self):
        expected = solve(SINGLE)
        for count in ['1.', '+1', '0'*127+'1', '10.0e-1', '.001E+3', '001.00']:
            with self.subTest(count=count):
                case = SINGLE.replace('1 1 25', f'{count} 1 +25').rstrip()
                self.assertEqual(solve(case), expected)

    def test_fail_closed(self):
        for original, change in [('END',''), ('END','END extra'), ('CORE','core'), ('1 1 25','257 1 25'),
                                 ('TRACE 0','TRACE 1'), ('.0039','nan'), ('.0005 1','.0005 100'),
                                 ('.04 .03 .0005','0 0 .0005'), ('POWER .02','POWER .09')]:
            with self.subTest(change=change):
                solve(SINGLE.replace(original, change), valid=False)


if __name__ == '__main__':
    unittest.main()
