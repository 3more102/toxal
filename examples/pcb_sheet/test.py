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
            if not proc.returncode or proc.stdout:
                raise AssertionError('bad input accepted or output published')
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

    def test_fail_closed(self):
        for original, change in [('END',''), ('END','END extra'), ('CORE','core'), ('1 1 25','257 1 25'),
                                 ('TRACE 0','TRACE 1'), ('.0039','nan'), ('.0005 1','.0005 100'),
                                 ('.04 .03 .0005','0 0 .0005'), ('POWER .02','POWER .09')]:
            with self.subTest(change=change):
                solve(SINGLE.replace(original, change), valid=False)


if __name__ == '__main__':
    unittest.main()
