"""The acceptance gate must never promote partial or fragmented measurements."""
import io
import unittest

from check_thermal_m1_progress import (
    CG_HEADER, HEADER, MEMORY_HEADER, PHASE_HEADER, inspect_cg, inspect_ledger,
    inspect_memory, inspect_phases, inspect_progress,
)
from check_thermal_m1_corruption import feed_mutated_checkpoint


def row(kind, index, seconds, *, field="1e-11", wall="2e-11"):
    return [kind, str(index), str(.25 + index*.125), str(seconds), field, wall]


class EnduranceProgressTest(unittest.TestCase):
    def setUp(self):
        self.prefix = [HEADER, row("field", 0, 4), row("field", 1, 201),
                       row("field", 2, 401)]
        self.full = self.prefix + [row("return", 2, 402)]

    def audit(self, rows, trace=120, **opts):
        return inspect_progress(iter(rows), trace, 40, **opts)

    def test_audit_complete_and_prefix(self):
        self.assertEqual(self.audit(self.full, steps=2, minimum=400), (3, 402, True))
        self.assertEqual(self.audit(self.prefix, 171), (3, 401, False))

    def test_reject_lost_process_even_with_all_expected_frames(self):
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            self.audit(self.prefix, steps=2, minimum=400)

    def test_reject_missing_or_extra_trace(self):
        for trace, message in ((119, "absent"), (121, "Incomplete")):
            with self.subTest(trace=trace), self.assertRaisesRegex(ValueError, message):
                self.audit(self.full, trace, steps=2, minimum=400)

    def test_reject_concatenation_and_short_solve(self):
        with self.assertRaisesRegex(ValueError, "Missing or repeated"):
            self.audit(self.prefix + [row("field", 0, 500)], trace=240)
        with self.assertRaisesRegex(ValueError, "Invalid solver or physical time"):
            self.audit(self.prefix + [row("field", 3, 300)], trace=160)
        with self.assertRaisesRegex(ValueError, "require 403"):
            self.audit(self.full, steps=2, minimum=403)

    def test_reject_nonfinite_and_physical_failures(self):
        for bad in (row("field", 1, 200, field="nan"),
                    row("field", 1, 200, field="9e-7"),
                    row("field", 1, 200, wall="2e-6")):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.audit(self.prefix[:2] + [bad])


    def test_ledger_keeps_only_the_committed_prefix(self):
        valid = [".375", "1", "1", "0", ".72265625", "-.72265625", "0",
                 "100", "1e-13", "1", "-.72265625"]
        # Trailing bytes might be flushed before the corresponding field/marker.
        self.assertEqual(inspect_ledger([valid, ["partial"]], 1, full=False), 1)
        with self.assertRaisesRegex(ValueError, "Unexpected extra"):
            inspect_ledger([valid, ["partial"]], 1, full=True)
        with self.assertRaisesRegex(ValueError, "Missing or malformed"):
            inspect_ledger([], 1, full=False)

    def test_ledger_rejects_bad_time_balance_and_residual(self):
        valid = [".375", "1", "1", "0", ".72265625", "-.72265625", "0",
                 "100", "1e-13", "1", "-.72265625"]
        for column, value, message in ((0, ".5", "time"), (6, "1", "balance"),
                                        (8, ".5", "CG"), (9, "inf", "Nonfinite")):
            bad = valid.copy()
            bad[column] = value
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, message):
                inspect_ledger([bad], 1, full=False)


    def test_phases_verify_completed_steps_only(self):
        row = ["1", ".5", "1", ".5", "0", "3", "0"]
        self.assertEqual(inspect_phases([PHASE_HEADER, row, ["partial"]], 1,
                                        full=False, elapsed=6.)["linear_s"], 3.)
        with self.assertRaisesRegex(ValueError, "extra"):
            inspect_phases([PHASE_HEADER, row, ["partial"]], 1, full=True, elapsed=6.)
        with self.assertRaisesRegex(ValueError, "exceed"):
            inspect_phases([PHASE_HEADER, row], 1, full=True, elapsed=4.)
        for values in (["2", *row[1:]], ["1", "nan", *row[2:]],
                       ["1", "-1", *row[2:]], ["1", *(["0"]*6)]):
            with self.assertRaises(ValueError):
                inspect_phases([PHASE_HEADER, values], 1, full=True, elapsed=6.)


    def test_cg_profile_must_be_a_subset_of_linear_phase(self):
        outer = [PHASE_HEADER, ["1", "0", "0", "1", "1", "4", "0"]]
        row = ["1", ".5", "1", "2", "21", "19", "1"]
        counts = inspect_cg([CG_HEADER, row], outer, 1, full=True)
        self.assertEqual(counts["matvec_calls"], 21)
        self.assertEqual(counts["preconditioner_s"], 2.)
        for column, bad in ((0, "2"), (1, "2"), (2, "inf"), (4, "0"), (5, "22"), (6, "2")):
            corrupt = row.copy()
            corrupt[column] = bad
            with self.assertRaises(ValueError):
                inspect_cg([CG_HEADER, corrupt], outer, 1, full=True)
        self.assertEqual(inspect_cg([CG_HEADER, row, ["partial"]], outer, 1, full=False), counts)
        with self.assertRaisesRegex(ValueError, "extra"):
            inspect_cg([CG_HEADER, row, ["partial"]], outer, 1, full=True)


    def test_accepted_memory_caps_and_high_water_marks(self):
        frame0 = ["0", "22", "30", "21", "32"] # independent Linux RSS counters
        frame1 = ["1", "19", "30", "22", "34"]
        good = [MEMORY_HEADER, frame0, frame1]
        self.assertEqual(inspect_memory(good, 2, full=True, cap_kib=34), (22, 34))
        self.assertEqual(inspect_memory(good + [["partial"]], 2, full=False, cap_kib=34), (22, 34))
        self.assertEqual(inspect_memory(good, 1, full=False, cap_kib=34), (21, 32))
        for altered, message in ((good + [["partial"]], "extra"),
                                 (good[:2], "Missing"),
                                 (good[:2] + [["1", "19", "30", "19", "34"]], "fell"),
                                 (good[:2] + [["1", "19", "35", "22", "34"]], "bounds"),
                                 (good[:2] + [["2", *frame1[1:]]], "out-of-order")):
            with self.subTest(data=altered), self.assertRaisesRegex(ValueError, message):
                inspect_memory(altered, 2, full=True, cap_kib=34)
        with self.assertRaisesRegex(ValueError, "bounds"):
            inspect_memory(good, 2, full=True, cap_kib=33)


    def test_corruption_probe_changes_only_one_finite_digit_without_editing_source(self):
        original = b"header\n" * 400 + b"9.2501e-3\ncrc64 abc\nend\n"
        source, output = io.BytesIO(original), io.BytesIO()
        feed_mutated_checkpoint(source, output)
        self.assertEqual(source.getvalue(), original)
        self.assertEqual(output.getvalue(), original.replace(b"9.2501", b"8.2501"))


if __name__ == "__main__":
    unittest.main()
