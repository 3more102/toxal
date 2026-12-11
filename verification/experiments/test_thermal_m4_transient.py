"""Checks for the independent transient slab and benchmark admission gates."""
import math
import unittest

from run_thermal_m4_transient import (
    C, ENERGY_SCALE, HORIZON, L, Q, STEPS, T0, TEMP_SCALE, VOLUME,
    exact_heat, exact_temperature, parse_summary, validate_summary,
)


class ManufacturedTransientSlab(unittest.TestCase):
    def test_initial_boundaries_and_steady_solution(self):
        self.assertEqual(exact_heat(0.),C*VOLUME*T0)
        self.assertEqual(exact_temperature(L/3,0.),T0)
        self.assertEqual(exact_temperature(0.,HORIZON),T0)
        self.assertEqual(exact_temperature(L,HORIZON),T0)
        self.assertAlmostEqual(exact_temperature(L/2,10.),T0+TEMP_SCALE,places=10)
        self.assertAlmostEqual(exact_heat(10.),C*VOLUME*(T0+2*TEMP_SCALE/3),places=10)
        self.assertAlmostEqual(exact_temperature(L/3,HORIZON),
                               exact_temperature(2*L/3,HORIZON),places=10)

    def test_space_integral_agrees_with_analytical_heat(self):
        for t in (HORIZON/STEPS,HORIZON):
            count=4000
            midpoint=math.fsum(exact_temperature(L*(i+.5)/count,t) for i in range(count))/count
            self.assertAlmostEqual(C*VOLUME*midpoint,exact_heat(t),places=5)
            self.assertLess(exact_heat(t)-exact_heat(0.),Q*VOLUME*t)

    def test_summary_validates_physics_not_only_closure(self):
        heat=exact_heat(HORIZON)
        outward=heat-exact_heat(0.)-ENERGY_SCALE
        lines=[
            f"steps {STEPS} final_time {HORIZON} min_temperature {T0} max_temperature {exact_temperature(L/2,HORIZON)}",
            "max_abs_energy_balance_residual 0",
            f"thermal_summary nodes 729 tetrahedra 3072 iterations 1 heat_content_j {heat} "
            f"source_j {ENERGY_SCALE} neumann_j 0 robin_j 0 dirichlet_j {outward}",
            "phase_timing import_s 0.1 binding_s 0.01 transient_s 0.1 output_s 0.1",
        ]
        row=parse_summary(lines)
        self.assertEqual(validate_summary(row,8,1.)["import_s"],.1)
        wrong=dict(row,source_j=str(ENERGY_SCALE+10.),dirichlet_j=str(outward-10.))
        with self.assertRaisesRegex(ValueError,"constant source"):
            validate_summary(wrong,8,1.)
        with self.assertRaisesRegex(ValueError,"missing or duplicate"):
            parse_summary(lines+[lines[2]])


if __name__=="__main__":
    unittest.main()
