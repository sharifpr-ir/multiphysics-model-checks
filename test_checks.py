import csv
import math
import unittest

import numpy as np

import checks as c
import fem1d


class Test(unittest.TestCase):
    def test_every_value_is_reproduced(self):
        for row in c.checks(40):
            with self.subTest(row[2]):
                self.assertLess(c.error_percent(row), 0.1)

    def test_error_falls_with_the_square_of_the_element_size(self):
        coarse, fine = c.checks(16), c.checks(32)
        for a, b in zip(coarse, fine):
            if a[0] in (3, 4, 7, 9, 10, 13):
                order = math.log2(c.error_percent(a) / c.error_percent(b))
                with self.subTest(a[2]):
                    self.assertAlmostEqual(order, 2, delta=0.1)

    def test_nusselt_number_from_the_literature(self):
        self.assertAlmostEqual(c.nusselt_wall_temperature(160), 3.6568, 3)

    def test_plate_centre_is_a_quarter_by_symmetry(self):
        self.assertAlmostEqual(c.square_plate(0.5, 0.5), 0.25, 12)

    def test_heat_balance_of_the_heated_wall(self):
        x = np.linspace(0, 0.1, 11)
        p = dict(k=20.0, f=1e6)
        u = fem1d.steady(x, left=("value", 20), right=("value", 20), **p)
        self.assertAlmostEqual(fem1d.flux_in(x, u, **p), -0.5e5, 6)

    def test_equal_layers_do_not_bend(self):
        self.assertEqual(c.bimetal_curvature(1e11, 1e-5, 2e11, 1e-5, 1e-3, 50), 0)

    def test_csv_is_current(self):
        with open("checks.csv", encoding="utf-8") as f:
            stored = [row[4] for row in csv.reader(f)][1:]
        self.assertEqual(stored, [f"{r[4]:.5g}" for r in c.checks()])


if __name__ == "__main__":
    unittest.main()
