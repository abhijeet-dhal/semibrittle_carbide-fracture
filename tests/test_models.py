import math
import unittest
from src.contact_mechanics import hertz, reduced_modulus
from src.fracture import detect_drops
from src.plasticity import residual_fraction


class TestModels(unittest.TestCase):
    def test_modulus(self):
        self.assertEqual(reduced_modulus(100, 0, 100, 0), 50)

    def test_zero(self):
        self.assertEqual(hertz(0, 1, 1), (0, 0, 0))

    def test_pressure_integral(self):
        force, a, p = hertz(1e-7, 5e-6, 150e9)
        self.assertAlmostEqual(force, 2 * math.pi * a*a * p / 3)

    def test_scaling(self):
        self.assertAlmostEqual(hertz(4, 500, 1)[0] / hertz(1, 500, 1)[0], 8)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            hertz(-1, 1, 1)

    def test_unloading_excluded(self):
        self.assertEqual(list(detect_drops([0, 1, 2, 1], [0, 5, 3, 1], 2)), [(2, 2)])

    def test_deficit(self):
        self.assertAlmostEqual(residual_fraction(9, 10), .1)

    def test_missing_sample(self):
        with self.assertRaises(ValueError):
            list(detect_drops([1, 2], [1, float("nan")], 1))
