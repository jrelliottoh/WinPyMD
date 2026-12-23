import unittest
from winpygromacs.composition import MIXTURES, TEMPERATURES, WEIGHT_FRACTIONS, weight_to_mole, mole_to_weight, molecule_counts


class CompositionTests(unittest.TestCase):
    def test_round_trip(self):
        for a, b in MIXTURES:
            for w in WEIGHT_FRACTIONS:
                self.assertAlmostEqual(mole_to_weight(weight_to_mole(w, a, b), a, b), w)

    def test_count_realized_fraction(self):
        a, b, realized = molecule_counts(0.5, "octanol", "water", 1000)
        self.assertEqual(a + b, 1000)
        self.assertLess(abs(realized - 0.5), 0.02)

    def test_methanol_water_50_weight_percent_counts(self):
        methanol, water, realized = molecule_counts(0.5, "methanol", "water", 3000)
        self.assertEqual((methanol, water), (1080, 1920))
        self.assertLess(abs(realized - 0.5), 0.001)

    def test_state_count(self):
        self.assertEqual(len(MIXTURES) * len(TEMPERATURES) * len(WEIGHT_FRACTIONS), 60)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            weight_to_mole(-0.1, "water", "ethanol")


if __name__ == "__main__":
    unittest.main()
