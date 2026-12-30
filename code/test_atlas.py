"""Unit tests for deterministic interpretation rules, not clinical validation."""
import unittest
from analyze_atlas import clean, consequence_label, geo_flags


class ParsingTests(unittest.TestCase):
    def test_whitespace(self):
        self.assertEqual(clean("  c.1A>G \n "), "c.1A>G")

    def test_hotspot_priority(self):
        self.assertEqual(consequence_label("Missense (hotspot)"),
                         "Regional / hotspot annotation")

    def test_splice_priority(self):
        self.assertEqual(consequence_label("Missense or splice-altering"),
                         "Splice / intronic annotation")

    def test_structural_priority(self):
        self.assertEqual(consequence_label("Alu insertion / Frameshift"),
                         "Structural / mobile-element annotation")

    def test_french_canadian_not_europe(self):
        self.assertFalse(geo_flags("French Canadian")["Europe"])
        self.assertTrue(geo_flags("French Canadian")[
            "North/Central America and Caribbean"])

    def test_negated_europe(self):
        self.assertFalse(geo_flags(
            "Singaporean Chinese; no European admixture detected")["Europe"])

    def test_in_is_not_indiana(self):
        self.assertFalse(geo_flags("European; first reported in Norwegian family")[
            "North/Central America and Caribbean"])
        self.assertTrue(geo_flags("Amish (IN)")[
            "North/Central America and Caribbean"])

    def test_population_label_not_location(self):
        self.assertFalse(any(geo_flags("Ashkenazi Jewish").values()))

    def test_nonexclusive(self):
        flags = geo_flags("Finnish; Australian")
        self.assertTrue(flags["Europe"] and flags["Oceania / Pacific"])

    def test_hispanic_not_spanish_location(self):
        self.assertFalse(geo_flags("Hispanic, Mexican ancestry")["Europe"])
        self.assertFalse(geo_flags(
            "Hispanic; southwestern United States, Texas/California")["Europe"])
        self.assertTrue(geo_flags("British (English); Hispanic")["Europe"])

    def test_san_luis_not_san_population(self):
        self.assertFalse(geo_flags("Central Mexican (San Luis Potosí)")[
            "Sub-Saharan Africa / African diaspora"])
        self.assertTrue(geo_flags("Khomani San; Nama; Western Eurasian ancestry")[
            "Sub-Saharan Africa / African diaspora"])


if __name__ == "__main__":
    unittest.main()
