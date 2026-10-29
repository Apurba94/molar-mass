import io
import unittest
from contextlib import redirect_stdout

from molar_mass.cli import main
from molar_mass.core import composition, hill_formula, molar_mass, parse_formula


class FormulaTests(unittest.TestCase):
    def test_known_molar_masses(self):
        cases = {"H2O": 18.015, "NaCl": 58.44, "C6H12O6": 180.156, "Ca(OH)2": 74.092, "CuSO4·5H2O": 249.68,
                 "K4[Fe(CN)6]": 368.35, "(NH4)2SO4": 132.13, "Tris": None}
        for f, mm in cases.items():
            if mm is None:
                with self.assertRaises(ValueError):
                    molar_mass(f)
                continue
            self.assertAlmostEqual(molar_mass(f), mm, delta=0.02, msg=f)

    def test_hydrate_notations_equal(self):
        self.assertAlmostEqual(molar_mass("CuSO4.5H2O"), molar_mass("CuSO4*5H2O"))
        self.assertEqual(parse_formula("MgCl2.6H2O")["O"], 6)

    def test_nested_brackets_and_charges(self):
        self.assertEqual(parse_formula("[Fe(CN)6]3-"), {"Fe": 1, "C": 6, "N": 6})
        self.assertEqual(parse_formula("NH4+"), {"N": 1, "H": 4})
        self.assertEqual(parse_formula("Mg3(PO4)2"), {"Mg": 3, "P": 2, "O": 8})

    def test_errors(self):
        for bad in ("Xy2", "Ca(OH", "Ca)OH(", "H2O]", "", "2"):
            with self.assertRaises(ValueError, msg=bad):
                parse_formula(bad)

    def test_composition_hill(self):
        comp = composition("C2H6O")
        self.assertEqual([e for e, _, _ in comp], ["C", "H", "O"])
        self.assertAlmostEqual(sum(p for _, _, p in comp), 100.0)
        self.assertAlmostEqual(comp[0][2], 52.14, places=1)
        self.assertEqual(hill_formula("CH3COOH"), "C2H4O2")
        self.assertEqual(hill_formula("H2SO4"), "H2O4S")

    def test_cli(self):
        with redirect_stdout(io.StringIO()) as buf:
            code = main(["NaCl", "Qq", "--grams-for", "0.15,0.5"])
        self.assertEqual(code, 1)
        self.assertIn("-> 4.383 g for 0.15 M in 0.5 L", buf.getvalue())
        self.assertIn("unknown element 'Qq'", buf.getvalue())


if __name__ == "__main__":
    unittest.main()
