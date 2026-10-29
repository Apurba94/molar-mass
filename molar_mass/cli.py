"""Command-line interface for molar-mass."""
import argparse

from .core import composition, hill_formula, molar_mass


def main(argv=None):
    ap = argparse.ArgumentParser(prog="molar-mass", description="Molar mass from chemical formulas.")
    ap.add_argument("formulas", nargs="+", help="e.g. H2O 'CuSO4.5H2O' 'Ca(OH)2' '[Fe(CN)6]3-'")
    ap.add_argument("-c", "--composition", action="store_true", help="show elemental mass percentages")
    ap.add_argument("--grams-for", metavar="MOLARITY_L", help="e.g. '0.1,0.5' = grams for 0.1 M in 0.5 L")
    args = ap.parse_args(argv)
    bad = 0
    for f in args.formulas:
        try:
            mm = molar_mass(f)
        except ValueError as exc:
            print("%s: error: %s" % (f, exc))
            bad += 1
            continue
        line = "%-22s %10.3f g/mol   (Hill: %s)" % (f, mm, hill_formula(f))
        if args.grams_for:
            m, v = (float(x) for x in args.grams_for.split(","))
            line += "   -> %.4g g for %g M in %g L" % (mm * m * v, m, v)
        print(line)
        if args.composition:
            for el, n, pct in composition(f):
                print("    %-3s x%-6g %6.2f %%" % (el, n, pct))
    return 1 if bad else 0
