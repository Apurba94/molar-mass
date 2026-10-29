"""Formula parser supporting nested (), [] and {}, hydrates (CuSO4.5H2O / CuSO4·5H2O / CuSO4*5H2O),
isotope-free standard atomic weights (IUPAC conventional values) and charges like [Fe(CN)6]3-."""
import re
from collections import Counter

ATOMIC_MASS = {
    "H": 1.008, "He": 4.0026, "Li": 6.94, "Be": 9.0122, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999,
    "F": 18.998, "Ne": 20.180, "Na": 22.990, "Mg": 24.305, "Al": 26.982, "Si": 28.085, "P": 30.974, "S": 32.06,
    "Cl": 35.45, "Ar": 39.948, "K": 39.098, "Ca": 40.078, "Sc": 44.956, "Ti": 47.867, "V": 50.942, "Cr": 51.996,
    "Mn": 54.938, "Fe": 55.845, "Co": 58.933, "Ni": 58.693, "Cu": 63.546, "Zn": 65.38, "Ga": 69.723, "Ge": 72.630,
    "As": 74.922, "Se": 78.971, "Br": 79.904, "Kr": 83.798, "Rb": 85.468, "Sr": 87.62, "Y": 88.906, "Zr": 91.224,
    "Nb": 92.906, "Mo": 95.95, "Tc": 98.0, "Ru": 101.07, "Rh": 102.91, "Pd": 106.42, "Ag": 107.87, "Cd": 112.41,
    "In": 114.82, "Sn": 118.71, "Sb": 121.76, "Te": 127.60, "I": 126.90, "Xe": 131.29, "Cs": 132.91, "Ba": 137.33,
    "La": 138.91, "Ce": 140.12, "Pr": 140.91, "Nd": 144.24, "Pm": 145.0, "Sm": 150.36, "Eu": 151.96, "Gd": 157.25,
    "Tb": 158.93, "Dy": 162.50, "Ho": 164.93, "Er": 167.26, "Tm": 168.93, "Yb": 173.05, "Lu": 174.97, "Hf": 178.49,
    "Ta": 180.95, "W": 183.84, "Re": 186.21, "Os": 190.23, "Ir": 192.22, "Pt": 195.08, "Au": 196.97, "Hg": 200.59,
    "Tl": 204.38, "Pb": 207.2, "Bi": 208.98, "Po": 209.0, "At": 210.0, "Rn": 222.0, "Fr": 223.0, "Ra": 226.0,
    "Ac": 227.0, "Th": 232.04, "Pa": 231.04, "U": 238.03, "Np": 237.0, "Pu": 244.0, "Am": 243.0, "Cm": 247.0,
    "D": 2.014,
}
_TOKEN = re.compile(r"([A-Z][a-z]?)|(\d+(?:\.\d+)?)|([(\[{])|([)\]}])|(\s+)")
_PAIRS = {"(": ")", "[": "]", "{": "}"}


def _parse(s):
    stack = [Counter()]
    opens = []
    pos = 0
    while pos < len(s):
        m = _TOKEN.match(s, pos)
        if not m:
            raise ValueError("unexpected character %r at position %d in %r" % (s[pos], pos, s))
        el, num, op, cl, ws = m.groups()
        pos = m.end()
        if ws:
            continue
        if el:
            if el not in ATOMIC_MASS:
                raise ValueError("unknown element %r" % el)
            n = 1
            m2 = re.compile(r"\d+(?:\.\d+)?").match(s, pos)
            if m2:
                n = float(m2.group(0))
                pos = m2.end()
            stack[-1][el] += n
        elif op:
            stack.append(Counter())
            opens.append(op)
        elif cl:
            if not opens or _PAIRS[opens.pop()] != cl:
                raise ValueError("mismatched brackets in %r" % s)
            group = stack.pop()
            n = 1
            m2 = re.compile(r"\d+(?:\.\d+)?").match(s, pos)
            if m2:
                n = float(m2.group(0))
                pos = m2.end()
            for k, v in group.items():
                stack[-1][k] += v * n
        elif num:
            raise ValueError("unexpected number in %r" % s)
    if opens:
        raise ValueError("unclosed bracket in %r" % s)
    return stack[0]


def parse_formula(formula):
    """Return a Counter of element -> count. Charges (e.g. 'SO4 2-', '[Fe(CN)6]3-', 'NH4+') are ignored."""
    f = formula.strip().replace("·", ".").replace("*", ".").replace("∙", ".")
    # charges: after a space ('SO4 2-'), a caret ('SO4^2-'), a closing bracket ('[Fe(CN)6]3-') or bare ('NH4+')
    f = re.sub(r"(?:\s+\d*[+-]+|(?<=[\])}])\d*[+-]+|\^\d*[+-]+|[+-]+)$", "", f)
    total = Counter()
    for part in f.split("."):
        part = part.strip()
        if not part:
            continue
        m = re.match(r"^(\d+(?:\.\d+)?)\s*(.*)$", part)
        mult, body = (float(m.group(1)), m.group(2)) if m else (1.0, part)
        for k, v in _parse(body).items():
            total[k] += v * mult
    if not total:
        raise ValueError("empty formula")
    return total


def molar_mass(formula):
    return sum(ATOMIC_MASS[el] * n for el, n in parse_formula(formula).items())


def composition(formula):
    """Mass percent of each element, ordered C, H, then alphabetical (Hill order)."""
    counts = parse_formula(formula)
    mm = molar_mass(formula)
    order = (["C", "H"] if "C" in counts else []) + sorted(e for e in counts if not ("C" in counts and e in ("C", "H")))
    return [(e, counts[e], 100.0 * ATOMIC_MASS[e] * counts[e] / mm) for e in order]


def hill_formula(formula):
    out = []
    for e, n, _ in composition(formula):
        out.append(e + ("" if n == 1 else ("%g" % n)))
    return "".join(out)
