# molar-mass

**Molar masses and elemental composition from chemical formulas, including nested brackets,
hydrates and complex ions: `CuSO4·5H2O`, `K4[Fe(CN)6]`, `(NH4)2SO4`, and grams needed for a solution.**

Part of the *Research Automation Toolkit*: 100 open tools for daily research work.

## Why

Looking up formula weights (and remembering that the bottle is the pentahydrate) is a daily bench
task, and a wrong molar mass propagates into every concentration. A scriptable calculator is also handy
inside analysis code that converts between mass and molar units.

## Features

- Parser for elements, counts, nested `()`, `[]`, `{}` groups, hydrates with `.`, `·` or `*`, leading
  multipliers (`2H2O`), and trailing charges (`SO4 2-`, `NH4+`, `[Fe(CN)6]3-`)
- IUPAC conventional standard atomic weights for elements H to Cm (and D)
- Elemental mass percentages and Hill-order formulas
- `--grams-for 0.15,0.5`: grams to weigh for 0.15 M in 0.5 L
- Clear errors for unknown elements and unbalanced brackets

## Usage

```bash
pip install .
molar-mass H2O "CuSO4.5H2O" "K4[Fe(CN)6]"
molar-mass C8H10N4O2 -c
molar-mass NaCl --grams-for 0.15,0.5
```

## Testing

```bash
python -m unittest discover -s tests -t .
```

## License

MIT (c) JANIN A APURBA
