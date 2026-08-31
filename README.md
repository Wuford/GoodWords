# GoodWords

Symbolic computation toolkit for the **split i-quantum group**
 of a complex simple Lie algebra — a research tool developed to help
with "good words" problems in Lie theory. 
It can also work for quantized enveloping algebras if you change 
the Serre relations function in WordsAlgebra with all RightSide set to empty.

## What it does

Given a complex simple Lie type (A–G), the package

- builds the **Cartan matrix** automatically from the Lie type string
  (including the long/short root cases of B, C, F, G and the exceptional
  types E6–E8),
- generates the **Serre relations** of the corresponding split i-quantum group 
  with parameters $\xi_i = q_i^{-1}$,
- reduces arbitrary word expressions against those relations with sympy
  symbolic simplification,
- provides `Word` / `Sentence` arithmetic and **Lyndon factorization**
  as building blocks,
- ships an optional **tkinter GUI calculator** for interactive use.

## Install

```bash
pip install -e .          # from the repository root
pip install -e ".[dev]"   # with pytest, for running the tests
```

Requires Python >= 3.9 and [sympy](https://www.sympy.org/).

## Quick example

```python
from GoodWords import qAlg

# Split i-quantum group of type A2.
A = qAlg(LieType="A2")

# Reduce the word expression w(1, <1,1,2>, 2) using the Serre relations:
# the <...> term is replaced by the right-hand side of the relation
# for the word (1,1,2).
print(A.change("w(1, <1,1,2>, 2)"))
```

You can also pass a Cartan matrix directly:

```python
from GoodWords import qAlg
A = qAlg(CartanMatrix=[[2, -1], [-1, 2]])
```

### GUI calculator

```bash
python -m GoodWords.CalculatorApp
```

Enter a Lie type (e.g. `A3`) or a Cartan matrix (e.g. `[[2,-1],[-1,2]]`),
type an expression such as `w(1, <1,1,2>, 2)` and press *Change* to reduce it.

## Project layout

```
GoodWords/
├── pyproject.toml
├── README.md
├── src/
│   └── GoodWords/
│       ├── __init__.py        # package entry (no GUI dependency)
│       ├── WordsAlgebra.py    # core: words, sentences, Serre relations
│       └── CalculatorApp.py   # optional tkinter GUI calculator
└── tests/
    └── test_WordsAlgebra.py
```

## Tests

```bash
python -m pytest tests/
# or, without pytest:
python tests/test_WordsAlgebra.py
```

## Notes

- `Word((1, 2))` denotes the word `12` over root indices; the empty word is
  `Word(())`.
- `Sentence` is a formal linear combination of words with sympy coefficients;
  `w(...)` in the input syntax denotes a word, and `<...>` marks a subword to
  be replaced by the corresponding Serre relation.
