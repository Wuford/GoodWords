"""GoodWords: symbolic computation toolkit for quantized enveloping algebras.

This package helps address "good words" problems in the quantized enveloping
algebra ``U_q(g)`` of a complex simple Lie algebra.  It provides

- word / sentence arithmetic (formal linear combinations of words),
- Lyndon factorization,
- q-integers and q-binomial coefficients,
- automatic construction of the Cartan matrix for every complex simple
  Lie type (A--G),
- generation of the Serre relations and reduction of word expressions
  against them, using sympy for symbolic simplification.

The optional GUI calculator lives in :mod:`GoodWords.CalculatorApp`
(run ``python -m GoodWords.CalculatorApp``).
"""

from .WordsAlgebra import Word, Sentence, qAlg

__version__ = "0.1.1"
__all__ = ["Word", "Sentence", "qAlg"]
