"""Tests for GoodWords.WordsAlgebra.

Run either with pytest (``python -m pytest tests/``) or directly
(``python tests/test_WordsAlgebra.py``).  Requires sympy.
"""

import sys
import pathlib

# Make the package importable without installation.
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from GoodWords import Word, Sentence, qAlg  # noqa: E402


# ---------- Word ----------

def test_word_multiplication():
    assert Word((1, 2)) * Word((3,)) == Word((1, 2, 3))
    assert Word((1,)) * Word(()) == Word((1,))


def test_word_slicing():
    assert Word((1, 2, 3))[1:] == Word((2, 3))
    assert Word((1, 2, 3))[0] == 1


def test_word_string():
    assert str(Word((1, 2))) == "w(1, 2)"
    assert Word((1, 2)).vstr() == "v_{1}v_{2}"


# ---------- Lyndon factorization ----------

def test_lyndon_single_factor():
    # (1,1,2) is itself a Lyndon word.
    assert Word((1, 1, 2)).Lyndon_factorization() == [Word((1, 1, 2))]


def test_lyndon_split():
    # Standard Duval example: (2,1,1) -> (2)(1)(1).
    assert Word((2, 1, 1)).Lyndon_factorization() == [
        Word((2,)),
        Word((1,)),
        Word((1,)),
    ]


def test_lyndon_concatenation_is_preserving():
    # The concatenation of the factors equals the original word.
    w = Word((1, 2, 1, 1, 2, 3))
    factors = w.Lyndon_factorization()
    rebuilt = Word(())
    for f in factors:
        rebuilt = rebuilt * f
    assert rebuilt == w


# ---------- Sentence ----------

def test_sentence_addition():
    s = Sentence({Word((1,)): 1}) + Sentence({Word((1,)): 2})
    assert s.value[Word((1,))] == 3


def test_sentence_scalar_multiplication():
    s = 2 * Sentence({Word((1,)): 1})
    assert s.value[Word((1,))] == 2


def test_sentence_word_multiplication():
    s = Sentence({Word((1,)): 1}) * Word((2,))
    assert s.value[Word((1, 2))] == 1


# ---------- qAlg ----------

def test_cartan_matrix_a2():
    A = qAlg(LieType="A2")
    assert A.rank == 2
    assert A.CartanMatrix == [[2, -1], [-1, 2]]


def test_cartan_matrix_g2():
    G = qAlg(LieType="G2")
    assert G.CartanMatrix == [[2, -3], [-1, 2]]


def test_serre_relations_built():
    A = qAlg(LieType="A3")
    assert len(A.relations) > 0
    # (i, i, j)-type word for i=1, j=2 with a_ij = -1 must appear.
    assert Word((1, 1, 2)) in A.relations


def test_change_reduces_expression():
    A = qAlg(LieType="A2")
    result = A.change("w(1, <1, 1, 2>, 2)")
    assert isinstance(result, Sentence)


if __name__ == "__main__":
    import traceback

    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    failed = 0
    for t in tests:
        try:
            t()
            print("PASS  %s" % t.__name__)
        except Exception:
            failed += 1
            print("FAIL  %s" % t.__name__)
            traceback.print_exc()
    print("%d/%d tests passed" % (len(tests) - failed, len(tests)))
    sys.exit(1 if failed else 0)
