"""Reproduce the exact lattice test on the pinned Opus model (see note).

PYTHONPATH=src local/.venv/bin/python agents/dot/check-mixed-six-translations.py local/opus-six
"""

from pathlib import Path
from sys import argv

from sympy import eye, zeros

import strings4d
from strings4d.mixed_six_translations import (
    moved_quotient,
    order_three_characters,
    rank_mod_three,
    translation_commutator,
)


def main():
    if len(argv) != 2:
        raise SystemExit("Pass the peer src directory containing strings4d/")
    strings4d.__path__.append(str(Path(argv[1]).resolve() / "strings4d"))
    from strings4d.leech_plane import nsv_degeneracy
    from strings4d.z6ii_chirality import model

    m = model(1728)
    gram = m.gram
    g = m.action_in_basis()
    assert gram.det() == 1 and g * gram * g.T == gram
    assert g**6 == eye(28)
    assert all(gram[i,i] % 2 == 0 for i in range(28))

    quotients = tuple(moved_quotient(g**k) for k in (1,2,3))
    assert quotients == ((3,3),(3,3),(2,2))
    assert tuple(nsv_degeneracy(m,k) for k in (1,2,3)) == (9,9,4)
    rows = order_three_characters(g)
    assert rows.shape == (8,28)
    one, two, three = (translation_commutator(g, gram, k, rows) for k in (1,2,3))
    assert rank_mod_three(one) == rank_mod_three(two) == 2
    assert all(one[i,i] == 0 for i in range(one.rows))
    assert (one + one.T).applyfunc(lambda x:x%3) == zeros(8)
    assert (one + two).applyfunc(lambda x:x%3) == three == zeros(8)

    # Bases of the modular nullspace may vary with SymPy; a pair is derived.
    i, j = next((i,j) for i in range(8) for j in range(8) if one[i,j] == 1)
    assert (one[i,j], two[i,j], three[i,j]) == (1,2,0)
    print("Finite quotients:", quotients)
    print("Common order-3 character rows / alternating rank:", rows.rows, rank_mod_three(one))
    print("Pair of character numerators (denominator 3):", rows.row(i), rows.row(j))
    print("Commutator exponents (in thirds):", (one[i,j], two[i,j], three[i,j]))


if __name__ == "__main__":
    main()
