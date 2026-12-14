"""Exact finite checks for notes/niemeier-a8.md."""

from collections import Counter

import sympy as sp

from strings4d.niemeier_a8 import frame_actions, glue_code, glue_symmetries, root_basis


def test_glue_and_component_automorphisms():
    code = glue_code()
    assert len(code) == 27
    assert 9**3 == len(code)**2
    # The shortest representative of label a has squared length a(9-a)/9.
    norms = [sum(a * (9 - a) for a in word) for word in code if any(word)]
    assert min(norms) == 36 and all(n % 18 == 0 for n in norms)
    symmetries = list(glue_symmetries())
    assert len(symmetries) == 12
    assert all(len(set(signs)) == 1 for _, signs in symmetries)


def test_all_frame_actions_and_standard_lifts():
    actions = list(frame_actions())
    counts = Counter(tuple(c.length for c in a.cycles) for a in actions)
    assert counts == {(1, 1, 1): 5, (1, 2): 1}
    assert all(a.sign == 1 for a in actions)
    basis = root_basis()
    gram = basis * basis.T
    dual = basis.T * gram.inv()
    x = sp.Symbol("x")
    target = sp.prod((x**d - 1)**2 for d in (1, 2, 3, 6)).expand()
    for action in actions:
        p = sp.eye(27)[list(action.coordinate_permutation()), :] * action.sign
        w = basis * p * dual
        assert w.charpoly(x).as_expr() == target
        assert w**6 == sp.eye(24) and w * gram * w.T == gram
        odd = any(q % 2 for q in (basis * p**3 * basis.T).diagonal())
        assert odd == (action.odd_root() is not None) == (len(action.cycles) == 3)
    swap = next(a for a in actions if len(a.cycles) == 2)
    assert all(c.returns == (1, 1, 1, 3, 3) for c in swap.cycles)
