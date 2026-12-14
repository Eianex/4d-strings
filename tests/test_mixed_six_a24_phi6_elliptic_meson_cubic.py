"""Charge-compatible degree-three witness for the single-ADS equations."""

from sympy import Matrix, Rational, simplify, symbols, zeros

from test_mixed_six_a24_phi6_elliptic_discrete_fi import AX
from test_mixed_six_a24_phi6_elliptic_fi import D6, SUPPORT, vsum
from test_mixed_six_a24_phi6_elliptic_marked_mesons import (
    add,
    right_h_weights,
    support_solver,
)
from test_mixed_six_a24_phi6_elliptic_meson_pairing import pairing_data

WITNESS_PAIRING = (0, 9, 2, 1, 8, 7, 3, 6, 4, 5)


def witness_terms(s, t):
    return {
        (0, 2): -23*s/3 + 2*t,
        (0, 3): s,
        (6, 6): -10*s/3 + t,
        (0, 2, 6): 23*s/3 - 2*t,
        (1, 8, 9): s,
        (2, 4, 9): s,
        (5, 7, 9): s,
        (9, 9, 9): -2*s/3,
    }


def test_a24_cubic_meson_witness_and_singlet_equations():
    entries, _ = pairing_data()
    powers, picture = support_solver(), right_h_weights()
    paired = [entries[i, j] for i, j in enumerate(WITNESS_PAIRING)]
    _, det_charge = add(*(f for cell in paired for f in cell))
    assert Matrix(det_charge) == AX
    assert Matrix(vsum(D6, SUPPORT)) == -AX / 4

    s, t = symbols("s t")
    terms = witness_terms(s, t)

    dressings = []
    for term in terms:
        fields = tuple(f for i in term for f in paired[i])
        d = powers(*fields)
        assert d is not None
        h = picture(*fields, d=d)
        assert all(x.denominator == 1 for x in h)
        assert sum(map(abs, h)) <= len(fields) + sum(d) - 3
        dressings.append(d)

    weights = Matrix(list(terms.values()))
    incidence = Matrix(10, len(terms), lambda i, j: tuple(terms)[j].count(i))
    assert incidence*weights == Matrix([s]*10)
    assert simplify(sum(weights)) == t
    singlet = Matrix(dressings).T * weights
    numeric_d = Matrix([Rational(x) for x in D6])
    assert (singlet-4*s*numeric_d).applyfunc(simplify) == zeros(6, 1)

    alpha, kappa = symbols("alpha kappa", positive=True)
    x = symbols("x", nonnegative=True)
    # Ten flavors in the unintegrated chart, so p=1 and lambda=alpha.
    expected = {s: 1 + x*alpha/kappa, t: -1 - alpha/kappa}
    total = 1 + t
    fi_norms = 4*numeric_d*(x + kappa/alpha)
    assert simplify(-alpha - kappa*total.subs(expected)) == 0
    assert simplify((s - 1 + x*total).subs(expected)) == 0
    assert (singlet+fi_norms*total).subs(expected).applyfunc(simplify) == zeros(6, 1)
