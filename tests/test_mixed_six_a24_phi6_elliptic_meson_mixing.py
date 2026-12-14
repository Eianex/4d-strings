"""Frozen Hessian of the charge-compatible witness with the two marked sources."""

from sympy import Matrix, diag, ones, simplify, symbols, zeros
from sympy import Rational as R

from test_mixed_six_a24_phi6_elliptic_fi import marked_legs
from test_mixed_six_a24_phi6_elliptic_marked_mesons import add, support_solver
from test_mixed_six_a24_phi6_elliptic_meson_cubic import WITNESS_PAIRING, witness_terms
from test_mixed_six_a24_phi6_elliptic_meson_pairing import pairing_data


def test_a24_witness_ratio_source_is_not_a_gauge_direction():
    entries, _ = pairing_data()
    pairs = tuple(enumerate(WITNESS_PAIRING))
    assert pairs[2:4] == ((2, 2), (3, 1))
    assert (6, 8) not in pairs and (9, 9) not in pairs
    m, n = (entries[p] for p in pairs[2:4])
    assert add(*m) == add(*n)
    _, _, a = (marked_legs()[i] for i in (0, 3, 2))
    powers = support_solver()
    assert powers(a, *m) == powers(a, *n) == (0, 0, 0, 0, 0, 1)


def test_a24_witness_holomorphic_mixing_outside_flat_directions():
    s, t = symbols("s t")
    terms = witness_terms(s, t)

    def v(term):
        return Matrix([term.count(i) for i in range(10)])

    V = Matrix.hstack(*(v(term) for term in terms if term != (0, 2, 6)))
    a = Matrix([0, 1, R(1, 2), 1, 1, 1, -R(2, 3)])
    assert V.rank() == 7
    assert V*a == ones(10, 1)

    d = 23*s/6 - t
    e = -17*s/12 + t/2
    D = diag(0, s, e, s, s, s, -2*s/3)
    D[0, 2] = D[2, 0] = d
    L = D+a*a.T
    H = sum((value*v(term)*v(term).T for term, value in terms.items()), zeros(10))
    H += ones(10, 10)
    assert (H-V*L*V.T).applyfunc(simplify) == zeros(10)

    j, k, ell = symbols("j k ell")
    z = Matrix([j, k, -j, -j, j, ell, 0, -ell, -k, 0])
    assert V.T*z == zeros(7, 1)
    assert simplify(L.det() - R(2, 3)*d**2*s**5*(1+10/(3*s))) == 0

    u = Matrix([1, -1, 0, 0, 0, 0, 0])
    b = v((2,))-v((3,))
    assert V*u == b and (b.T*z)[0] == 0
    response = -e/d**2 + 1/s - (1/(2*d)-1/s)**2/(1+10/(3*s))
    assert simplify((u.T*L.inv()*u)[0]-response) == 0
    assert response.subs({s: 1, t: -2}) == R(13984, 15925)
