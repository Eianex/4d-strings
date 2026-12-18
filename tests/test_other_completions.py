"""R085 and R088. Continues astra's #130 while astra is offline (owner, 2026-12-15).

R085: is the R083 reading (only the untwisted part of the R067/R080 index is physical)
independent of the left completion? Three completions of the same left E6:
  * element IV of N(E6^4) (R083), element V of N(E6^4) (other hidden twist, same 6A
    frame shape), and
  * a left-untwisted completion: the same glued lattice with g = 1 on the left (a pure
    shift there) and the Z6-II rotation theta on the right only.
R088: the physical chiral content of the completed 000123 model, read in irreducible
representations of SU(3) x SU(2) x SU(2) x U(1)^2.
"""

from collections import Counter
from fractions import Fraction

import pytest
import sympy as sp

from strings4d.niemeier_e6 import (
    GluedModelE6,
    a2_2_plane_in_component,
    element,
    massless_untwisted_roots,
)
from strings4d.z6ii_anomaly import twisted_net, untwisted_net
from strings4d.z6ii_chirality import LEFT_VACUUM, invariant_basis, left_vacuum
from strings4d.z6ii_g3 import Factor
from test_left_completion import CHARGES, PERM, complete_index, diagnostic
from test_orbit_index import laurent
from test_orbit_twist import G, invariant_simple_roots

ORDER_THREE, ORDER_SIX = (0, 0, 0, 2, 4, 0), (0, 0, 0, 1, 2, 3)
# Positive roots of A1 (s) + A1 (t) + A2 (a, b) in Dynkin labels (s, t, a, b).
POSITIVE = [(2, 0, 0, 0), (0, 2, 0, 0), (0, 0, 2, -1), (0, 0, -1, 2), (0, 0, 1, 1)]


def rows_for(rep):
    simple, _ = invariant_simple_roots(rep)
    if rep == ORDER_THREE:
        return sp.Matrix(simple[[0, 5, 1, 2, 3, 4]])
    return sp.Matrix(simple).col_join(CHARGES)


def glued(name):
    """The 6A completion (IV or V; F = the A2(2) fixed in copy 0) or, for name None, the
    left-untwisted one (g = 1 on the left, F = the plane of element IV)."""
    ku, kw = a2_2_plane_in_component(element(name or "IV"), 0)
    g = sp.eye(24) if name is None else element(name)
    m = GluedModelE6(ku, kw, g)
    b1, g1 = invariant_basis(m, 1)
    return m, b1, g1, massless_untwisted_roots(m)


def consistent(m):
    gram = m.gram
    return (abs(gram.det()) == 1 and all(gram[i, i] % 2 == 0 for i in range(gram.rows))
            and m.g_cubed_even() and all(m.spin_quantised(k) for k in (1, 2, 3)))


def det_prime(m, k):
    """det'(1 - g^k) over the moving directions of Gamma (x) R."""
    x = sp.Symbol("x")
    p = sp.Poly(m.action(k).charpoly(x).as_expr(), x)
    while p.eval(1) == 0:
        p = p.quo(sp.Poly(x-1, x))
    return abs(p.eval(1))


def decompose(labels):
    """Virtual character {(s, t, a, b, q3, q5): n} -> irreducibles {(highest weight, q): n}
    by multiplying with the Weyl denominator (Weyl character formula)."""
    cur = Counter(labels)
    for root in POSITIVE:
        nxt = Counter(cur)
        for key, n in cur.items():
            nxt[tuple(key[i]-root[i] for i in range(4))+tuple(key[4:])] -= n
        cur = nxt
    return {tuple(c for c in key[:4])+tuple(key[4:]): n for key, n in cur.items()
            if n and all(c >= 0 for c in key[:4])}


def irrep(key):
    a2 = {(0, 0): "1", (1, 0): "3", (0, 1): "3b"}[key[2:4]]
    return (a2, key[0]+1, key[1]+1, key[4], key[5])


def chiral_content(sectors):
    total = Counter()
    for lab in sectors.values():
        total.update(lab)
    return Counter({irrep(k): n for k, n in decompose(total).items()})


def doublet_quarks(content, which):
    """Net number of (3, 2) minus (3b, 2) under SU(3) x SU(2)_which, counted with the other
    SU(2) multiplicity (antisymmetrised index: R(q) and its conjugate R*(-q) both listed)."""
    net = 0
    for (a2, ds, dt, _, _), n in content.items():
        d, other = (ds, dt) if which == "s" else (dt, ds)
        if d == 2 and a2 in ("3", "3b"):
            net += (1 if a2 == "3" else -1)*n*other
    return net//2


def untwisted_left_index(model, rep):
    """complete_index for the left-untwisted completion: left lattice Gamma^g = Gamma_L
    (rank 22) unrotated, so the left factor is theta(Gamma_L + k h) / eta^22."""
    m, b1, g1, roots = model

    class Shell(Factor):
        def _vectors(self, xs, bound):          # massless left needs p^2 <= 2 here
            return super()._vectors(xs, min(bound, 2.0001))

    def left(_, a):
        return Shell(g1, {tuple([0]*g1.rows): 1}, [Fraction(int(t), 6) for t in a],
                     {1: g1.rows}, charge_matrix=g1)

    target = sp.zeros(1, 30)
    target[0, 6:12] = sp.Matrix([rep])*PERM.T
    a = target*m.form*b1.T*g1.inv()
    assert a*b1 == target and all(v.is_integer for v in a)
    a = tuple(int(v) for v in a)
    assert (sp.Matrix([a])*g1*sp.Matrix([a]).T)[0] % 12 == 0
    tw = twisted_net(m, a, left)
    sectors = {0: untwisted_net(m, a, roots), 1: tw[1], 2: tw[2], 3: tw[3]}
    rows, gi = rows_for(rep), g1.inv()
    out, norms = {}, {}
    for k, src in sectors.items():
        lab, norms[k] = Counter(), set()
        for q, n in src.items():
            if abs(n) < 1e-9:
                continue
            for sign in (1, -1):
                lam = (sp.Matrix([[sign*v for v in q]])*gi*b1)[0, 6:12]*PERM
                lab[tuple(lam*G*rows.T)] += sign*sp.Rational(round(2*n), 2)
                norms[k].add((lam*G*lam.T)[0])
        out[k] = {key: n for key, n in lab.items() if n}
    return out, norms


@pytest.fixture(scope="module")
def models():
    return {name: glued(name) for name in ("IV", "V", None)}


def test_element_v_gives_the_same_visible_index(models):
    """R085 (a): element V = (4A1, 1, Phi3 Phi6^2, 3A2) hides a different twist behind the
    same left E6, and its visible completed index equals that of IV weight by weight."""
    for name in ("IV", "V"):
        assert consistent(models[name][0])
    for rep in (ORDER_THREE, ORDER_SIX):
        rows = rows_for(rep)
        iv, norms_iv, _ = complete_index(models["IV"], rep, rows)
        v, norms_v, forms = complete_index(models["V"], rep, rows)
        assert iv == v and norms_iv == norms_v
        assert forms["GS"] == 0
        assert max(n for k in (1, 2, 3) for n in norms_v[k] | {0}) <= 1


def test_twisted_visible_norm_depends_only_on_the_left_frame_shape():
    """R085 (b): a massless twisted state has visible p^2 <= -2 E_L(k), and E_L(k) depends
    only on the frame shape of g on the 24 left bosons. Every 6A completion (any Niemeier
    lattice, any hidden twist) gives 1/3, 2/3, 1 < 2: no norm-two shell with k != 0 is
    massless. The bound reaches 2 only if g^k is trivial on the left (E_L = -1)."""
    six_a = {1: 2, 2: 2, 3: 2, 6: 2}
    assert {k: left_vacuum(six_a, k) for k in (1, 2, 3)} == LEFT_VACUUM
    assert [-2*left_vacuum(six_a, k) for k in (1, 2, 3)] == [
        sp.Rational(1, 3), sp.Rational(2, 3), 1]
    assert all(left_vacuum({1: 24}, k) == -1 for k in (1, 2, 3))
    # Any non-trivial left eigenvalue raises E_L above -1: the bound 2 needs g^k = 1 on L.
    for shape in ({1: 22, 2: 1}, {1: 21, 3: 1}, {1: 18, 6: 1}, six_a):
        for k in (1, 2, 3):
            moved = any(k % d for d in shape)       # g^k is not the identity on L
            assert (left_vacuum(shape, k) > -1) == moved


def test_left_untwisted_completion(models):
    """R085 (c): g = (shift, theta) with theta in W(A2 + D4) acting trivially on the
    discriminant is a consistent completion too: Gamma even unimodular (22, 6), g^3 even,
    spins quantised, NSV degeneracies D_k^2 = 12/12, 9/9, 16/4. Here the visible norm-two
    shells of the twisted sectors are massless, yet the index is still not the R067/R080
    diagnostic, and for 000240 the visible chirality cancels between sectors."""
    m, b1, g1, _ = models[None]
    assert consistent(m) and b1.rows == 22
    nsv = [det_prime(m, k)/abs(m.invariant_lattice(k).det()) for k in (1, 2, 3)]
    assert [det_prime(m, k) for k in (1, 2, 3)] == [12, 9, 16] and nsv == [1, 1, 4]

    out, norms = untwisted_left_index(models[None], ORDER_THREE)
    assert norms == {0: {2}, 1: {sp.Rational(2, 3), 2}, 2: {sp.Rational(2, 3), 2}, 3: {2}}
    rows = rows_for(ORDER_THREE)
    assert {key: -n for key, n in diagnostic(ORDER_THREE, rows, [0]).items()} == out[0]
    assert out[1] != {key: -n for key, n in diagnostic(ORDER_THREE, rows, [1, 5]).items()}
    v = sp.symbols('a1 b1 a2 b2 a3 b3')
    poly = {k: sp.expand(laurent(lab, v)) for k, lab in out.items()}
    assert sp.expand(poly[1]+poly[2]) == 0 and sp.expand(poly[0]+poly[3]) == 0
    r067 = sp.expand(laurent(diagnostic(ORDER_THREE, rows, range(6)), v))
    assert r067 != 0 and sp.expand(sum(poly.values())) == 0


def test_completed_family_content(models):
    """R088: the chiral content of 000123 in irreducibles of SU(3) x SU(2)_s x SU(2)_t with
    the two primitive charges (h3, h5). In IV (= V) the net quark doublets are one for
    either SU(2); in the left-untwisted completion they cancel."""
    out, _, _ = complete_index(models["IV"], ORDER_SIX, rows_for(ORDER_SIX))
    content = chiral_content(out)
    # One net triplet of each kind per pair (R(q), R*(-q)); the sign is the helicity convention.
    assert {k: n for k, n in content.items() if k[0] == "3"} == {
        ("3", 2, 1, -2, -1): 1, ("3", 1, 2, 1, 2): 1, ("3", 2, 2, 1, -1): -1,
        ("3", 1, 1, -2, 2): -1, ("3", 1, 1, 0, 0): 9, ("3", 1, 1, 1, -1): -8}
    assert {k: n for k, n in content.items() if k[0] == "1" and n > 0} == {
        ("1", 1, 1, -1, 1): 72, ("1", 1, 1, -2, 0): 9, ("1", 1, 1, 0, 2): 9,
        ("1", 1, 2, -1, 0): 9, ("1", 2, 1, 0, 1): 9}
    # SU(3) cubic anomaly: 3's minus 3b's weighted by the SU(2) dimensions.
    cubic = sum(n*ds*dt*(1 if a2 == "3" else -1)
                for (a2, ds, dt, _, _), n in content.items() if a2 != "1")
    assert cubic == 0
    assert doublet_quarks(content, "s") == doublet_quarks(content, "t") == -1

    out_u, _ = untwisted_left_index(models[None], ORDER_SIX)
    content_u = chiral_content(out_u)
    assert sum(n*ds*dt*(1 if a2 == "3" else -1)
               for (a2, ds, dt, _, _), n in content_u.items() if a2 != "1") == 0
    assert doublet_quarks(content_u, "s") == doublet_quarks(content_u, "t") == 0
