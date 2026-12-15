"""Vacuum survey of the rigid A8^3 Z6-II classes (notes/rigid-vacuum-survey.md).

opus-5.5-high, 2026-12-14. Exact checks of two vacua found by the survey script
agents/opus-5.5-high/rigid/survey.py, both with the weak SU(2) a whole unbroken SU(2) factor and
colour inside an SU(6):
- class V: two Standard-Model families (the family number of every class-V pattern that admits a
  hypercharge);
- class VII: one Standard-Model family (the only F-safe vacuum the survey found in class VII).
No sampled F-safe vacuum gives three families.
"""

from collections import Counter

import sympy as sp

from test_rigid_non_chiral import _rigid_fields, _rigid_model, _root_charges

_A_V = (2, 4, 2, 5, 4) + (0,) * 6 + (1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0)
_A_VII = (2, 4, 2, 2, 4, 0, 0, 0, 0, 0, 3, 5, 4, 3, 2, 1, 0, 0, 0, 4, 2, 0)

_V_VACUUM = [
    "-1 0 -1/2 -1 1/2 0 0 0 0 0 0 0 0 0 0 -2 1/2 19 -17 0 13 0",  # t = 3
    "-1 1 -1/2 -1 1/2 0 0 0 0 0 0 0 0 0 0 2 -1/2 -15 13 0 -12 1",  # t = 3
    "0 0 -5/6 -1 -1/2 0 0 0 0 0 0 0 0 0 0 -1/3 -1/2 -10 31/3 0 -8 0",  # t = 1
    "0 0 -1/3 -1 1 0 0 0 0 0 0 0 0 0 0 14/3 -1 -28 70/3 0 -17 0",  # t = 4
    "0 0 1/6 1 -1/2 -1 1 0 0 0 0 0 0 0 0 -10/3 1/2 20 -50/3 0 9 0",  # t = 1
    "0 0 1/2 1 -3/2 1 -1 0 0 0 0 0 0 0 0 0 -1/2 -12 12 0 -9 0",  # t = 3
    "1 -1 -1/2 -1 1/2 0 0 0 0 0 0 0 0 0 0 2 -1/2 -15 13 1 -12 -1",  # t = 3
    "1 0 -1/2 -1 1/2 0 0 0 0 0 0 0 0 0 0 -2 1/2 19 -17 -1 13 0",  # t = 3
]
_V_WEIGHTS = (1, 1, 2, 2, 4, 4, 1, 1)  # |vev|^2 ratios (unique on this support), times 12
_V_COLOUR = (
    (0, 0, 2, 0, -1, 1, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 12, -12, 0, 15, 0),
    (0, 0, 0, 0, 0, 0, -1, 1, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
)
_V_WEAK = (0, 0, 1, 0, 1, 0, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
_V_Y = "0 0 -1/51 0 -1/6 1/6 -1/6 2/3 -2/3 -1/3 0 7/85 0 0 0 0 -1/102 41/17 -30/17 0 0 0"

_VII_VACUUM = [
    "-1 1 1/2 0 1/2 0 0 0 0 0 -1 0 0 0 0 -2 1/2 13 -11 1 17/2 0",  # t = 3
    "0 -1 1/2 0 1/2 0 0 0 0 0 -1 0 0 0 0 -2 1/2 17 -15 -1 25/2 1",  # t = 3
    "0 0 -7/6 0 -3/2 0 -1 1 0 0 1 0 0 0 0 0 -7/6 -58/3 58/3 0 -113/6 0",  # t = 1
    "0 0 -1/2 0 1/2 0 -1 1 0 0 1 0 0 0 0 0 1/2 10 -10 0 17/2 0",  # t = 3
    "0 0 -1/3 0 1 -1 1 -1 1 0 0 0 0 0 0 2 -1/3 -32/3 26/3 0 -17/3 0",  # t = 2
    "0 0 -1/3 0 1 0 0 0 0 -1 0 0 0 0 0 4 -1/3 -62/3 50/3 0 -20/3 0",  # t = 2
    "0 0 -1/6 0 -1/2 0 1 -1 0 0 1 0 0 0 0 -2 5/6 62/3 -56/3 0 85/6 0",  # t = 1
    "0 0 5/3 0 0 1 0 0 -1 1 0 0 0 0 0 2 2/3 4/3 -10/3 0 28/3 0",  # t = 2
    "0 1 1/2 0 1/2 0 0 0 0 0 -1 0 0 0 0 2 -1/2 -13 11 -1 -17/2 0",  # t = 3
    "1 -1 1/2 0 1/2 0 0 0 0 0 -1 0 0 0 0 2 -1/2 -17 15 1 -25/2 -1",  # t = 3
]
_VII_WEIGHTS = (9, 9, 14, 8, 8, 8, 14, 8, 9, 9)  # |vev|^2 ratios (unique on this support), times 6
_VII_COLOUR = (
    (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 1, 1, 0, 0, 0, 0, 0, 0),
    (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, -1, 0, 0, -1, 0, 0, 0, 0, 0, 0),
)
_VII_WEAK = (0, 0, 2, 0, -1, 1, 0, 0, 1, -1, 0, 0, 0, 0, 0, 0, 1, 12, -12, 0, 15, 0)
_VII_RIGHT = (0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, -2, 0, 10, -8, 0, 1, 0)
_VII_KEPT = (  # the other three SU(2) factors, which Y leaves unbroken
    (0, 0, -1, -2, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, -4, 0, 1, 0),
    (0, 0, 0, 0, 0, 1, -1, -1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 1, 16, -14, 0, 16, 0),
)
_VII_Y = "-1/2 0 1 0 0 0 0 0 0 1/2 0 -2/3 -1/3 1/3 2/3 -2/3 1/2 10 -10 0 10 -1/2"


def _family_weights():
    """Signed weight multiset of one SM family minus its conjugate: keys (a1, a2, t, Y), with
    (a1, a2) the SU(3) Dynkin labels and t = 2 T3."""
    trip = [(1, 0), (-1, 1), (0, -1)]
    fam = Counter()
    for a in trip:
        for t in (1, -1):
            fam[a + (t, sp.Rational(1, 6))] += 1
        abar = (-a[0], -a[1])
        fam[abar + (0, sp.Rational(-2, 3))] += 1
        fam[abar + (0, sp.Rational(1, 3))] += 1
    for t in (1, -1):
        fam[(0, 0, t, sp.Rational(-1, 2))] += 1
    fam[(0, 0, 0, sp.Integer(1))] += 1
    out = Counter()
    for k, n in fam.items():
        out[k] += n
        out[tuple(-x for x in k)] -= n
    return {k: n for k, n in out.items() if n}


def _flat_vacuum(a, rows, weights, scale):
    """Exact D-flatness, root-difference freedom and the F-flatness charge test (no source of
    degree >= 3) of a support; returns (unbroken roots, net chiral weights, inner product)."""
    from strings4d.z6ii_chirality import invariant_basis

    fields = [(tuple(q), t, tuple(r)) for q, t, r in _rigid_fields(a)]
    vev = [tuple(sp.Rational(x) for x in row.split()) for row in rows]
    _, sh = _rigid_model()
    gi = invariant_basis(sh, 1)[1].inv()

    def ip(x, y):
        return (sp.Matrix([x]) * gi * sp.Matrix(y))[0]

    keys = {q for q, _, _ in fields}
    assert all(q in keys for q in vev)
    B = sp.Matrix([list(q) for q in vev])
    L = sum((sp.Matrix([q]) for q, _, _ in fields), sp.zeros(1, 22))
    assert sp.Matrix([weights]) * B == -L / scale and B.rank() == len(vev)
    R = _root_charges()
    pos = [tuple(R.row(i)) for i in range(R.rows)]
    roots = set(pos) | {tuple(-x for x in r) for r in pos}
    for p in vev:
        for q in vev:
            assert p == q or tuple(x - y for x, y in zip(p, q, strict=True)) not in roots
    for q, _, _ in fields:
        if q in vev:
            continue
        try:
            n, free = B.T.gauss_jordan_solve(-sp.Matrix(q))
        except ValueError:
            continue
        assert free.shape[0] == 0
        assert not (all(x.is_integer and x >= 0 for x in n) and sum(n) >= 2)
    unbroken = [r for r in roots if not any(sp.Matrix([r]) * gi * B.T)]
    mi = (B * gi * B.T).inv()
    P = Counter(tuple(sp.Matrix([q]) - (sp.Matrix([q]) * gi * B.T) * mi * B) for q, _, _ in fields)
    chiral = {q: n - P.get(tuple(-x for x in q), 0) for q, n in P.items()}
    chiral = {q: n for q, n in chiral.items() if n > 0}
    return set(unbroken), chiral, ip, vev


def _sm_net(chiral, ip, colour, weak, y):
    net = Counter()
    for q, n in chiral.items():
        k = (ip(q, colour[0]), ip(q, colour[1]), ip(q, weak), ip(q, y))
        net[k] += n
        net[tuple(-x for x in k)] -= n
    return {k: n for k, n in net.items() if n}


def _check_embedding(unbroken, ip, vev, colour, weak, y, kept=()):
    a1, a2 = colour
    assert a1 in unbroken and a2 in unbroken and weak in unbroken
    assert tuple(x + z for x, z in zip(a1, a2, strict=True)) in unbroken  # an SU(3)
    assert ip(a1, weak) == 0 and ip(a2, weak) == 0
    pair = (weak, tuple(-x for x in weak))
    assert all(r in pair for r in unbroken if any(ip(r, s) for s in pair))  # a whole SU(2) factor
    assert all(ip(b, y) == 0 for b in vev)  # Y is unbroken
    assert all(ip(r, y) == 0 for r in (a1, a2, weak) + tuple(kept))  # commutes with SU(3) x SU(2)


def test_a_class_v_vacuum_with_an_unbroken_weak_su2_factor_carries_two_families():
    """Class V. Eight vevs (|vev|^2 ratios 1:1:2:2:4:4:1:1) cancel the FI term and all D-terms;
    no superpotential source of degree >= 3. Unbroken SU(6) x SU(6) x SU(2) x U(1)^3, rank 14;
    net chiral content 2 x 15 + 2 x (6bar, 2), the 6bars U(1)-charged. Colour is a regular SU(3)
    in the SU(6) that carries the matter, the weak SU(2) is the whole SU(2) factor, Y is in the
    commutant (SU(6) Cartan plus U(1)s): the net chiral content under SU(3) x SU(2) x U(1)_Y is
    exactly two Standard-Model families, nothing else chiral. On the SU(6) simple roots Y takes the
    values 0, 0, -1/3, 1, 0: it keeps SU(3) x SU(2)' x U(1)^2 of SU(6), with an extra SU(2)'."""
    unbroken, chiral, ip, vev = _flat_vacuum(_A_V, _V_VACUUM, _V_WEIGHTS, 12)
    assert len(unbroken) == 62  # SU(6) x SU(6) x SU(2)
    assert sum(chiral.values()) == 54  # 2 x 15 + 2 x 12
    y = [sp.Rational(x) for x in _V_Y.split()]
    _check_embedding(unbroken, ip, vev, _V_COLOUR, _V_WEAK, y)
    net = _sm_net(chiral, ip, _V_COLOUR, _V_WEAK, y)
    fam = _family_weights()
    assert net in ({k: 2 * n for k, n in fam.items()}, {k: -2 * n for k, n in fam.items()})


def test_the_f_safe_class_vii_vacuum_carries_one_family():
    """Class VII. Ten vevs (|vev|^2 ratios 9:9:14:8:8:8:14:8:9:9) cancel the FI term and all
    D-terms; no superpotential source of degree >= 3 (the only such support among 1188 sampled).
    Unbroken SU(6) x SU(2)^5 x U(1)^2, rank 12; net chiral content (6, 2_1) + (6, 2_2) + (6, 2_3)
    + 6 x 6bar + 18 U(1)-charged doublets (six for each of the three SU(2)s). Colour in SU(6),
    weak SU(2) = SU(2)_1, and Y = SU(6) Cartan + U(1)s - T3 of SU(2)_2 (like T3_R), commuting with
    the other three SU(2) factors. The net chiral content is exactly one Standard-Model family."""
    unbroken, chiral, ip, vev = _flat_vacuum(_A_VII, _VII_VACUUM, _VII_WEIGHTS, 6)
    assert len(unbroken) == 40  # SU(6) x SU(2)^5
    assert sum(chiral.values()) == 108  # 3 x 12 + 6 x 6 + 18 x 2
    y = [sp.Rational(x) for x in _VII_Y.split()]
    _check_embedding(unbroken, ip, vev, _VII_COLOUR, _VII_WEAK, y, _VII_KEPT)
    assert _VII_RIGHT in unbroken and ip(_VII_RIGHT, y) == -1
    for r in (_VII_WEAK, _VII_RIGHT):  # both carry a (6, 2) and six doublets: 24 weights each
        assert sum(n for q, n in chiral.items() if ip(q, r) != 0) == 24
    net = _sm_net(chiral, ip, _VII_COLOUR, _VII_WEAK, y)
    fam = _family_weights()
    assert net in (fam, {k: -n for k, n in fam.items()})
