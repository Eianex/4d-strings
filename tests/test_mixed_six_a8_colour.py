"""Independent colour and sphere-source checks for the A8 four-singlet support."""

from collections import Counter
from itertools import product

import sympy as sp

from strings4d.a8_family import family_currents, singlet_momenta
from strings4d.a8_shift_frame import ShiftFrame
from strings4d.niemeier_a8 import ComponentCycle, FrameAction, frame_actions
from strings4d.niemeier_a8_model import ORTHO, GluedModelA8, roots_orthogonal
from strings4d.niemeier_e6_shift import shift_counts
from strings4d.repaired_lift import RepairData
from strings4d.z6ii_anomaly import r_states_untwisted
from strings4d.z6ii_chirality import TWIST_V, invariant_basis
from strings4d.z6ii_flat import left_handed_with_r


class InnerA8(GluedModelA8):
    @property
    def element(self):
        return self.action()[:24, :24]


def sphere_fields():
    """The #186 shift frame, including untwisted chiral roots, not just its signed index."""
    action = next(a for a in frame_actions() if len(a.cycles) == 3
                  and a.cycles[1].returns == (1, 2, 3, 3))
    x = [2, -5, -12, -10, -8, -6, -4, -2]
    y = [8, 7, 6, 5, 4, 3, 2, 1]
    model = GluedModelA8(sp.Matrix([x+x+y])/9, -sp.Matrix([y+x+x])/9, action)
    h = sp.Matrix([[12, -12, 54, 10, -16, -12, -8, -4, 4, 1, 14, 10, -4, -18,
                    -12, -6, 9, 0, 0, 0, 0, 0, -2, -30, 16, 0, 3, -3]]) / 12
    sf = ShiftFrame(model, action.coordinate_permutation(), RepairData(model), h)
    v = sf.cycle_shift()
    identity = FrameAction(1, (ComponentCycle(1, (1,)*9),)*3)
    shifted = InnerA8(model.ku, model.kw, identity)
    b1, gram = invariant_basis(shifted, 1)
    basis = b1[:, :24]*ORTHO
    inv = gram.inv()
    a = 6*v*basis.T*inv
    assert a*basis == 6*v and all(x.is_integer for x in a)
    fields = left_handed_with_r({
        k: shift_counts(shifted, tuple(map(int, a)), k) for k in (1, 2, 3)
    })
    rs = [r for r in r_states_untwisted() if r[0] > 0]
    # The one right phase zero is the vector. Left level-one oscillators at
    # zero momentum are Cartans, invariant under an inner torus shift.
    assert sum(sum(x*y for x, y in zip(r, TWIST_V, strict=True)) % 1 == 0 for r in rs) == 1
    for i, j in roots_orthogonal(model.ku, model.kw):
        for sign, r in product((-1, 1), rs):
            rv = sum(x*y for x, y in zip(r, TWIST_V, strict=True))
            if rv % 1 and (sign*(v[i]-v[j])-rv) % 1 == 0:
                q = tuple(sign*(basis[:, i]-basis[:, j]))
                fields[q, 0, tuple(x+sp.Rational(1, 2) for x in r[1:])] += 1
    return fields, basis, inv


def test_a8_colour_baryons_and_sphere_sources():
    fields, basis, inv = sphere_fields()
    assert {k: sum(n for (_, k1, _), n in fields.items() if k == k1)
            for k in range(6)} == {0: 58, 1: 64, 2: 14, 3: 80, 4: 22, 5: 0}
    assert all(n == 1 and sum(h) == 1 and min(h) >= 0 for (_, _, h), n in fields.items())
    e = sp.eye(27)
    roots = e[[9, 12, 13, 14], :]-e[[12, 16, 17, 15], :]
    transform = roots*basis.T*inv
    covectors = {q: sp.Matrix(q) for q, _, _ in fields}
    weights = {q: tuple(transform*p) for q, p in covectors.items()}
    norm = {q: (p.T*inv*p)[0] for q, p in covectors.items()}
    assert max(norm.values()) == 2
    reps = Counter(weights[q] for q, _, _ in fields)
    triplet = ((1, 0), (-1, 1), (0, -1))
    coloured = Counter({(a, b, 0, j): 1 for a, b in triplet for j in (-1, 0, 1)})
    coloured.update({(-a, -b, j, 0): 1 for a, b in triplet for j in (-1, 0, 1)})
    assert {w: n for w, n in reps.items() if any(w[:2])} == coloured
    assert [sum(n*w[i]**2 for w, n in reps.items())/4 for i in range(4)] == [3, 3, 7, 7]

    s = (singlet_momenta()*basis.T).T
    sk = (2, 0, 2, 0)
    assert s.rank() == 4
    support_h = tuple(next(h for q, k, h in fields if q == tuple(s[:, j]) and k == sk[j])
                      for j in range(4))
    assert all(h[2] == 0 for h in support_h)
    support_gram = s.T*inv*s
    assert support_gram*3 == sp.Matrix([[6, -2, 0, -2], [-2, 6, -2, 0],
                                      [0, -2, 6, -2], [-2, 0, -2, 6]])
    # 3|S d|^2 >= (sum d)^2/2; two massless weights have |q+q'|^2 <= 8.
    active = {(q, k) for q, k, _ in fields if any(weights[q])}
    for d in product(range(7), repeat=4):
        if not 1 <= sum(d) <= 6:
            continue
        v = tuple(s*sp.Matrix(d))
        k0 = sum(k*p for k, p in zip(sk, d, strict=True))
        assert not any((tuple(-x-y for x, y in zip(q, v, strict=True)), (-k0-k) % 6)
                       in active for q, k in active)

    y = [family_currents(i).row(3)*basis.T*inv for i in (0, 1)]
    baryons, total_h = [], sp.Matrix([sum(h[i] for h in support_h) for i in range(3)])
    for sign in (-1, 1):
        chosen = [(q, k, h) for q, k, h in fields if weights[q][:2] == (sign, 0)]
        assert sorted(k for _, k, _ in chosen) == [0, 0, 4]
        assert all(h[2] == 0 for _, _, h in chosen)
        qb = sum((covectors[q] for q, _, _ in chosen), sp.zeros(22, 1))
        assert all(v.dot(qb) == 0 for v in y)
        assert s.row_join(qb).rank() == 5
        baryons.append(qb)
        total_h += sp.Matrix([sum(h[i] for _, _, h in chosen) for i in range(3)])
    assert all(h[2] == 0 for q, _, h in fields if any(weights[q][:2]))
    assert baryons[0]+baryons[1] == -s*sp.ones(4, 1)
    assert tuple(total_h) == (4, 6, 0)
    assert sum(abs(h-1) for h in total_h) == 9 > 10-3

    # A linear source needs H_3 >= 1 in its only extra field; its charge must
    # lie in the span of the four singlets and either baryon.
    u = s.row_join(baryons[1])
    _, piv = u.T.rref()
    test_inverse = u[list(piv), :].inv()
    candidates = [q for q, _, h in fields if h[2] >= 1 and not any(weights[q])]
    assert candidates
    assert all(u*test_inverse*covectors[q][list(piv), :] != covectors[q] for q in candidates)
