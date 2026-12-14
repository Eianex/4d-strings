"""Electric-charge quantisation in Astra's A8^3 model (#186): opus-5.5-high, 2026-12-13.

All massless left-handed states (untwisted roots and the twisted shift-picture shells) are taken
as 27-dim momenta. For a hypercharge Y (a row in R^27) and a weak root w, the electric charge is
Q = T3 + Y.p with T3 = w.p/2. Proper quantisation: Q integral on colour singlets and
Q = triality/3 mod 1 on triplets. `quantised_hypercharges` enumerates every Y in the Cartan span
of the model that is orthogonal to the colour roots, the weak root and the anomalous trace T, gives
the quark doublet Y = 1/6, quantises every massless charge, and has level k_Y = 2|Y|^2 <= bound.
See notes/a8-charge-quantisation.md.
"""

from __future__ import annotations

from fractions import Fraction

import sympy as sp

from strings4d.lattice_lift import integer_kernel
from strings4d.leech import lll_gram, short_vectors

E = sp.eye(27)
COLOUR = sp.Matrix.vstack(E.row(9) - E.row(12), E.row(12) - E.row(16))
TRIPLET = {(1, 0), (-1, 1), (0, -1)}
ANTI = {(-1, 0), (1, -1), (0, 1)}


def colour_kind(p: sp.Matrix) -> str:
    c = tuple(COLOUR * p.T)
    return "3" if c in TRIPLET else "3b" if c in ANTI else "1" if c == (0, 0) else "adj"


def massless_states(sf, v) -> tuple[list[sp.Matrix], sp.Matrix]:
    """Momenta of all massless left-handed matter weights, and the charge basis B (22 x 27)."""
    from strings4d.niemeier_a8 import ComponentCycle, FrameAction
    from strings4d.niemeier_a8_model import ORTHO, GluedModelA8, roots_orthogonal
    from strings4d.niemeier_e6_shift import shift_counts
    from strings4d.z6ii_anomaly import r_states_untwisted
    from strings4d.z6ii_chirality import TWIST_V, invariant_basis
    from strings4d.z6ii_flat import left_handed_with_r

    model = sf.m
    out = []
    for i, j in roots_orthogonal(model.ku, model.kw):
        for sign in (-1, 1):
            for r in r_states_untwisted():
                rv = sum(x * y for x, y in zip(r, TWIST_V, strict=True))
                if (sign * (v[i] - v[j]) - rv) % 1 == 0 and r[0] > 0 and len(set(r)) > 1:
                    out.append(sign * (E.row(i) - E.row(j)))

    class InnerModel(GluedModelA8):
        @property
        def element(self):
            return self.action()[:24, :24]

    sh = InnerModel(model.ku, model.kw, FrameAction(1, (ComponentCycle(1, (1,) * 9),) * 3))
    b1, gram = invariant_basis(sh, 1)
    basis = b1[:, :24] * ORTHO
    a = 6 * v * basis.T * gram.inv()
    fields = left_handed_with_r({k: shift_counts(sh, tuple(map(int, a)), k) for k in (1, 2, 3)})
    to_mom = (basis * basis.T).inv() * basis
    out += [sp.Matrix([q]) * to_mom for q, _, _ in fields]
    return [p for p in out if colour_kind(p) != "adj"], basis


def charge_defects(states, y: sp.Matrix, weak: sp.Matrix, quark_kind: str) -> list:
    """Electric charges that violate quantisation (Q - triality/3 not integral)."""
    bad = []
    for p in states:
        k = colour_kind(p)
        tri = 0 if k == "1" else (sp.Rational(2, 3) if k == quark_kind else sp.Rational(1, 3))
        q = (weak * p.T)[0] / 2 + (y * p.T)[0]
        if (q - tri) % 1:
            bad.append((k, q))
    return bad


def quantised_hypercharges(states, basis, trace: sp.Matrix, weak: sp.Matrix, bound):
    """All quantising hypercharges with k_Y <= bound (see module docstring), as (k_Y, Y)."""
    import numpy as np

    from strings4d.leech import _int_row_reduce

    qd = next(p for p in states if colour_kind(p) != "1" and (weak * p.T)[0] != 0)
    quark_kind = colour_kind(qd)
    eqs = sp.Matrix([list(sp.Matrix([r]) * basis.T) for r in COLOUR.tolist()]
                    + [list(weak * basis.T), list(trace * basis.T), list(qd * basis.T)])
    rhs = sp.Matrix([0, 0, 0, 0, sp.Rational(1, 6)])
    sol, params = eqs.gauss_jordan_solve(rhs)
    c0 = sol.subs({s: 0 for s in params})
    dirs = [sol.diff(s) for s in params]
    y0_part = (c0.T * basis)
    rows, rhs_c = [], []
    for p in states:
        k = colour_kind(p)
        tri = 0 if k == "1" else (sp.Rational(2, 3) if k == quark_kind else sp.Rational(1, 3))
        bp = basis * p.T
        rows.append([(d.T * bp)[0] for d in dirs])
        rhs_c.append(-((y0_part * p.T)[0] + (weak * p.T)[0] / 2 - tri))
    m, r = sp.Matrix(rows), sp.Matrix(rhs_c)
    # a particular solution: M c = r + n with n integral, via the left kernel Q of M
    q = sp.Matrix.hstack(*m.T.nullspace()).T
    target = q * r
    den = sp.ilcm(*[sp.Rational(x).q for x in list(q) + list(target)])
    g = np.array([[int(x * den) for x in row] for row in q.T.tolist()], dtype=object)
    h, u, rk = _int_row_reduce(g)
    hm = sp.Matrix([list(x) for x in h[:rk]])
    um = sp.Matrix([list(x) for x in u[:rk]])
    t = sp.Matrix([int(x * den) for x in target])
    yv = hm.T.solve(t)
    if not all(x.is_integer for x in yv):
        return []
    n = (yv.T * um).T
    cp = m.gauss_jordan_solve(r - n)[0]
    cp = cp.subs({s: 0 for s in cp.free_symbols})
    y_part = y0_part + sum((ci * d for ci, d in zip(cp, dirs, strict=True)),
                           sp.zeros(len(c0), 1)).T * basis
    # the lattice of homogeneous shifts: c with M c integral
    qi = (q * sp.ilcm(*[sp.Rational(x).q for x in q])).applyfunc(int)
    lam = []
    for z in integer_kernel(qi.T).tolist():
        cz = m.gauss_jordan_solve(sp.Matrix(z))[0]
        cz = cz.subs({s: 0 for s in cz.free_symbols})
        lam.append(sum((ci * d for ci, d in zip(cz, dirs, strict=True)),
                       sp.zeros(len(c0), 1)).T * basis)
    lat = sp.Matrix.vstack(*lam)
    tr, _ = lll_gram([[Fraction(str(x)) for x in row] for row in (lat * lat.T).tolist()])
    lat = sp.Matrix(tr) * lat
    gram = lat * lat.T
    w = gram.inv() * lat * y_part.T
    perp = y_part - w.T * lat
    room = sp.Rational(bound) / 2 - (perp * perp.T)[0]
    if room < 0:
        return []
    found = []
    for z in short_vectors([[Fraction(str(x)) for x in row] for row in gram.tolist()],
                           float(room) + 1e-9, center=[-x for x in w]):
        y = perp + (sp.Matrix([z]) + w.T) * lat
        k = 2 * (y * y.T)[0]
        if k <= bound:
            found.append((k, y))
    return sorted(found, key=lambda kv: kv[0])


def electric_charge(p: sp.Matrix, y: sp.Matrix, weak: sp.Matrix):
    return (weak * p.T)[0] / 2 + (y * p.T)[0]


def unpaired_fractional(states, basis, vevs, y: sp.Matrix, weak: sp.Matrix) -> list[int]:
    """Indices of fractionally charged colour singlets with no symmetry-allowed mass partner.

    A mass term Phi_a Phi_b prod(vev fields) needs the gauge charges basis.(a + b) to lie in the
    span of the charges of the fields with a vev (necessary condition: rational span, no
    positivity, no D/F-flatness, gauge charges only). `vevs` is a list of 27-dim momenta.
    """
    span = sp.Matrix.hstack(*[basis * s.T for s in vevs])
    null = sp.Matrix.vstack(*[n.T for n in span.T.nullspace()])
    keys = [tuple(null * basis * p.T) for p in states]
    index: dict[tuple, list[int]] = {}
    for i, k in enumerate(keys):
        index.setdefault(k, []).append(i)
    out = []
    for i, p in enumerate(states):
        if tuple(COLOUR * p.T) != (0, 0) or electric_charge(p, y, weak) % 1 == 0:
            continue
        if not [j for j in index.get(tuple(-x for x in keys[i]), []) if j != i]:
            out.append(i)
    return out


def sm_neutral(states, y: sp.Matrix, weak: sp.Matrix) -> list[sp.Matrix]:
    """Massless weights with zero colour, weak and hypercharge labels (all SM-neutral vevs)."""
    return [
        p
        for p in states
        if tuple(COLOUR * p.T) == (0, 0) and (weak * p.T)[0] == 0 and (y * p.T)[0] == 0
    ]
