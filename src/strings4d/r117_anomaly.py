"""R292-R293: the R277 anomaly route to s = t (mod 3) with every unbroken U(1).

Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/r117-anomaly.md.

For a chiral spectrum (weights 6p with chirality +-1, CPT-antisymmetrised as in R088) and the
Cartan vectors x commuting with SU(3)_c x SU(2)_s x SU(2)_t (`three_family_point.u1_basis`,
18 directions of the rank-22 Cartan), this module computes

* the mixed anomalies B_s(x) = sum_w chi(w) h_s(w)^2 (p.x) and B_t(x) (h = SU(2) Dynkin label),
  which must agree (Green-Schwarz universality, both SU(2) at level 1);
* whether some x has p.x = +-1/3 (mod 1) on every colour (anti)triplet weight, with the sign
  of the colour triality, and p.x = 0 (mod `lep_mod`) on every colourless weight charged under
  SU(2)_s or SU(2)_t. lep_mod = 1 is the condition of the R277 argument; lep_mod = 3 is the
  stronger one that would make L_s = L_t (mod 3) and so prove the rule.

Both are linear congruences: with the rows d_w of p.x in a basis of the 18 directions, the set
{(m_w d_w . k)} over rational k with integral entries is a lattice M; the question is whether
the target vector lies in M mod 3, linear algebra over F_3.
"""

from __future__ import annotations

from fractions import Fraction
from math import lcm

import sympy as sp

from strings4d.three_family_point import charge, u1_basis


def triality(fac, w) -> int:
    """0 for colour singlets, +1 for triplet weights, -1 for antitriplet weights."""
    a, b = fac.labels(w)
    return {0: 0, 1: 1, 2: -1}[(a + 2 * b) % 3]


def weight_data(weights, facs, colour, sw, tw, b1):
    """(ys, rows): rows = [(chi, tau, h_s, h_t, [p.y for y in ys])] for every chiral weight."""
    ys = u1_basis(b1, [facs[colour], facs[sw], facs[tw]])
    rows = []
    for w, chi in weights.items():
        tau = triality(facs[colour], w)
        (hs,), (ht,) = facs[sw].labels(w), facs[tw].labels(w)
        rows.append((chi, tau, hs, ht, [charge(w, y) for y in ys]))
    return ys, rows


def mixed_anomalies(rows) -> tuple[list[Fraction], list[Fraction]]:
    n = len(rows[0][4])
    bs = [sum((chi * hs * hs * c[i] for chi, _, hs, _, c in rows), Fraction(0)) for i in range(n)]
    bt = [sum((chi * ht * ht * c[i] for chi, _, _, ht, c in rows), Fraction(0)) for i in range(n)]
    return bs, bt


def _f3_solve(a, r):
    """A solution u over F_3 of a u = r (a: list of int rows), or None."""
    m = [[x % 3 for x in row] + [y % 3] for row, y in zip(a, r, strict=True)]
    ncol = len(a[0]) if a else 0
    piv, row = [], 0
    for c in range(ncol):
        p = next((i for i in range(row, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[row], m[p] = m[p], m[row]
        inv = m[row][c]            # 1 or 2, its own inverse mod 3
        m[row] = [(x * inv) % 3 for x in m[row]]
        for i in range(len(m)):
            if i != row and m[i][c]:
                f = m[i][c]
                m[i] = [(x - f * y) % 3 for x, y in zip(m[i], m[row], strict=True)]
        piv.append(c)
        row += 1
    if any(not any(r_[:-1]) and r_[-1] for r_ in m):
        return None
    u = [0] * ncol
    for i, c in enumerate(piv):
        u[c] = m[i][-1]
    return u


def colour_centre_vector(rows, lep_mod: int, local: bool = False):
    """A rational coefficient vector k (x = sum k_i y_i) with p.x = tau/3 (mod 1) on coloured
    weights and p.x = 0 (mod lep_mod) on colourless SU(2)_s/SU(2)_t-charged weights, or None.
    Exact: the answer is None iff no such x exists. With local=True the congruences are taken
    in Z_(3) (denominators prime to 3 allowed), which is all the mod-3 argument needs."""
    cons, target, _ = _constraints(rows, lep_mod, local)
    g, pinv, den = _image(cons)
    u = _f3_solve(g, target)
    if u is None:
        return None
    return [Fraction(str(sp.Rational(x))) for x in den * pinv * sp.Matrix(u)]


def _image(cons):
    """(g, pinv, den): every rational k with cons k integral is k = den pinv u, u integral, and
    then cons k = g u (g integral). Rows of an HNF basis h of the row lattice of den cons."""
    from sympy.matrices.normalforms import hermite_normal_form
    den = lcm(*[x.denominator for row in cons for x in row])
    d = sp.Matrix([[int(x * den) for x in row] for row in cons])
    h = hermite_normal_form(d.T).T
    h = sp.Matrix([list(h.row(i)) for i in range(h.rows) if any(h.row(i))])
    pinv = h.T * (h * h.T).inv()
    g = d * pinv
    assert all(x.is_integer for x in g)
    return [[int(x) for x in g.row(i)] for i in range(g.rows)], pinv, den


def lepton_sums(rows, k):
    """(L_s, L_t, S_s, S_t) as in R277 at weight level: S = sum over coloured weights of
    chi h^2 tau, L = sum over colourless weights of chi h^2 (p.x); each multiplet is weighted
    by 12 relative to the doublet counts of R099 (2 x 2 from the CPT pair and h^2 = 1 on the two
    doublet weights, times 3 colours for S), see the tests."""
    ls = lt = Fraction(0)
    ss = st = 0
    for chi, tau, hs, ht, c in rows:
        x = sum((ki * ci for ki, ci in zip(k, c, strict=True)), Fraction(0))
        if tau:
            ss += chi * hs * hs * tau
            st += chi * ht * ht * tau
        else:
            ls += chi * hs * hs * x
            lt += chi * ht * ht * x
    return ls, lt, ss, st


def _constraints(rows, lep_mod, local=False):
    cons, target, idx = [], [], []
    for i, (_, tau, hs, ht, c) in enumerate(rows):
        if tau:
            cons.append([3 * x for x in c])
            target.append(tau)
            idx.append(i)
        elif hs or ht:
            cons.append([Fraction(3, lep_mod) * x for x in c])
            target.append(0)
            idx.append(i)
    if local:      # multiply each row by the 2-part of its denominators: a unit of Z_(3)
        for j, row in enumerate(cons):
            two = 1
            for x in row:
                q = x.denominator
                while q % 2 == 0:
                    q //= 2
                two = lcm(two, x.denominator // q)
            cons[j] = [x * two for x in row]
            target[j] = (target[j] * two) % 3
    return cons, target, idx


def obstruction(rows, lep_mod: int, local: bool = False):
    """A certificate that no x exists: a minimal list of row indices whose congruences are
    already inconsistent (greedy shrinking: drop a row while the rest stay inconsistent);
    None if x exists."""
    cons, target, idx = [], [], []
    seen = set()
    for c, t, i in zip(*_constraints(rows, lep_mod, local), strict=True):
        key, neg = (tuple(c), t), (tuple(-x for x in c), -t % 3)
        if key not in seen and neg not in seen:     # a row and its negative are one constraint
            seen.add(key)
            cons.append(c)
            target.append(t)
            idx.append(i)

    def solvable(keep):
        return _f3_solve(_image([cons[j] for j in keep])[0], [target[j] for j in keep]) is not None

    keep = list(range(len(cons)))
    if solvable(keep):
        return None
    for i in list(keep):
        trial = [j for j in keep if j != i]
        if not solvable(trial):
            keep = trial
    return [idx[i] for i in keep]


def mod3(q: Fraction) -> int:
    """q in Z_(3) (denominator prime to 3) reduced mod 3."""
    assert q.denominator % 3, q
    return q.numerator * pow(q.denominator, -1, 3) % 3
