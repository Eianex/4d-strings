"""Multiplets of the N(E6^4) element-IV model in the shift picture; diagonal breaking
SU(3)_V x SU(3)_H -> SU(3); net quark content of the order-6 (left-right) cosets.

Author: opus-5.5-high (2026-12-10). Note: notes/niemeier-e6-z6ii.md, section 3d.

The full left-handed spectrum (strings4d.niemeier_e6_shift.all_sectors with twist and H-momentum
labels) is organised into irreducible multiplets of the unbroken non-abelian group (10 simple
factors: copy 1 = visible, copy 3 = hidden SU(3)^3, copy 2 = hidden SU(2)^4) times the U(1)'s.
Factors are named V0.., S.., H.. in the order of unbroken_factors (copy 1, 2, 3).
"""

from __future__ import annotations

import itertools
from collections import Counter

import sympy as sp

from strings4d.lie_weights import _kind, decompose, dim_kind, weights_cartan
from strings4d.niemeier_e6_shift import shift_model, simple_roots, unbroken_factors
from strings4d.z6ii_chirality import invariant_basis
from strings4d.z6ii_flat import left_handed_with_r

PREFIX = {1: "V", 2: "S", 3: "H"}


def factor_data(m, s) -> list[tuple[str, object, list[sp.Matrix]]]:
    """[(name, kind, x-vectors of the simple roots)] (x in the dual of invariant_basis(m, 1),
    so the Dynkin label of a state with pairings q is q . x). kind is the rank for A1 and A2 and
    the Cartan matrix (tuple of tuples, in the order of the x's) for larger factors."""
    b1, g1 = invariant_basis(m, 1)
    gi = g1.inv()
    out = []
    for i, (c, rs) in enumerate(unbroken_factors(m, s)):
        xs = [gi * b1 * m.form * sp.Matrix([[sp.nsimplify(round(x)) for x in r] + [0] * 6]).T
              for r in simple_roots(rs)]
        kind = len(xs) if len(xs) <= 2 else tuple(
            tuple(int((u.T * g1 * v)[0]) for v in xs) for u in xs)
        out.append((f"{PREFIX.get(c, 'C')}{i}", kind, xs))
    return out


def u1_basis(m, facs) -> list[sp.Matrix]:
    _, g1 = invariant_basis(m, 1)
    rows = [x.T * g1 for _, _, xs in facs for x in xs]
    return sp.Matrix.vstack(*rows).nullspace()


def multiplets(m, s, sectors) -> tuple[list, Counter]:
    """(facs, {(t, labels, u): n}): left-handed chiral multiplets with twist t, highest-weight
    Dynkin labels per factor and U(1) charges u = (q . y for y in u1_basis)."""
    facs = factor_data(m, s)
    us = u1_basis(m, facs)
    ranks = tuple(k for _, k, _ in facs)
    by_t: dict = {}
    for (q, t, _), n in left_handed_with_r(sectors).items():
        qv = sp.Matrix([q])
        lab = tuple(tuple(int((qv * x)[0]) for x in xs) for _, _, xs in facs)
        u = tuple((qv * y)[0] for y in us)
        by_t.setdefault(t, Counter())[lab, u] += n
    out: Counter = Counter()
    for t, w in by_t.items():
        for (lab, u), n in decompose(w, ranks).items():
            out[t, lab, u] += n
    return facs, out


def _conj(lab, kinds=None):
    """Highest weight of the conjugate representation (A_n: reversed labels; in general minus the
    lowest weight)."""
    if kinds is None or all(isinstance(k, int) for k in kinds):
        return tuple(tuple(reversed(f)) for f in lab)
    out = []
    for f, k in zip(lab, kinds, strict=True):
        if isinstance(k, int):
            out.append(tuple(reversed(f)))
        else:
            from strings4d.lie_weights import _cartan_data
            inv, _ = _cartan_data(_kind(k))
            n = len(f)
            low = min((w for w, _ in weights_cartan(_kind(k), f)),
                      key=lambda w: sum(inv[i][j] * w[j] for i in range(n) for j in range(n)))
            out.append(tuple(-x for x in low))
    return tuple(out)


def rep_name(facs, lab) -> str:
    parts = []
    for (name, r, _), lb in zip(facs, lab, strict=True):
        if any(lb):
            d = dim_kind(r, lb)
            parts.append(f"{name}:{d}" + ("b" if r == 2 and lb[1] > lb[0] else ""))
    return " ".join(parts) or "1"


def net_chirality(mults: Counter, facs, keep: list[int], u1: list | None = None) -> Counter:
    """Net chirality {rep: n(rep) - n(conj rep)} under the factors `keep` (others = flavour,
    counted by their dimension) and the U(1) charges u . c for c in u1 (None: no U(1)'s).
    Only entries with n > 0 and non-trivial representation are returned."""
    ranks = [r for _, r, _ in facs]
    kk = [ranks[i] for i in keep]
    c: Counter = Counter()
    for (_, lab, u), n in mults.items():
        mult = 1
        for i, lb in enumerate(lab):
            if i not in keep:
                mult *= dim_kind(ranks[i], lb)
        ch = tuple(sum(a * b for a, b in zip(u, v, strict=True)) for v in (u1 or []))
        c[tuple(lab[i] for i in keep), ch] += n * mult
    out: Counter = Counter()
    for (lab, ch), n in c.items():
        conj = (_conj(lab, kk), tuple(-x for x in ch))
        d = n - c.get(conj, 0)
        if d > 0 and (any(any(f) for f in lab) or any(ch)):
            out[lab, ch] = d
    return out


def diagonal_breaking(mults: Counter, facs, pairs: list[tuple[int, int, bool]]) -> tuple[list,
                                                                                      Counter]:
    """Branch to the subgroup where factor j of each pair (i, j, conj) is identified with factor
    i (through complex conjugation if conj). Returns (new facs, {(t, labels, u): n}); factor j
    is removed and the U(1) charges are kept."""
    ranks = tuple(r for _, r, _ in facs)
    drop = {j for _, j, _ in pairs}
    keep = [i for i in range(len(facs)) if i not in drop]
    new_ranks = tuple(ranks[i] for i in keep)
    w: dict = {}
    for (t, lab, u), n in mults.items():
        prod = [((), 1)]
        for f, r in enumerate(ranks):
            prod = [(x + (wf,), m * mf) for x, m in prod
                    for wf, mf in weights_cartan(_kind(r), lab[f])]
        for x, m in prod:
            x = list(x)
            for i, j, cj in pairs:
                y = tuple(reversed(x[j])) if cj else x[j]
                x[i] = tuple(a + b for a, b in zip(x[i], y, strict=True))
            w.setdefault(t, Counter())[tuple(x[i] for i in keep), u] += n * m
    out: Counter = Counter()
    for t, ww in w.items():
        for (lab, u), n in decompose(ww, new_ranks).items():
            out[t, lab, u] += n
    return [facs[i] for i in keep], out


def bifundamental_pairs(mults: Counter, facs) -> list[tuple[int, int, bool]]:
    """(i, j, conj) for every multiplet that is a fundamental of exactly one visible SU(3) i and
    one hidden SU(3) j (conj: both 3 or both 3bar, so a vev identifies j with conj(i))."""
    out = set()
    for (_, lab, _), _n in mults.items():
        nz = [k for k, lb in enumerate(lab) if any(lb)]
        if len(nz) == 2 and all(facs[k][1] == 2 and sum(lab[k]) == 1 for k in nz):
            i, j = nz
            if facs[i][0][0] == "V" and facs[j][0][0] == "H":
                out.add((i, j, lab[i] == lab[j]))
    return sorted(out)


def diagonal_scan(mults: Counter, facs) -> list[dict]:
    """Every complete matching of the visible SU(3)'s to hidden ones through bifundamental vevs:
    the net SU(3)^n chirality of the branched spectrum (U(1)'s ignored)."""
    bif = bifundamental_pairs(mults, facs)
    vis = sorted({i for i, _, _ in bif})
    res = []
    for js in itertools.permutations(sorted({j for _, j, _ in bif}), len(vis)):
        pairs = [p for i, j in zip(vis, js, strict=True) for p in bif if p[:2] == (i, j)]
        if len(pairs) != len(vis):
            continue
        nf, nm = diagonal_breaking(mults, facs, pairs)
        keep = [k for k, f in enumerate(nf) if f[0] in {facs[i][0] for i in vis}]
        res.append({"pairs": pairs, "net": net_chirality(nm, nf, keep)})
    return res


def model(a_twisted):
    """(m, a, S, sectors) of the shift picture (all sectors: about 2 minutes)."""
    from strings4d.niemeier_e6_shift import all_sectors

    m, a, s = shift_model(a_twisted)
    return m, a, s, all_sectors(m, a)


# ------------------------------------------------------------------ hypercharge (left-right coset)
#
# Order-6 coset (0,0,0,1,2,3): colour = V1, SU(2)_L = V0, SU(2)_R = V2. A hypercharge is a
# left-momentum direction y (charge p . LEFT_FORM . y) that commutes with every non-abelian factor
# except SU(2)_R: a 9-dimensional space (8 U(1)'s and T3_R). hypercharge_search finds every y for
# which the net chirality under SU(3) x SU(2)_L x U(1)_Y (all other factors as flavour) contains
# one quark family Q(3,2)_1/6, u^c(3bar,1)_-2/3, d^c(3bar,1)_1/3 and no other coloured chiral
# state: exact mirror pairs are removed first, then every way of pairing the remaining triplets
# with antitriplets (Y_3 = -Y_3bar) is tried, keeping only consistent linear systems.


def left_handed_states(m, s, sectors) -> list[tuple[sp.Matrix, int, list, int]]:
    """[(p, t, labels, n)]: exact left momentum p (1 x 24, root coordinates), twist t, Dynkin
    labels per factor of factor_data, multiplicity n, for every left-handed state."""
    b1, g1 = invariant_basis(m, 1)
    gi = g1.inv()
    facs = factor_data(m, s)
    out = []
    for (q, t, _), n in left_handed_with_r(sectors).items():
        qv = sp.Matrix([q])
        out.append(((qv * gi * b1)[:, :24], t,
                    [tuple(int((qv * x)[0]) for x in xs) for _, _, xs in facs], n))
    return out


def _left_form() -> sp.Matrix:
    from strings4d.niemeier_e6 import LEFT_FORM
    return sp.Matrix(LEFT_FORM)


def hypercharge_space(m, s, states, right=2) -> list[sp.Matrix]:
    """Basis of left directions in the span of the momenta, orthogonal (LEFT_FORM) to the simple
    roots of every unbroken non-abelian factor except `right` (an index or a tuple of indices
    of SU(2) factors whose T3 may enter Y)."""
    lf = _left_form()
    free = set(right) if isinstance(right, tuple) else {right}
    roots = [sp.Matrix([[int(round(x)) for x in r]])
             for i, (_, rs) in enumerate(unbroken_factors(m, s)) if i not in free
             for r in simple_roots(rs)]
    span = sp.Matrix.vstack(*[p for p, *_ in states]).T.columnspace()
    b = sp.Matrix.hstack(*span).T
    a = sp.Matrix([[(r * lf * b.row(k).T)[0] for k in range(b.rows)] for r in roots])
    return [sum((c * b.row(k) for k, c in enumerate(v)), sp.zeros(1, 24)) for v in a.nullspace()]


def charge_net(states, y: sp.Matrix, keep: list[int], ranks: list[int]) -> Counter:
    """Net chirality {(labels of `keep`, Y): n} under the factors `keep` and U(1)_Y (Y = p.y);
    the other factors are flavour. Entries with trivial representation and Y = 0 are dropped."""
    lf = _left_form()
    w: Counter = Counter()
    for p, _, lab, n in states:
        w[tuple(lab[i] for i in keep), ((p * lf * y.T)[0],)] += n
    d = decompose(w, tuple(ranks[i] for i in keep))
    out: Counter = Counter()
    for (lab, (yy,)), n in d.items():
        k = d.get((_conj(lab), (-yy,)), 0)
        if n > k and (any(any(f) for f in lab) or yy):
            out[lab, yy] = n - k
    return out


SM_FAMILY = Counter({(((1, 0), (1,)), sp.Rational(1, 6)): 1,
                     (((0, 1), (0,)), sp.Rational(-2, 3)): 1,
                     (((0, 1), (0,)), sp.Rational(1, 3)): 1,
                     (((0, 0), (1,)), sp.Rational(-1, 2)): 1,
                     (((0, 0), (0,)), sp.Integer(1)): 1})


def hypercharge_search(m, s, states, colour: int = 1, left: int = 0,
                       right: int = 2) -> list[sp.Matrix]:
    """All hypercharge vectors y (in hypercharge_space) giving exactly the net coloured content
    of one family (see the block comment). Returns the distinct y; about 4 minutes."""
    import numpy as np

    basis = hypercharge_space(m, s, states, right)
    lf = _left_form()
    w: Counter = Counter()
    for p, _, lab, n in states:
        w[(lab[colour], lab[left]), tuple((p * lf * t.T)[0] for t in basis)] += n
    dec = decompose(w, (2, 1))

    def vec(c):
        return np.array([float(x) for x in c])

    s3 = [[vec(c), n] for (lab, c), n in dec.items() if lab == ((1, 0), (0,))]
    s3b = [[vec(c), n] for (lab, c), n in dec.items() if lab == ((0, 1), (0,))]
    d3 = [vec(c) for (lab, c), n in dec.items() if lab == ((1, 0), (1,)) for _ in range(n)]
    d3b = [vec(c) for (lab, c), n in dec.items() if lab == ((0, 1), (1,)) for _ in range(n)]
    assert len(d3) == 2 and len(d3b) == 1
    for x in s3:
        for z in s3b:
            if np.allclose(x[0] + z[0], 0):
                k = min(x[1], z[1])
                x[1] -= k
                z[1] -= k
    s3 = [x for x in s3 if x[1]]
    s3b = [x for x in s3b if x[1]]
    order = [k for k, x in enumerate(s3) for _ in range(x[1])]
    systems = []

    def ok(eqs):
        a = np.array([e[0] for e in eqs])
        b = np.array([e[1] for e in eqs])
        return (np.linalg.matrix_rank(a, tol=1e-9)
                == np.linalg.matrix_rank(np.c_[a, b], tol=1e-9))

    def dfs(i, eqs, rem, last):
        if not ok(eqs):
            return
        if i == len(order):
            systems.append(list(eqs))
            return
        start = last if i and order[i - 1] == order[i] else 0
        for j in range(start, len(s3b)):
            if rem[j]:
                rem[j] -= 1
                eqs.append((s3[order[i]][0] + s3b[j][0], 0.0))
                dfs(i + 1, eqs, rem, j)
                eqs.pop()
                rem[j] += 1

    for qd in range(2):
        e0 = [(d3[qd], 1 / 6), (d3[1 - qd] + d3b[0], 0.0)]
        for ju in range(len(s3b)):
            for jd in range(len(s3b)):
                rem = [x[1] for x in s3b]
                rem[ju] -= 1
                rem[jd] -= 1
                if min(rem) >= 0:
                    dfs(0, e0 + [(s3b[ju][0], -2 / 3), (s3b[jd][0], 1 / 3)], rem, 0)
    found = []
    ranks = [k for _, k, _ in factor_data(m, s)]
    for eqs in systems:
        a = sp.Matrix([[sp.Rational(round(float(x) * 12), 12) for x in e[0]] for e in eqs])
        b = sp.Matrix([sp.Rational(round(e[1] * 36), 36) for e in eqs])
        sol, params = a.gauss_jordan_solve(b)
        if params.rows:
            continue
        y = sum((c * t for c, t in zip(sol, basis, strict=True)), sp.zeros(1, 24))
        if y in found:
            continue
        net = charge_net(states, y, [colour, left], ranks)
        if Counter({k: v for k, v in net.items() if any(k[0][0])}) == \
                Counter({k: v for k, v in SM_FAMILY.items() if any(k[0][0])}):
            found.append(y)
    return found


# ------------------------------------------------------------------ FI term vs the SM group
#
# A supersymmetric vacuum needs D = 0 for every U(1) direction: sum_v w_v q_v = target with
# w_v = |phi_v|^2 >= 0 and target = -sign(Tr Q_A) G x_A (strings4d.z6ii_flat). If the vacuum keeps
# a set of non-abelian factors unbroken, only states with zero weight under them may get a vev
# (for these factors every such state is a singlet: fundamentals have no zero weight). An exact
# Farkas certificate z (z.q >= 0 for every allowed state, z.target < 0) proves that no such
# vacuum exists, even before non-abelian off-diagonal D-terms and F-terms are imposed.


def fi_target(m, a, sectors) -> tuple[sp.Matrix, sp.Matrix]:
    """(x_A, target): the anomalous direction (dual coordinates) and the D-flatness target."""
    from strings4d.niemeier_e6_shift import left_factor_shift, untwisted_roots
    from strings4d.z6ii_anomaly import twisted_net, untwisted_net
    from strings4d.z6ii_flat import left_handed_with_twist

    _, g1 = invariant_basis(m, 1)
    tw = twisted_net(m, a, left=left_factor_shift)
    un = untwisted_net(m, a, untwisted_roots(m))
    tot = sp.zeros(1, g1.rows)
    for src in (un, tw[1], tw[2], tw[3]):
        for q, n in src.items():
            tot += sp.Rational(round(2 * n), 2) * sp.Matrix([q])
    xa = g1.inv() * tot.T
    tr = sum(n * (sp.Matrix([q]) * xa)[0]
             for (q, _), n in left_handed_with_twist(sectors).items())
    return xa, -sp.sign(tr) * (g1 * xa)


def fi_obstruction(m, s, sectors, target, keep: tuple[str, ...], z: sp.Matrix) -> tuple:
    """(number of allowed states, min z.q over them, z.target) for a vacuum keeping the factors
    named in `keep` unbroken. The vacuum is impossible if min >= 0 and z.target < 0."""
    from strings4d.z6ii_flat import left_handed_with_twist

    cons = [x for nm, _, xs in factor_data(m, s) if nm in keep for x in xs]
    allowed = {q for (q, _), n in left_handed_with_twist(sectors).items()
               if n > 0 and any(q) and all((sp.Matrix([q]) * x)[0] == 0 for x in cons)}
    vals = [(z * sp.Matrix([q]).T)[0] for q in allowed]
    return len(allowed), min(vals), (z * target)[0]


def family_hypercharges(m, s, states, colour: int, left: int, right: int | None,
                        families: int = 1, max_systems: int = 200000) -> dict:
    """General version of hypercharge_search for any colour SU(3) and SU(2)_L among the unbroken
    factors and n families: y commutes with every non-abelian factor except `right` (None: all);
    the net coloured content under SU(3) x SU(2)_L x U(1)_Y must be n (Q, u^c, d^c). Colour
    labels are conjugated first if the net doublets are (3bar, 2). Returns {"flip": bool,
    "points": [y] (unique solutions passing the coloured check), "underdetermined": count}."""
    import numpy as np

    excl = -1 if right is None else right
    basis = hypercharge_space(m, s, states, excl)
    if not basis:
        return {"flip": False, "points": [], "underdetermined": 0, "systems": 0,
                "states": states}
    lf = _left_form()
    w: Counter = Counter()
    for p, _, lab, n in states:
        w[(lab[colour], lab[left]), tuple((p * lf * t.T)[0] for t in basis)] += n
    dec = decompose(w, (2, 1))
    nd = sum(n for (lab, _), n in dec.items() if lab == ((1, 0), (1,)))
    ndb = sum(n for (lab, _), n in dec.items() if lab == ((0, 1), (1,)))
    flip = nd < ndb
    if flip:
        dec = Counter({((tuple(reversed(lab[0])), lab[1]), c): n for (lab, c), n in dec.items()})
        states = [(p, t, [tuple(reversed(f)) if i == colour else f for i, f in enumerate(lab)], n)
                  for p, t, lab, n in states]

    def vec(c):
        return np.array([float(x) for x in c])

    def types(lab):
        return [[vec(c), n] for (lb, c), n in dec.items() if lb == lab]

    s3, s3b = types(((1, 0), (0,))), types(((0, 1), (0,)))
    d3, d3b = types(((1, 0), (1,))), types(((0, 1), (1,)))
    for a_, b_ in ((s3, s3b), (d3, d3b)):
        for x in a_:
            for z in b_:
                if np.allclose(x[0] + z[0], 0):
                    k = min(x[1], z[1])
                    x[1] -= k
                    z[1] -= k
    s3 = [x for x in s3 if x[1]]
    s3b = [x for x in s3b if x[1]]
    d3 = [x for x in d3 if x[1]]
    d3b = [x for x in d3b if x[1]]
    if sum(x[1] for x in d3) - sum(x[1] for x in d3b) != families or \
            sum(x[1] for x in s3b) - sum(x[1] for x in s3) != 2 * families:
        return {"flip": flip, "points": [], "underdetermined": 0, "wrong_count": True}
    # items to place: each (3,2) state pairs with a (3bar,2) type or is a Q; each 3bar state pairs
    # with a 3 type or is a u^c / d^c.
    items = [("d", k) for k, x in enumerate(d3) for _ in range(x[1])] + \
            [("s", k) for k, x in enumerate(s3b) for _ in range(x[1])]
    systems = []

    def ok(eqs):
        if not eqs:
            return True
        a = np.array([e[0] for e in eqs])
        b = np.array([e[1] for e in eqs])
        return (np.linalg.matrix_rank(a, tol=1e-9)
                == np.linalg.matrix_rank(np.c_[a, b], tol=1e-9))

    rem = {"d": [x[1] for x in d3b], "s": [x[1] for x in s3], "Q": families, "u": families,
           "dc": families}

    def dfs(i, eqs, last):
        if len(systems) >= max_systems or not ok(eqs):
            return
        if i == len(items):
            systems.append(list(eqs))
            return
        kind, k = items[i]
        if kind == "d":
            opts = [("d", j) for j in range(len(d3b))] + [("Q", 0)]
        else:
            opts = [("s", j) for j in range(len(s3))] + [("u", 0), ("dc", 0)]
        start = last if i and items[i - 1] == items[i] else 0
        for oi in range(start, len(opts)):
            o, j = opts[oi]
            if o in ("d", "s"):
                if not rem[o][j]:
                    continue
                rem[o][j] -= 1
                partner = (d3b if o == "d" else s3)[j][0]
                own = (d3 if kind == "d" else s3b)[k][0]
                eqs.append((own + partner, 0.0))
            else:
                if not rem[o]:
                    continue
                rem[o] -= 1
                own = (d3 if kind == "d" else s3b)[k][0]
                eqs.append((own, {"Q": 1 / 6, "u": -2 / 3, "dc": 1 / 3}[o]))
            dfs(i + 1, eqs, oi)
            eqs.pop()
            if o in ("d", "s"):
                rem[o][j] += 1
            else:
                rem[o] += 1

    dfs(0, [], 0)
    found, under = [], 0
    for eqs in systems:
        a = sp.Matrix([[sp.Rational(round(float(x) * 72), 72) for x in e[0]] for e in eqs])
        b = sp.Matrix([sp.Rational(round(e[1] * 36), 36) for e in eqs])
        sol, params = a.gauss_jordan_solve(b)
        if params.rows:
            under += 1
            continue
        y = sum((c * t for c, t in zip(sol, basis, strict=True)), sp.zeros(1, 24))
        if y not in found:
            found.append(y)
    return {"flip": flip, "points": found, "underdetermined": under,
            "systems": len(systems), "states": states}
