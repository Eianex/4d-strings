"""Front A-23: a hidden hypercharge for the Wilson-line models of front-a-21 -- what integer
charges cost, and what they cannot buy.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-23.md (R2060-...). Issue #605.

Setting: the Z6 x Z3 models of front_a21 (E8^3(a), SU(6) reading, a left-only Z3 Wilson line g
with a deep hidden part): exact gauge group SU(3)_C x SU(2)_L x U(1)_Y5 x hidden, k_Y = 5/3, but
every g-twisted state has Q + t/3 = phi.x fractional (R1924). Here the hypercharge gets a hidden
part,

    Y = Y5 + y_h,   y_h orthogonal to every unbroken root and to the SU(6) plane,

so that Q + t/3 = (phi + y_h).x and k_Y = 2|Y|^2 = 5/3 + 2|y_h|^2 (y_h is orthogonal to Y5).

The integrality question is a closest-vector problem (R2060). Let Lambda be the lattice spanned by
the weights x that must get integral charge (all massless states, or only the colourless ones).
phi_Y = phi + y_h must lie in the dual lattice Lambda*, with a fixed projection on the roots, on
the SU(6) plane and (anomaly-free Y) on the anomalous U(1) direction u_A. The solutions are an
affine sublattice x0 + Z^r L0 of Lambda*, and the cheapest Y is its shortest vector. Everything is
exact integer linear algebra (unimodular row reduction) plus a Fincke-Pohst enumeration.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Fr

import numpy as np

from strings4d import front_a3 as fa
from strings4d import front_a16 as F
from strings4d import front_a18 as G
from strings4d import front_a21 as W
from strings4d.leech import _int_row_reduce

SCALE = F.SCALE


# ================================================================ exact helpers


def q(v, den: int = 10**4) -> list[Fr]:
    """Float vector -> exact fractions (the vectors here have denominators dividing 144)."""
    out = [Fr(float(t)).limit_denominator(den) for t in v]
    assert max(abs(float(a) - float(b)) for a, b in zip(out, v, strict=True)) < 1e-9
    return out


def q_direction(v) -> list[Fr]:
    """A rational vector along the (rational) direction of a unit float vector."""
    v = np.asarray(v, float)
    return q(v / v[np.argmax(np.abs(v))])


def dot(a, b) -> Fr:
    return sum((x * y for x, y in zip(a, b, strict=True)), Fr(0))


# ================================================================ the Wilson-line models


@dataclass
class WModel:
    """An exact Z6 x Z3 model of front_a21 with everything the hypercharge search needs."""
    key: str
    av: np.ndarray                # Wilson line A (ortho coordinates)
    torsion: np.ndarray | None
    rts: np.ndarray               # unbroken roots
    grp: F.Group
    fields: list                  # front_a18.chiral_fields: [(sector, q_b, x)]
    net: Counter                  # net chiral index {label: n}
    u_a: np.ndarray | None        # anomalous U(1) direction (ambient)
    s: object = None              # namespace with .roots (front_a20 filter interface)


def base():
    """(engine, lift, shift-frame spectrum, ordered group, SU(6) frame) of front_a18.model(0)."""
    e = F.engine("E8^3/a")
    a = F.chiral_lifts(e, 1)[0]
    s = e.spectrum(a)
    grp = F.Group.of(e, s.roots)
    grp = F.Group(sorted(grp.factors, key=lambda f: (F.block_of(e, f[1]), -len(f[1]))), grp.u1)
    return e, a, s, grp, G.su6_frame(grp)


def build(e, a, av, key: str = "A", torsion=None) -> WModel:
    """Exact engine on the Z6 x Z3 model of the Wilson line av (about one minute)."""
    from types import SimpleNamespace
    m = W.exact_wilson_model(e, a, np.asarray(av, float), 3, torsion)
    rts = W.gauge_roots(m)
    grp = F.Group.of(e, rts)
    net = F.exact_total_net(m)
    an = F.anomalies(net, grp, rts)
    u_a = None if an["gs"] is None else an["gs"]["u_A"]
    return WModel(key, np.asarray(av, float), torsion, rts, grp, G.chiral_fields(m), net, u_a,
                  SimpleNamespace(roots=rts))


def state_labels(wm: WModel) -> Counter:
    """Every chiral superfield weight (full spectrum, not only the net index) as SCALE labels."""
    out: Counter = Counter()
    for _k, _qb, x in wm.fields:
        out[tuple(int(t) for t in np.rint(x * SCALE))] += 1
    return out


def colourless(x: np.ndarray, fr) -> bool:
    t = float(x @ (fr.colour[0] + 2 * fr.colour[1]))
    return round(t) % 3 == 0 and abs(float(x @ fr.colour[0])) < 1e-9 \
        and abs(float(x @ fr.colour[1])) < 1e-9


# ================================================================ R2060: the closest-vector problem


def _sp(v):
    import sympy as sp
    return [sp.Rational(Fr(t).numerator, Fr(t).denominator) for t in v]


def _fr(v) -> list[Fr]:
    import sympy as sp
    out = []
    for t in v:
        n, d = sp.fraction(sp.nsimplify(t))
        out.append(Fr(int(n), int(d)))
    return out


def equalities(wm: WModel, fr, kb: np.ndarray, anomaly_free: bool = True,
               plane: str = "su6") -> list[tuple]:
    """(w, value) with y_h.w = value: y_h orthogonal to every unbroken simple root, inside the
    left span of the lattice (kb rows), and Y.u_A = 0 for an anomaly-free Y (y_h.u_A = -Y5.u_A).
    plane='su6': also orthogonal to the whole SU(6) plane (the chain roots and X), the reading of
    the task (Y5 untouched); plane='y5': only orthogonal to Y5 (a relaxation: y_h may use X and
    the broken SU(6) Cartan directions; k_Y = 5/3 + 2|y_h|^2 still)."""
    import sympy as sp
    ws = [s for _t, simp, _p in wm.grp.factors for s in simp]
    if plane == "su6":
        ws += [fr.E[i] - fr.E[i + 1] for i in range(5)] + [fr.yx]
    else:
        ws += [fr.y5]
    out = [(q(w), Fr(0)) for w in ws]
    kbm = sp.Matrix([_sp(q(r)) for r in kb])
    for v in kbm.nullspace():                      # directions outside the left span
        out.append((_fr(list(v)), Fr(0)))
    if anomaly_free and wm.u_a is not None:
        ua = q_direction(wm.u_a)
        out.append((ua, -dot(q(fr.y5), ua)))
    return out


def coset_cvp(eqs, congr, n: int):
    """y in Q^n with y.w = v for (w, v) in eqs and y.p = beta mod 1 for (p, beta) in congr.
    Returns (centre c, rows B) such that the solutions of minimal norm are the shortest vectors
    of c + Z B after the free directions are optimised out, or None if inconsistent."""
    import sympy as sp
    e = sp.Matrix([_sp(w) for w, _v in eqs])
    ev = sp.Matrix(_sp([v for _w, v in eqs]))
    sol, params = e.gauss_jordan_solve(ev)
    yp = sol.subs({t: 0 for t in params})             # particular point
    nb = e.nullspace()                               # y = yp + N s
    nmat = sp.Matrix.hstack(*nb)                     # n x d
    d = nmat.shape[1]
    # congruences in s-space: (N^T p).s = beta - yp.p mod 1; augmented rows (N^T p | gamma)
    aug = []
    for p, beta in congr:
        pv = sp.Matrix(_sp(p))
        v = list(nmat.T * pv)
        g = sp.Rational(beta.numerator, beta.denominator) - (yp.T * pv)[0]
        aug.append(_fr(v) + _fr([g]))
    den = int(np.lcm.reduce([t.denominator for r in aug for t in r]))
    h, _u, r = _int_row_reduce([[int(t * den) for t in row] for row in aug])
    rows = [[Fr(t, den) for t in row] for row in h[:r]]
    lam, gam = [], []
    for row in rows:
        if any(row[:d]):
            lam.append(row[:d])
            gam.append(row[d])
        elif row[d].denominator != 1:
            return None                              # inconsistent: no integral Y
    # s = s0 + k D + f, D dual basis of lam (Euclidean in s-space), f orthogonal to span(lam)
    lm = sp.Matrix([_sp(x) for x in lam])
    dual = (lm * lm.T).inv() * lm                     # rows D_j with lam_i . D_j = delta_ij
    s0 = dual.T * sp.Matrix(_sp(gam))
    free = lm.nullspace()                            # f directions
    cen = yp + nmat * s0                             # n x 1, exact
    bas = (nmat * dual.T).T                          # rows: N D_j, exact
    if free:
        nf = nmat * sp.Matrix.hstack(*free)
        proj = sp.eye(n) - nf * (nf.T * nf).inv() * nf.T
        cen, bas = proj * cen, bas * proj.T
    return cen.T, bas


def shortest(c, b, extra: float = 0.0) -> list[np.ndarray]:
    """Every c + z B (z integer) with |.|^2 <= min + extra. c (1 x n) and B (r x n) are exact
    sympy matrices: B is LLL-reduced and c reduced modulo the lattice exactly (the raw centre can
    be astronomically long), then Fincke-Pohst in floats."""
    import sympy as sp
    if b.rows == 0:
        return [np.array(c.tolist(), float).ravel()]
    bl = _lll(b)
    g = bl * bl.T
    yc = g.inv() * bl * c.T                          # exact coordinates of the projection
    sh = yc.applyfunc(lambda t: t - sp.floor(t + sp.Rational(1, 2)))
    perp = c - (yc.T * bl)
    base_pt = np.array((sh.T * bl + perp).tolist(), float).ravel()
    bf = np.array(bl.tolist(), float)
    gf = bf @ bf.T
    shf = np.array(sh.tolist(), float).ravel()
    perpf = base_pt - shf @ bf
    bound = 0.25
    while not (cand := fa._short_shifted(gf, shf, bound)):
        bound *= 2
    lo = min(float((np.array(z) + shf) @ gf @ (np.array(z) + shf)) for z in cand)
    cand = fa._short_shifted(gf, shf, lo + extra + 1e-9)
    out = [(np.array(z) + shf) @ bf + perpf for z in cand]
    return sorted(out, key=lambda x: float(x @ x))


def _lll(rows):
    """LLL-reduced basis (exact sympy rows) of the exact rational rows."""
    import sympy as sp
    from sympy.polys.matrices import DomainMatrix
    d = sp.ilcm(*[sp.fraction(t)[1] for t in rows])
    ints = [[int(t * d) for t in rows.row(i)] for i in range(rows.rows)]
    red = DomainMatrix([[sp.ZZ(v) for v in r] for r in ints], (len(ints), len(ints[0])),
                       sp.ZZ).lll()
    return sp.Matrix([r for r in red.to_Matrix().tolist() if any(r)]) / d


def minimal_hypercharge(wm: WModel, fr, kb: np.ndarray, which: str = "all",
                        anomaly_free: bool = True, extra: float = 0.0,
                        plane: str = "su6") -> dict | None:
    """The cheapest Y = Y5 + y_h with integral Q + t/3 = (phi + y_h).x on the chosen chiral
    superfields ('all' of them, or only the 'colourless' ones). {'k_y': Fraction, 'ys': every Y
    with k_Y <= min + 2 extra}, or None if no such Y exists."""
    phi = q(W.charge_vector(fr))
    labels = state_labels(wm)
    xs = [np.array(lab, float) / SCALE for lab in labels]
    if which == "colourless":
        xs = [x for x in xs if colourless(x, fr)]
    congr = []
    for x in xs:
        p = [Fr(int(round(t * SCALE)), SCALE) for t in x]
        congr.append((p, -dot(phi, p)))
    co = coset_cvp(equalities(wm, fr, kb, anomaly_free, plane), congr, len(phi))
    if co is None:
        return None
    sols = shortest(*co, extra)
    ys = [fr.y5 + y for y in sols]
    return {"k_y": exact_ky(ys[0]), "ys": ys, "y_h": sols}


def exact_ky(y: np.ndarray) -> Fr:
    """k_Y = 2|Y|^2 as a fraction with denominator 3 (asserted: R2061 says it is 4n - 7/3)."""
    k = Fr(round(6 * float(y @ y)), 3)
    assert abs(float(k) - 2 * float(y @ y)) < 1e-7, float(2 * y @ y)
    return k


# ================================================================ R2061-: what Y buys


def doublet_index(net: Counter, fr) -> int:
    """Net number of (3, 2) minus (3bar, 2) multiplets of SU(3)_C x SU(2)_L: independent of Y."""
    a1, a2 = fr.colour
    n = Counter()
    for lab, k in net.items():
        x = np.array(lab, float) / SCALE
        if round(float(x @ fr.b)) != 1:
            continue
        n[round(float(x @ (a1 + 2 * a2))) % 3] += k
    return (n[1] - n[2]) // 3


def fractional_colourless(wm: WModel, fr, y: np.ndarray) -> int:
    """Colourless chiral superfields (full spectrum) with non-integral Q = T3 + Y."""
    out = 0
    for _k, _qb, x in wm.fields:
        if not colourless(x, fr):
            continue
        qv = float(x @ y) + float(x @ fr.b) / 2
        out += abs(qv - round(qv)) > 1e-6
    return out


def sm_count(wm: WModel, fr, y: np.ndarray) -> Counter:
    return G.sm_net(wm.net, y, fr)


# ================================================================ more exact models


def sample_lines(e, s, fr, kb: np.ndarray, count: int, seed: int = 0, tries: int = 4000) -> list:
    """Z3 Wilson lines A = A1 + A_r (A1 in E8_1/3 breaking SU(6) to SU(3) x SU(2) x U(1)^2 by
    projection, A_r in K_rest/3, K = E8_1 + K_rest) that are consistent (3A^2 even, 6A.V
    integral) and give the visible group exactly SU(3)_C x SU(2)_L x U(1)_Y5 (front_a21.sm_exact).
    Distinct (A1 class, A_r norm) pairs, seeded."""
    if count <= 0:
        return []
    rng = np.random.default_rng(seed)
    lo, hi = e.blocks[1]
    e8 = W.e8_block_basis(e)
    pe8 = e8.T @ np.linalg.solve(e8 @ e8.T, e8)
    rts1 = np.array([r for r in e.roots if np.all(np.abs(np.delete(r, range(lo, hi))) < 1e-9)])
    keep_v = np.abs(rts1 @ s.v - np.rint(rts1 @ s.v)) < 1e-9
    vis = []
    for a_vec in W.classes_mod(e8, 3):
        x = rts1 @ a_vec
        keep = rts1[keep_v & (np.abs(x - np.rint(x)) < 1e-9)]
        if all(W.sm_clean(keep, fr)) and len(keep) == 2 * (3 + 1 + 1):
            vis.append(a_vec)
    out, seen = [], set()
    for _ in range(tries):
        a1 = vis[rng.integers(len(vis))]
        lam = rng.integers(-2, 3, size=kb.shape[0]) @ kb
        ar = (lam - pe8 @ lam) / 3
        av = a1 + ar
        if not W.consistent(av, s.v, 3):
            continue
        key = (tuple(np.rint(a1 * 36).astype(int)), round(float(ar @ ar) * 9))
        if key in seen:
            continue
        rts = W.full_roots(kb, s.v, av, 3)
        if not W.sm_exact(rts, fr):
            continue
        seen.add(key)
        out.append(av)
        if len(out) == count:
            break
    return out


def wilson_lattice_generators(kb: np.ndarray, av: np.ndarray) -> list[list[Fr]]:
    """Generators (exact rows) of K_A = {lam + m A : lam in K, A.lam + m A^2/2 in Z}, the left
    part of Gamma_A (front_a21.R1921), K spanned by the rows of kb."""
    rows = [q(r) for r in kb] + [q(av)]
    a = q(av)
    f = [dot(a, r) for r in rows[:-1]] + [dot(a, a) / 2]
    den = int(np.lcm.reduce([t.denominator for t in f]))
    col = [[int(t * den)] for t in f] + [[den]]
    _h, u, r = _int_row_reduce(col)
    out = []
    for ker in u[r:]:
        c = ker[:-1]
        out.append([sum((ci * rows[i][j] for i, ci in enumerate(c)), Fr(0))
                    for j in range(len(a))])
    return out


def lattice_hypercharge(fr, kb: np.ndarray, av: np.ndarray, v: np.ndarray, roots: np.ndarray,
                        plane: str = "su6", u_a=None, extra: float = 0.0) -> dict | None:
    """The engine-free version of minimal_hypercharge: Q + t/3 integral on every left momentum of
    Gamma_A, i.e. on P_L(Gamma_A) = K_A* (massive winding states included), and on K_A* + V (the
    theta sector); roots = the unbroken roots (front_a21.full_roots). Then phi_Y lies in
    K_A** = K_A, an even lattice (R2061). Fast (seconds)."""
    from types import SimpleNamespace
    phi = q(W.charge_vector(fr))
    gens = dual_rows(wilson_lattice_generators(kb, av)) + [q(v)]
    congr = [(g, -dot(phi, g)) for g in gens]
    wm = SimpleNamespace(grp=F.Group.of(_engine_for(kb), roots), u_a=u_a)
    co = coset_cvp(equalities(wm, fr, kb, u_a is not None, plane), congr, len(phi))
    if co is None:
        return None
    sols = shortest(*co, extra)
    ys = [fr.y5 + y for y in sols]
    return {"k_y": exact_ky(ys[0]), "ys": ys}


def dual_rows(gens: list[list[Fr]]) -> list[list[Fr]]:
    """A basis of the dual (in their span) of the lattice generated by the exact rows gens."""
    import sympy as sp
    den = int(np.lcm.reduce([t.denominator for r in gens for t in r]))
    h, _u, r = _int_row_reduce([[int(t * den) for t in row] for row in gens])
    bm = sp.Matrix([[sp.Rational(t, den) for t in row] for row in h[:r]])
    dm = (bm * bm.T).inv() * bm
    return [_fr(row) for row in dm.tolist()]


_ENGINE = {}


def _engine_for(kb):
    if "e" not in _ENGINE:
        _ENGINE["e"] = F.engine("E8^3/a")
    return _ENGINE["e"]


# ================================================================ R2061: the theorem


def phi_norm_formula(fr, y: np.ndarray) -> tuple[float, float]:
    """(k_Y, 2 |phi_Y|^2 - 7/3) for Y orthogonal to the SM roots: equal, because phi_Y = c + Y
    with c = b/2 + (a1 + 2 a2)/3 in the SM root span and |c|^2 = 1/2 + 2/3 = 7/6."""
    c = W.charge_vector(fr) - fr.y5
    phi_y = c + y
    return float(2 * y @ y), float(2 * phi_y @ phi_y - 7 / 3)


def x_vector(fr, y: np.ndarray) -> np.ndarray:
    """r_X(Y) = a1 + a2 - phi_Y: for k_Y = 5/3 a norm-2 lattice vector with the charges of the
    SU(5) X boson, (3, 2)_{-5/6} (R2061)."""
    a1, a2 = fr.colour
    return a1 + a2 - (W.charge_vector(fr) - fr.y5 + y)


def allowed_ky(n_max: int = 4) -> list[Fr]:
    """k_Y = 2|phi_Y|^2 - 7/3 with |phi_Y|^2 = 2, 4, 6, ...: 5/3, 17/3, 29/3, 41/3, ..."""
    return [Fr(4 * n) - Fr(7, 3) for n in range(1, n_max + 1)]


# ================================================================ R2062: what the hidden Y buys


def u1_breaking(wm: WModel, fr, y: np.ndarray, time_limit: float = 60.0) -> dict:
    """Can SM-singlet vevs with Y = 0 break every U(1) except Y, D-flatly (Cartan D-terms of every
    factor, FI along u_A of either sign) and F-flatly at cubic order (stringent: no two vevs in
    one allowed cubic term)? Necessary test: the union of the fields that can sit in *some*
    D + F-flat support must span the U(1) space orthogonal to Y; then one MILP looks for a
    single support that does it. Returns the ranks and the verdict."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    hr = np.array([fr.colour[0], fr.colour[1], fr.colour[0] + fr.colour[1], fr.b])
    keys = {(k, qb, G._key(x)) for k, qb, x in wm.fields}
    cand = []
    for i, (k, qb, x) in enumerate(wm.fields):
        if np.any(np.abs(hr @ x) > 1e-9) or abs(float(x @ y)) > 1e-9:
            continue
        if any((k, qb, G._key(x + s * r)) in keys for r in hr for s in (1, -1)):
            continue
        cand.append(i)
    u = wm.grp.u1
    yu = u @ y
    need = u.shape[0] - (1 if np.linalg.norm(yu) > 1e-9 else 0)
    if not cand:
        return {"candidates": 0, "need": need, "reachable_rank": 0, "found_rank": 0, "ok": False}
    xs = np.array([wm.fields[i][2] for i in cand])
    nc = len(cand)
    bad = G.bad_pairs(wm, cand)
    pos = {c: j for j, c in enumerate(cand)}
    u_a = np.zeros(xs.shape[1]) if wm.u_a is None else wm.u_a

    def solve(weights, force=None):
        nv = 2 * nc + 1
        cons = []
        aeq = np.zeros((xs.shape[1], nv))
        aeq[:, :nc], aeq[:, 2 * nc] = xs.T, -u_a
        cons.append(LinearConstraint(aeq, 0, 0))
        link = np.zeros((nc, nv))
        link[:, :nc], link[:, nc:2 * nc] = np.eye(nc), -np.eye(nc)
        cons.append(LinearConstraint(link, -np.inf, 0))
        link2 = np.zeros((nc, nv))
        link2[:, :nc], link2[:, nc:2 * nc] = -np.eye(nc), 1e-2 * np.eye(nc)
        cons.append(LinearConstraint(link2, -np.inf, 0))
        for i, j in bad:
            r = np.zeros(nv)
            r[nc + pos[i]] += 1
            r[nc + pos[j]] += 1
            cons.append(LinearConstraint(r.reshape(1, -1), -np.inf, 1))
        lo = np.r_[np.zeros(2 * nc), -1e3]
        hi = np.r_[np.ones(2 * nc), 1e3]
        if force is not None:
            lo[nc + force] = 1
        c = np.zeros(nv)
        c[nc:2 * nc] = -np.asarray(weights)
        res = milp(c, constraints=cons, bounds=Bounds(lo, hi),
                   integrality=np.r_[np.zeros(nc), np.ones(nc), 0],
                   options={"time_limit": time_limit})
        if res.x is None or res.status != 0:
            return None
        return [j for j in range(nc) if res.x[nc + j] > 0.5]

    reach = set()
    for j in range(nc):
        if j in reach:
            continue
        sup = solve(np.zeros(nc), force=j)
        if sup is not None:
            reach |= set(sup)
    rank = lambda idx: (np.linalg.matrix_rank(xs[sorted(idx)] @ u.T, tol=1e-9)  # noqa: E731
                        if idx else 0)
    best = solve(np.ones(nc))
    return {"candidates": nc, "bad_pairs": len(bad), "need": need,
            "reachable_rank": rank(reach), "found_rank": rank(best or []),
            "ok": bool(best) and rank(best) >= need}


def coupling_test(k_y: float) -> dict:
    """One-loop sin^2 theta_W(M_Z) (front_a19.sin2_one_loop, no extra light states, measured
    0.2312) with and without superpartners, and the threshold needed (front_a19.threshold_needed,
    alpha^-1 units; None = not even with 60)."""
    from strings4d import front_a19 as a19
    return {"sin2_sm": a19.sin2_one_loop(k_y, susy=False),
            "sin2_mssm": a19.sin2_one_loop(k_y, susy=True),
            "delta_sm": a19.threshold_needed(k_y, {}, 0, False),
            "delta_mssm": a19.threshold_needed(k_y, {}, 0, True)}


# The three-family line (sample_lines(seed=1)[9]): visible part with SU(6) coefficients
# (5, -13, 5, 11, -7, -1)/18 (phases: colour, weak, sixth all different), |A1|^2 = 4/3; hidden part
# |A_r|^2 = 10; |A|^2 = 34/3, no torsion. Exact model: N = 1, no tachyons, group
# SU(3)_C x SU(2)^6 x U(1)^14 with one anomalous U(1) (universal Green-Schwarz); Y-blind doublet
# index 3; at k_Y = 17/3 exactly three net SM families (R2062).
MODEL_B = tuple(Fr(x) for x in (
    "-1/6", "1/6", "-1/6", "-1/2", "1/2", "1/2", "-1/6", "-5/6",
    "0", "1", "-1/3", "-1/3", "0", "1/3", "0", "0",
    "-4/3", "-2", "1/3", "1", "1", "-2/3", "0", "-1/3"))


def in_lattice(kb: np.ndarray, x: np.ndarray) -> bool:
    """x in the Z-span of the rows of kb (kb of full row rank)."""
    c = np.linalg.lstsq(kb.T, x, rcond=None)[0]
    return bool(np.allclose(c, np.rint(c), atol=1e-8) and np.allclose(np.rint(c) @ kb, x))
