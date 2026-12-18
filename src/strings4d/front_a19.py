"""Front A-19: the structural reason for the k_Y wall of the 3A2 readings, the GUT-like reading
that evades it, and an honest statement of the running comparison.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-19.md (R1860-...). Issue #605.

Setting as in front_a16 / front_a17: N(E8^3)(a) and N(D10E7^2)(a), Z6-II on the right, shift
frame. A *product reading* puts colour C and the weak SU(3) W in two A2 factors of the
3A2-twisted E block (SU(2)_L = one root b of W); Y = y.p with k_Y = 2 |y|^2 (5/3 for SU(5)).

The decomposition behind the wall (R1860): y = y_W + y_U + y_H with y_W in the Cartan of W,
y_U in the *rootless plane* (orthogonal to every unbroken root) and y_H on the other factors.
The untwisted quark doublet Q is a tri-fundamental (3, 3bar, 3_F) of three A2 factors: its
weight has norm 2 = 3 x 2/3, so its rootless projection is 0 and Y(Q) = 1/6 must come from
W alone. That fixes y_W: 2 |y_W|^2 = 1/3 exactly. Every other SM field then gets
Y - y_W.p from the rootless plane, where its projection is short (2 - 2/3 - 2/3 = 2/3 for the
1/6-sector bifundamentals), so k_Y - 1/3 = 2 |y_U|^2 + 2 |y_H|^2 >= 2 c^T G^+ c with G the
Gram matrix of the rootless projections of the SM fields and c their rootless charges.

``family_gram`` extracts those projections for the 1/6 sector of E8^3(a): three copies of
three types (colour antitriplets q_i, W-triplets l_i, F-triplets f_i), with a Z3-circulant
Gram (R1861). ``ky_from_gram`` reproduces all nine anomaly-free 3-family hypercharges from the
six vectors q_i, l_i alone and ``ky_closed_form`` gives them in closed form.
"""

from __future__ import annotations

import cmath
import itertools
from collections import Counter
from fractions import Fraction as Fr

import numpy as np

from strings4d import front_a9 as a9
from strings4d import front_a14 as a14
from strings4d import front_a16 as F
from strings4d import front_a17 as G

SCALE = a9.SCALE


def frac(v: float, den: int = 1000) -> Fr:
    return Fr(float(v)).limit_denominator(den)


# ================================================================ R1860: the split of y


def rootless_projector(roots: np.ndarray) -> np.ndarray:
    """Projector on the rootless plane (orthogonal complement of the span of the roots)."""
    p = a14._span_projector(np.asarray(roots, float))
    return np.eye(p.shape[0]) - p


def ky_split(y: np.ndarray, grp, roots: np.ndarray, wi: int) -> dict:
    """k_Y = 2|y|^2 split into the weak factor W, the rootless plane U and the other factors H
    (exact fractions)."""
    pw = grp.factors[wi][2]
    pu = rootless_projector(roots)
    yw, yu = pw @ y, pu @ y
    yh = y - yw - yu
    return {"kY": frac(2 * y @ y), "W": frac(2 * yw @ yw), "U": frac(2 * yu @ yu),
            "H": frac(2 * yh @ yh)}


def forced_weak_part() -> Fr:
    """2 |y_W|^2 forced by Y(Q) = 1/6 when the rootless projection of Q vanishes (paper proof,
    checked here on the A2 root system): y_W is in the Cartan of W and orthogonal to the SU(2)
    root b, so y_W = lam t (t the direction of T); the doublet weights of the fundamental have
    t-component of norm 1/6, so lam^2 / 6 = 1/36 and 2 |y_W|^2 = 1/3."""
    a1 = np.array([1.0, -1.0, 0.0])
    a2 = np.array([0.0, 1.0, -1.0])
    b = a1                                            # SU(2) root
    t = np.array([1.0, 1.0, -2.0])                    # commutes with b, traceless
    t /= np.linalg.norm(t)
    w = np.array([2.0, -1.0, -1.0]) / 3                # a doublet weight of the 3 (x.b = 1)
    assert abs(w @ b - 1) < 1e-12 and abs(w @ a1 - 1) < 1e-12 and abs(w @ a2) < 1e-12
    c = w @ t                                          # |c|^2 = 1/6
    yw = (1 / 6) / c * t                               # y_W . w = 1/6
    return frac(2 * yw @ yw)


def field_norms(e, s, grp, ci: int, wi: int, y: np.ndarray) -> list[dict]:
    """For every net state carrying hypercharge: SM label, sectors, |p_U|^2 (rootless norm), the
    rootless charge c_U = y_U.p and the single-field bound 1/3 + 2 c_U^2 / |p_U|^2 (Cauchy-
    Schwarz in the rootless plane)."""
    fac = grp.factors
    sc, sw = fac[ci][1], fac[wi][1]
    b = sw[0]
    pu = rootless_projector(s.roots)
    yu = pu @ y
    sec: dict = {}
    for k, cnt in s.net.items():
        for lab in cnt:
            sec.setdefault(lab, set()).add(k)
    tq = None
    rows: dict = {}
    tot = a14.total_net(s)
    for lab, m in tot.items():
        p = np.array(lab, float) / SCALE
        t = int(round(float(p @ (sc[0] + 2 * sc[1])))) % 3
        xb = int(round(float(p @ b)))
        if xb < 0:
            continue
        yy = frac(p @ y, 144)
        if yy == 0:
            continue
        if xb == 1 and t and yy == Fr(1, 6):
            tq = t
        nu = frac(p @ pu @ p, 144)
        cu = frac(yu @ p, 144)
        key = (t, xb, yy, cu, nu, tuple(sorted(sec.get(lab, ()))))
        rows[key] = rows.get(key, 0) + m
    out = []
    for (t, xb, yy, cu, nu, se), m in sorted(rows.items(), key=lambda kv: str(kv[0])):
        col = {0: "1", tq: "3"}.get(t, "3b") if tq else str(t)
        out.append({"colour": col, "doublet": xb == 1, "Y": yy, "cU": cu, "nU": nu,
                    "sectors": se, "states": m,
                    "bound": (Fr(1, 3) + 2 * cu * cu / nu) if nu else None})
    return out


# ================================================================ R1861: the family Gram


def family_gram(s, grp, ci: int, wi: int) -> dict:
    """The rootless projections of the 1/6-sector (theta) states, one per (type, copy): 'q'
    (colour-charged), 'l' (W-charged), 'f' (the rest). Returns {'q', 'l', 'f': arrays (3, d)}
    ordered so that q_i.l_j depends only on j - i mod 3 (Z3-circulant), plus the parameters
    n = |v|^2, m (same type, different copy), g = (g0, g1, g2) with q_i.l_{i+d} = g_d, and
    'circulant' (whether such an order exists)."""
    pu = rootless_projector(s.roots)
    pc, pw = grp.factors[ci][2], grp.factors[wi][2]
    groups: dict = {}
    for lab in s.net[1]:
        p = np.array(lab, float) / SCALE
        u = pu @ p
        typ = "q" if np.linalg.norm(pc @ p) > 1e-9 else ("l" if np.linalg.norm(pw @ p) > 1e-9
                                                        else "f")
        groups.setdefault((typ, a14._key(u)), u)
    vec = {t: [v for (tt, _k), v in sorted(groups.items()) if tt == t] for t in "qlf"}
    q = np.array(vec["q"])
    best = None
    for perm in itertools.permutations(range(len(vec["l"]))):
        lv = np.array([vec["l"][i] for i in perm])
        cross = q @ lv.T
        g = [cross[0, d % 3] for d in range(3)]
        if len(q) == 3 and all(abs(cross[i, (i + d) % 3] - g[d]) < 1e-9
                               for i in range(3) for d in range(3)):
            best = (lv, g)
            break
    gq = q @ q.T
    out = {"q": q, "l": best[0] if best else np.array(vec["l"]), "f": np.array(vec["f"]),
           "circulant": best is not None, "n": frac(gq[0, 0]), "m": frac(gq[0, 1])}
    if best:
        out["g"] = tuple(frac(x) for x in best[1])
    return out


def ky_from_gram(q: np.ndarray, lv: np.ndarray, weak: Fr = Fr(1, 3)) -> Counter:
    """k_Y = weak + 2 min |y_U|^2 for every assignment of Standard-Model charges to the six
    rootless vectors: the colour antitriplets get (u^c, d^c, d^c) -> c = (-2/3, 1/3, 1/3) in
    some order; the W-triplets get c = -1/3 (doublet L, singlet nu^c) or 2/3 (doublet H_u-like,
    singlet e^c), with exactly one 2/3 (3 net L and 3 net e^c). Counter {k_Y: assignments}."""
    mat = np.vstack([q, lv])
    out = Counter()
    for i0, j0 in itertools.product(range(3), range(3)):
        c = [Fr(1, 3) - (1 if i == i0 else 0) for i in range(3)] + [
            Fr(-1, 3) + (1 if j == j0 else 0) for j in range(3)]
        cf = np.array([float(x) for x in c])
        yu = np.linalg.lstsq(mat, cf, rcond=None)[0]
        assert np.allclose(mat @ yu, cf, atol=1e-9)
        out[weak + 2 * frac(yu @ yu)] += 1
    return out


def ky_closed_form(n: Fr, m: Fr, g: tuple, d: int) -> Fr:
    """Closed form of ky_from_gram for a Z3-circulant Gram (Fourier modes k = 1, 2): with
    lam = n - m = |q_i - q_j|^2 / 2 and mu = g0 + g1 w + g2 w^2 (w = e^{2 pi i/3}),
    k_Y = 1/3 + (8/3) (lam + Re(mu w^-d)) / (lam^2 - |mu|^2), d = j0 - i0 mod 3 the offset
    between the u^c copy and the e^c copy."""
    w = cmath.exp(2j * cmath.pi / 3)
    lam = float(n - m)
    mu = float(g[0]) + float(g[1]) * w + float(g[2]) * w * w
    val = 1 / 3 + 8 / 3 * (lam + (mu * w ** (-d)).real) / (lam * lam - abs(mu) ** 2)
    return frac(val)


def three_copy_bound(delta: Fr) -> Fr:
    """Quarks alone: three copies with |q_i|^2 = n, |q_i - q_j|^2 = delta and charges
    (-2/3, 1/3, 1/3) (orthogonal to (1,1,1)) need |y_U|^2 >= |c|^2 / (n - m) = 4 / (3 delta),
    so k_Y >= 1/3 + 8 / (3 delta): 29/15 for delta = 5/3 (R1556), 5/3 only for delta = 2."""
    return Fr(1, 3) + Fr(8, 3) / delta


# ================================================================ R1862: GUT-like readings


def colour_in_factor_readings(e, s, grp) -> list[dict]:
    """Readings with colour = two adjacent simple roots of any A_n factor (n >= 2) and SU(2) =
    any root orthogonal to them (also inside the same factor): those with |net Q| = 3, with the
    anomaly-free 3-family hypercharges (k_Y, and 2|y|^2 per factor)."""
    fac = grp.factors
    tot = a14.total_net(s)
    rts = np.array(s.roots, float)
    out = []
    for ci, (tc, sc, _pc) in enumerate(fac):
        if not tc.startswith("A") or len(sc) < 2:
            continue
        for j in range(len(sc) - 1):
            a1, a2 = sc[j], sc[j + 1]
            seen = set()
            for b in rts:
                if abs(b @ a1) > 1e-9 or abs(b @ a2) > 1e-9 or a14._key(-b) in seen:
                    continue
                seen.add(a14._key(b))
                try:
                    t = a14.sm_table(tot, (a1, a2), b)
                except AssertionError:
                    continue
                nq = t.get(("3", "d"), 0) - t.get(("3b", "d"), 0)
                if abs(nq) != 3:
                    continue
                wf = next(i for i, f in enumerate(fac) if np.linalg.norm(f[2] @ b) > 1e-9)
                good = F.good_hypercharges(e, s, (a1, a2), b)
                f3 = [x for x in good if a14.sm_net_families(x["charges"]) == G.SM3]
                out.append({"ci": ci, "j": j, "wi": wf, "types": (tc, fac[wf][0]),
                            "colour": (a1, a2), "b": b, "ys": [x["y"] for x in f3],
                            "kY": sorted(x["kY"] for x in f3),
                            "parts": [[frac(2 * (pr @ x["y"]) @ (pr @ x["y"]))
                                       for _t, _s, pr in fac] for x in f3]})
    return out


def su6_singlet_directions(a: Fr = Fr(0)) -> list[frozenset]:
    """Level one: the matter of an SU(6) factor sits in Lambda^k 6 (minuscule). With
    H = SU(3)_C x SU(2)_L on (123)(45) and Y = Y_5 + a X (Y_5 = diag(-1/3^3, 1/2^2, 0),
    X = diag(1^5, -5)), list the weight vectors e_S (S a subset of {1..6}) that are H-singlets
    with Y = 0: the only directions a vev may take without breaking H x U(1)_Y."""
    y5 = [Fr(-1, 3)] * 3 + [Fr(1, 2)] * 2 + [Fr(0)]
    xx = [Fr(1)] * 5 + [Fr(-5)]
    out = []
    for k in range(7):
        for sub in itertools.combinations(range(6), k):
            s = set(sub)
            if len(s & {0, 1, 2}) not in (0, 3) or len(s & {3, 4}) not in (0, 2):
                continue
            if sum(y5[i] + a * xx[i] for i in s) == 0:
                out.append(frozenset(s))
    return out


def su5_invariant(sub: frozenset) -> bool:
    """e_S is SU(5)-invariant (SU(5) on 1..5) iff S contains none or all of 1..5."""
    return len(sub & {0, 1, 2, 3, 4}) in (0, 5)


# ================================================================ R1863: running, honestly


def sin2_tree(k_y: Fr) -> Fr:
    """sin^2 theta_W at the string scale with k_2 = 1: g_Y^2 k_Y = g_2^2 => 1 / (1 + k_Y)."""
    return 1 / (1 + k_y)


def sin2_one_loop(k_y: float, susy: bool = False, m_string: float | None = None) -> float:
    """One-loop sin^2 theta_W(M_Z) from string unification with alpha_em(M_Z) fixed and no
    extra states: sin^2 = 1/(1+k_Y) + L (k_Y b_2 - b_Y) / ((1+k_Y) alpha_em^-1), L =
    ln(M_s/M_Z)/2 pi (MSSM from M_Z for simplicity when susy)."""
    from strings4d import core_sixtyfour as c64
    ms = m_string or c64.KAPLUNOVSKY * 0.7
    ll = np.log(ms / c64.M_Z) / (2 * np.pi)
    by, b2, _b3 = c64.B_MSSM if susy else c64.B_SM
    return 1 / (1 + k_y) + ll * (k_y * b2 - by) / ((1 + k_y) * c64.ALPHA_EM_INV)


def threshold_needed(k_y: float, menu: dict, counts, susy: bool, hi: float = 60.0,
                     steps: int = 12, grid: int = 120) -> float | None:
    """Smallest |delta| (string thresholds + two-loop terms, alpha^-1 units, core-64 LP) for
    which k_Y fits the measured couplings, by bisection; None if not even with delta = hi."""
    from strings4d import core_sixtyfour as c64

    def fits(d):
        r = c64.ky_interval(menu, counts, susy=susy, delta=d, grid=grid)
        return r is not None and r[0] - 1e-9 <= k_y <= r[1] + 1e-9
    if fits(0.0):
        return 0.0
    if not fits(hi):
        return None
    lo = 0.0
    for _ in range(steps):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if fits(mid) else (mid, hi)
    return hi


OWN_VL = {"D": (3, 1, Fr(-1, 3)), "L": (1, 2, Fr(-1, 2)), "E": (1, 1, Fr(1))}
OWN_COUNTS = {"D": 5, "L": 4, "E": 26}


def threshold_table(k_y: float = 11 / 3) -> dict:
    """threshold_needed for k_Y with: SM, MSSM, SM / MSSM + the models' own D, L, E pairs (R1784),
    SM / MSSM + up to 3 generic vector-like Q, U, D, L, E (core-64 menus)."""
    from strings4d import core_sixtyfour as c64
    own_vl = {k: (*v, "vl") for k, v in OWN_VL.items()}
    own_cp = {k: (*v, "chiral_pair") for k, v in OWN_VL.items()}
    rows = {"SM": ({}, 0, False), "MSSM": ({}, 0, True),
            "SM + own VL": (own_vl, OWN_COUNTS, False),
            "MSSM + own VL": (own_cp, OWN_COUNTS, True),
            "SM + generic VL": (c64.MENU_VL, 3, False),
            "MSSM + generic VL": (c64.MENU_SUSY, 3, True)}
    return {k: threshold_needed(k_y, m, n, su) for k, (m, n, su) in rows.items()}
