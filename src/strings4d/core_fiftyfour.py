"""core-54 (R890-): moduli-dependent one-loop string thresholds of P47 (the N = 2 sectors of
Z6-II with the Wilson lines W5, W6), and the field-theory threshold of the diagonal breaking
SU(5)_a x SU(5)_b -> SM.

Author: opus-5.5-high (2026-12-17), task #130. Note: notes/core-54.md.

Part 1. N = 2 sectors (Dixon-Kaplunovsky-Louis, Nucl. Phys. B355 (1991) 649; for Z_N with
N = 2 planes, Mayr-Stieberger). Twist v = (1, 2, -3)/6: theta^2 = (1/3, 2/3, -1) fixes plane 3
(subgroup <theta^2> = Z3, weight |G_i| / |G| = 1/2; plane 3 is rotated by -1 under theta, so
T3 and U3 are free), theta^3 = (1/2, 1, -3/2) fixes plane 2 (<theta^3> = Z2, weight 1/3;
U2 = rho is fixed by the order-3 rotation). For each subgroup we build the massless spectrum
of the N = 2 theory T4/G_i x T2 in N = 1 language, reusing the P47 sector machinery of
core_fortyseven:

  * untwisted vectors: roots x of D16 (480) with x.(m V) in Z (m = 2, 3), plus the 16 Cartan
    currents; each comes with its adjoint chiral (the chiral of the fixed plane), so a vector
    multiplet counts -3 + 1 = -2 times Tr Q^2;
  * untwisted hypers: roots x with phase x.(m V) - q.(m v) = 0 mod 1 for q in the two rotated
    planes;
  * twisted: all massless left x right states of the sectors theta^2, theta^4 (resp. theta^3)
    with the fixed-point classes of core_fortyseven.Model.classes; the projection by the
    generator of G_i is automatic (checked: no massless state fails it), and each state appears
    at every fixed point of the rotated plane 1: 3 (theta^2) or 4 (theta^3).

Wilson lines. W5, W6 lie in plane 3. For <theta^3> plane 3 is rotated, so they are discrete
Wilson lines of T4/Z2 and project the untwisted states (x.W5, x.W6 in Z). For <theta^2> plane 3
is the fixed torus: the Wilson lines are moduli of the N = 2 theory, they do not project, they
shift the Kaluza-Klein momenta of each state by chi = (x.W5 - V_g.W5 / 2, x.W6 - V_g.W6 / 2)
mod 1 (core_fortyseven's translation phase). Only the class chi = (0, 0) holds massless N = 2
states; the others are massive BPS towers with half-integer momenta. The threshold is

  Delta_a = - sum_sectors w_i [ b_a^(0) log(T2 |eta(T)|^4 U2 |eta(U)|^4) + sum_{chi != 0}
            b_a^chi F_chi(T, U) ] + universal,

with F_chi finite, modular for a congruence subgroup and not evaluated here; at large Im T every
class grows like (pi/3) Im T (the zero-orbit of the Poisson-resummed lattice sum does not see
the momentum shift), so the large-volume slope is fixed by sum_chi b_a^chi.

Check: in each N = 2 theory n_H - n_V = 244 (6D gravitational anomaly, heterotic n_T = 1),
with the neutral untwisted moduli of K3 (2 hypers for T4/Z3, 4 for T4/Z2) added by hand.

Normalisation. Generators Q with Q.Q = k / 2 (level k): an SU(5)_a / SU(5)_b / SU(3) Cartan
generator alpha / 2 (k = 1), colour and SU(2)_L of the diagonal SU(5)_2 (k = 2) and Y (k_Y =
10/3, Q.Q = 5/3). Then b = -2 sum_vectors (x.Q)^2 + sum_chirals mult (x.Q)^2 and the
threshold that enters alpha_i^-1 = k_i alpha_string^-1 + Delta_i / 4 pi is Delta_i ~ b_i, so
the non-universal quantity is b_i / k_i.

Part 2. Field-theory threshold of SU(5)_a x SU(5)_b -> SU(3) x SU(2) x U(1)_Y by the
bifundamental vevs Phi = Phi-bar = diag(v3, v3, v3, v2, v2) (core-48), with the heavy pieces of
core_fortynine.product_group_pieces (vectors with their Goldstones -(7/2) T(R), physical Phi
scalars at the scale of their vector, times a factor `f`). Two-loop SM running
(core_fiftytwo.trajectory) up to the heaviest state mu; one-loop matching
alpha_i^-1(SM-run, mu) = alpha_X^-1 + T_i, T_i = - sum_h b_i^h / (2 pi) ln(M_h / mu).
"""

from __future__ import annotations

import cmath
import math
from collections import defaultdict
from fractions import Fraction as Fr
from functools import cache

import numpy as np

from strings4d import core_fiftytwo as c52
from strings4d import core_fortyeight as c48
from strings4d import core_fortynine as c49
from strings4d import core_fortyseven as c47
from strings4d import core_fortysix as c46

dot, frac = c46.dot, c46.frac
P47 = c48.P47
TWIST = c46.TWIST

# N = 2 subgroups: generator power m -> (fixed plane, weight |G_i|/|G|, twisted sectors,
# plane-1 fixed points per class, neutral untwisted K3 hypers)
SECTORS = {
    2: {"plane": 3, "weight": Fr(1, 2), "twisted": (2, 4), "fp1": 3, "neutral": 2},
    3: {"plane": 2, "weight": Fr(1, 3), "twisted": (3,), "fp1": 4, "neutral": 4},
}
ZERO_CHI = (Fr(0), Fr(0))


def _chi(model: c47.Model, x, vg=None) -> tuple:
    vg = vg if vg is not None else c47.ZERO16
    return tuple(frac(dot(x, t) - dot(vg, t) / 2) for t in (model.W5, model.W6))


def n2_spectrum(m: int, model: c47.Model = P47) -> dict:
    """Massless spectrum (in N = 1 language) of the N = 2 theory of the subgroup <theta^m>.
    Returns {'vectors': [(root, chi)], 'chirals': [(weight, mult, chi, sector)],
    'failed_projection': n, 'n_V': dim G_6D, 'n_H': hypers incl. neutral K3 moduli}."""
    sec = SECTORS[m]
    S, t = c47.scal(m, model.V), c47.scal(m, TWIST)
    wl_project = m == 3       # plane 3 rotated by theta^3: W5, W6 discrete
    roots = c46.roots(model.lattice)

    def wl_ok(x):
        return not wl_project or all(dot(x, w).denominator == 1 for w in (model.W5, model.W6))

    vectors = [(x, ZERO_CHI if wl_project else _chi(model, x))
               for x in roots if not frac(dot(x, S)) and wl_ok(x)]
    chirals = []
    for x in roots:
        if not wl_ok(x):
            continue
        for qs in c46.right_states(0):
            if len(set(qs[1:])) == 1:
                continue                       # gaugino
            if c46.untwisted_plane(qs) == sec["plane"]:
                continue                       # adjoint chiral: part of the vector multiplet
            if frac(dot(x, S) - dot(qs, t)):
                continue
            chirals.append((x, 1, ZERO_CHI if wl_project else _chi(model, x), 0))
    failed = 0
    for k in sec["twisted"]:
        e0 = c46.vacuum_e0(k)
        vgv = c47.scal(k, TWIST)
        for cl in model.classes(k):
            vg, vh = cl["Vg"], cl["Vh"]
            vac = (dot(vg, vh) - dot(vgv, TWIST)) / 2
            for n_osc, ph, _cnt in c47.oscillator_sets(k, 1 - e0):
                r2 = 2 * (1 - e0 - n_osc)
                for x in c47._shifted_vectors(model.lattice, vg, r2):
                    if dot(x, x) != r2:
                        continue
                    for qs in c46.right_states(k):
                        phi = frac(dot(x, vh) - dot(qs, TWIST) + ph - vac)
                        if frac(m * phi):
                            failed += 1
                            continue
                        chi = ZERO_CHI if wl_project else _chi(model, x, vg)
                        chirals.append((x, sec["fp1"], chi, k))
    n_v = len(vectors) + 16
    n_h = Fr(sum(mu for _, mu, _, _ in chirals), 2) + sec["neutral"]
    return {"vectors": vectors, "chirals": chirals, "failed_projection": failed,
            "n_V": n_v, "n_H": n_h}


def generators(model: c47.Model = P47) -> dict:
    """name -> (Cartan vector Q, level k) with Q.Q = k / 2."""
    comps = c47.components(model)
    d = c48.diag47()
    half = Fr(1, 2)
    gens = {"SU5a": (c47.scal(half, comps[0][0]), 1), "SU3h": (c47.scal(half, comps[1][0]), 1),
            "SU5b": (c47.scal(half, comps[2][0]), 1),
            "SU5a'": (c47.scal(half, comps[0][3]), 1), "SU5b'": (c47.scal(half, comps[2][3]), 1),
            "col": (c47.scal(half, d.simple[0]), 2), "col'": (c47.scal(half, d.simple[1]), 2),
            "su2": (c47.scal(half, d.simple[3]), 2), "Y": (d.y, Fr(10, 3))}
    for name, (q, k) in gens.items():
        assert dot(q, q) == Fr(k) / 2, name
    return gens


def n2_betas(m: int, model: c47.Model = P47) -> dict:
    """{generator: {'k', 'b' (total), 'b_over_k', 'classes': {chi: b}}} for <theta^m>."""
    return _n2_betas(m, model.key())


@cache
def _n2_betas(m: int, key) -> dict:
    model = c47.Model(*key)
    sp = n2_spectrum(m, model)
    out = {}
    for name, (q, k) in generators(model).items():
        cls = defaultdict(Fr)
        for x, chi in sp["vectors"]:
            cls[chi] += -2 * dot(x, q) ** 2
        for x, mu, chi, _ in sp["chirals"]:
            cls[chi] += mu * dot(x, q) ** 2
        tot = sum(cls.values(), Fr(0))
        out[name] = {"k": Fr(k), "b": tot, "b_over_k": tot / k,
                     "classes": {c: v for c, v in sorted(cls.items())}}
    return out


def sm_table() -> dict:
    """R890/R891 table: for each N = 2 sector, (b_3, b_2, b_Y) with k = 2, 2, 10/3, their
    GUT-normalised b_1 = (3/5) b_Y, the per-class values, b' = weight x b, and the SU(5)_a,
    SU(5)_b, hidden SU(3) values (k = 1)."""
    out = {}
    for m, sec in SECTORS.items():
        bt = n2_betas(m)
        row = {"plane": sec["plane"], "weight": sec["weight"]}
        for g in ("SU5a", "SU5b", "SU3h", "col", "su2", "Y"):
            row[g] = bt[g]["b"]
            row[g + "_classes"] = bt[g]["classes"]
            row[g + "_prime"] = sec["weight"] * bt[g]["b"]
        row["b1_gut"] = Fr(3, 5) * bt["Y"]["b"]
        row["sm_universal"] = (bt["col"]["b_over_k"] == bt["su2"]["b_over_k"]
                               == bt["Y"]["b_over_k"]
                               and bt["col"]["classes"].keys() == bt["Y"]["classes"].keys()
                               and all(bt["col"]["classes"][c] / 2 == bt["su2"]["classes"][c] / 2
                                       == bt["Y"]["classes"][c] / Fr(10, 3)
                                       for c in bt["col"]["classes"]))
        out[m] = row
    return out


# ------------------------------------------------------------------ DKL functions

def eta(tau: complex, nmax: int = 200) -> complex:
    q = cmath.exp(2j * math.pi * tau)
    p = 1.0 + 0j
    for n in range(1, nmax + 1):
        qn = q ** n
        p *= 1 - qn
        if abs(qn) < 1e-17:
            break
    return cmath.exp(2j * math.pi * tau / 24) * p


def dkl(T: complex, U: complex) -> float:
    """-log(Im T |eta(T)|^4 Im U |eta(U)|^4); 2.067 at T = U = rho."""
    return -math.log(T.imag * abs(eta(T)) ** 4 * U.imag * abs(eta(U)) ** 4)


RHO = complex(-0.5, math.sqrt(3) / 2)


def massless_class_threshold(gen: str, T3: complex, U3: complex, T2: complex) -> float:
    """Delta from the chi = (0, 0) class only (the part fixed by the massless N = 2 states):
    sum_i w_i b^(0) dkl(T_i, U_i). The chi != 0 classes add finite F_chi (not evaluated)."""
    tot = 0.0
    for m, sec in SECTORS.items():
        b0 = n2_betas(m)[gen]["classes"].get(ZERO_CHI, Fr(0))
        T, U = (T3, U3) if sec["plane"] == 3 else (T2, RHO)
        tot += float(sec["weight"] * b0) * dkl(T, U)
    return tot


def large_volume_slope(gen: str) -> dict:
    """d Delta / d Im T at large Im T for each plane: (pi/3) w sum_chi b^chi."""
    out = {}
    for m, sec in SECTORS.items():
        out[sec["plane"]] = math.pi / 3 * float(sec["weight"] * n2_betas(m)[gen]["b"])
    return out


def nonuniversal_string(T3: complex, U3: complex, T2: complex) -> dict:
    """(Delta_3/k_3 - Delta_2/k_2, Delta_2/k_2 - Delta_Y/k_Y) from the chi = 0 classes and the
    class-by-class coefficient differences (exact zero for P47, any moduli)."""
    d = {g: massless_class_threshold(g, T3, U3, T2) / float(k)
         for g, k in (("col", 2), ("su2", 2), ("Y", Fr(10, 3)))}
    cls_diff = max(abs(n2_betas(m)[a]["classes"][c] / n2_betas(m)[a]["k"]
                       - n2_betas(m)["Y"]["classes"][c] / n2_betas(m)["Y"]["k"])
                   for m in SECTORS for a in ("col", "su2")
                   for c in n2_betas(m)["Y"]["classes"])
    return {"d32": d["col"] - d["su2"], "d21": d["su2"] - d["Y"], "max_class_diff": cls_diff}


def perturbative_bound(alpha_x_inv: float) -> dict:
    """Heuristic upper bound on Im T3, Im T2 from alpha_string^-1 = alpha_X^-1 / 2 - Delta_a/4pi
    > 0 with the large-volume slopes of SU(5)_a = SU(5)_b (Green-Schwarz term set to zero)."""
    s = large_volume_slope("SU5a")
    return {f"ImT{p}_max": 2 * math.pi * alpha_x_inv / sl for p, sl in s.items()}


# ------------------------------------------------------------------ part 2: breaking

M_STRING = 5.0e17      # heaviest breaking state must stay below M_string (core-52: 4-5e17 GeV)

def breaking_pieces(v3: float, v2: float, g: float = 0.7, f: float = 1.0,
                    susy: bool = False) -> list:
    """[(beta (b1, b2, b3), mass)] of the SU(5)_a x SU(5)_b -> SM heavy states for vevs v3, v2
    (core_fortynine.product_group_pieces; non-SUSY Phi scalars at f x their vector mass)."""
    pcs = c49.product_group_pieces(2 * g * v3, 2 * g * v2, g, susy)
    if susy or f == 1.0:
        return pcs
    return [(b, m * f) if b in (c49.SC8, c49.SC3, c49.SCX) else (b, m) for b, m in pcs]


def matching(pieces, mu: float) -> np.ndarray:
    """T_i(mu) = - sum_h b_i^h / (2 pi) ln(M_h / mu)."""
    t = np.zeros(3)
    for b, m in pieces:
        t -= np.array(b) / (2 * math.pi) * math.log(m / mu)
    return t


def _traj(light=(), two_loop=True):
    key = (tuple(light), two_loop)
    if key not in _TRAJ:
        _TRAJ[key] = c52.trajectory(light, two_loop)
    return _TRAJ[key]


_TRAJ: dict = {}


def residuals(v3: float, r: float, light=(), two_loop: bool = True, f: float = 1.0,
              g: float = 0.7) -> dict:
    """At mu = heaviest heavy state: R12 = (a1 - T1) - (a2 - T2), R23 = (a2 - T2) - (a3 - T3)
    with a_i the SM(+light) running from the measured couplings. Exact unification <=> both 0."""
    v2 = r * v3
    pcs = breaking_pieces(v3, v2, g, f)
    mu = max(m for _, m in pcs)
    t, a = _traj(light, two_loop)
    lm = math.log(mu)
    ai = np.array([float(np.interp(lm, t, a[i])) for i in range(3)])
    tt = matching(pcs, mu)
    e = ai - tt
    m_xy = g * abs(v3 - v2)
    return {"R12": float(e[0] - e[1]), "R23": float(e[1] - e[2]), "alpha_X_inv": float(e[1]),
            "M_XY": m_xy, "mu": mu, "T": tt.tolist()}


def solve_r(r: float, light=(), two_loop: bool = True, f: float = 1.0, g: float = 0.7,
            lo: float = 8.0, hi: float = 18.7) -> dict | None:
    """For fixed r = v2/v3 find log10 v3 with R12 = 0 (alpha_1 = alpha_2 after matching);
    then alpha_s predicted with sin^2 and alpha_em measured: 1/alpha_s = 1/0.118 - R23
    (alpha_3 decoupled at one loop). None if no root."""
    def h(lv):
        return residuals(10 ** lv, r, light, two_loop, f, g)["R12"]
    a, b = lo, hi
    ha, hb = h(a), h(b)
    if ha * hb > 0:
        return None
    for _ in range(60):
        c = 0.5 * (a + b)
        hc = h(c)
        if ha * hc <= 0:
            b, hb = c, hc
        else:
            a, ha = c, hc
    res = residuals(10 ** (0.5 * (a + b)), r, light, two_loop, f, g)
    inv = 1 / c52.ALPHA_S - res["R23"]
    res.update({"r": r, "v3": 10 ** (0.5 * (a + b)),
                "alpha_s": 1 / inv if inv > 0 else math.inf,
                "proton_ok": res["M_XY"] >= c49.proton_bound(res["alpha_X_inv"]),
                "below_string": res["mu"] <= M_STRING})
    res["dev"] = abs(res["alpha_s"] - c52.ALPHA_S) / c52.ALPHA_S
    return res


def scan_r(light=(), two_loop: bool = True, f: float = 1.0, lr=None) -> list:
    """solve_r on r = 10^lr (default lr = -3..3 in steps of 0.1); results (None dropped)."""
    lr = np.linspace(-3, 3, 61) if lr is None else lr
    out = []
    for x in lr:
        s = solve_r(10 ** float(x), light, two_loop, f)
        if s is not None:
            s["log10_r"] = float(x)
            out.append(s)
    return out


def best(light=(), two_loop: bool = True, fs=(1 / 3, 1.0, 3.0), proton: bool = True) -> dict:
    """Smallest |alpha_s - 0.118| over r and the scalar factor f (proton bound on M_XY)."""
    cand = []
    for f in fs:
        for s in scan_r(light, two_loop, f):
            if (s["proton_ok"] or not proton) and s["below_string"]:
                s["f"] = f
                cand.append(s)
    return min(cand, key=lambda s: s["dev"]) if cand else {}


def needed(light=(), m_x: float = 1e16, two_loop: bool = True) -> dict:
    """core_fiftytwo.needed_delta at m_x: the non-universal shifts the thresholds must give."""
    return c52.needed_delta(light, two_loop, m_x)


def max_root_mxy(light=(), fs=(1 / 3, 1.0, 3.0), lr=None) -> dict:
    """Largest X/Y mass among the exact alpha_1 = alpha_2 matching points (any r, f), with the
    proton bound at that point: decides whether any breaking threshold reaches an allowed M_X."""
    lr = np.linspace(-3, 3, 121) if lr is None else lr
    top = None
    for f in fs:
        for s in scan_r(light, True, f, lr):
            if s["below_string"] and (top is None or s["M_XY"] > top["M_XY"]):
                top = dict(s, f=f)
    top["proton_bound"] = c49.proton_bound(top["alpha_X_inv"])
    return top


def exact_r(light, lo: float = -1.3, hi: float = -0.7, f: float = 1.0) -> dict:
    """log10 r with alpha_s = 0.1180 exactly (bisection on alpha_s - 0.118 in [lo, hi])."""
    def h(x):
        return solve_r(10 ** x, light, True, f)["alpha_s"] - c52.ALPHA_S
    a, b = lo, hi
    ha = h(a)
    for _ in range(40):
        c = 0.5 * (a + b)
        hc = h(c)
        if ha * hc <= 0:
            b = c
        else:
            a, ha = c, hc
    s = solve_r(10 ** (0.5 * (a + b)), light, True, f)
    s["log10_r"] = 0.5 * (a + b)
    s["M8"], s["M3"] = 2 * 0.7 * s["v3"], 2 * 0.7 * s["v3"] * s["r"]
    return s


def window(light, tol: float = 0.01, f: float = 1.0, lr=None) -> tuple:
    """Range of log10 r with |alpha_s / 0.118 - 1| <= tol, proton bound and mu < M_string."""
    lr = np.linspace(-1.6, -0.4, 121) if lr is None else lr
    ok = [s["log10_r"] for s in scan_r(light, True, f, lr)
          if s["dev"] <= tol and s["proton_ok"] and s["below_string"]]
    return (min(ok), max(ok)) if ok else None
