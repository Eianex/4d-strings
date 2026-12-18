"""Gauge-coupling running from the heterotic string scale to M_Z for the P2 vacuum (R225-).

Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/astra-line11.md.

Conventions: GUT-normalised hypercharge coupling alpha_1 = (5/3) alpha_Y (k_Y = 5/3 at P2, so
alpha_1 = alpha_2 = alpha_3 = alpha_string at tree level at M_string); one-loop coefficients b_i
with d(alpha_i^-1)/d(ln mu) = -b_i / (2 pi) (b_3 = -3 in the MSSM). Two-loop running with the
standard general formulae (Machacek-Vaughn; supersymmetric form of Martin-Vaughn,
hep-ph/9311340), top Yukawa included at one loop in its own running. Thresholds are step
functions (leading log); DR-bar -> MS-bar conversion at M_SUSY. A "chiral" content is a list of
(dim SU(3), dim SU(2), Y, number) left-handed chiral superfields.

Heavy exotic masses: the R175 vacuum gives each mass-matrix entry of a vector-like class as a
sum of monomials X Xbar prod phi_k; with eps_k = <phi_k>/M and |<phi_k>|^2 = a w_k M^2
(w_k the exact D-flat weights, a fixed by the Fayet-Iliopoulos term), the entry is
~ M prod eps_k. For generic O(1) coefficients the singular values of such a matrix are given by
tropical algebra: with c_rc = -log(entry / M), sigma_k ~ M exp(-(D_k - D_{k-1})) where D_k is the
minimal cost of a k-edge matching (the valuations of the singular values of a generic matrix
over Puiseux series; a heuristic for O(1) coefficients).
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from fractions import Fraction

import numpy as np

# ------------------------------------------------------------------ inputs (PDG 2024, MS-bar)

M_Z = 91.1876                 # GeV
ALPHA_EM_INV_MZ = 127.951     # MS-bar alpha^-1(M_Z)
SIN2_MZ = 0.23121             # MS-bar sin^2 theta_W(M_Z)
ALPHA_S_MZ = 0.1180
YT_MZ = 0.95                  # MS-bar top Yukawa near M_Z (SM), O(5%) uncertainty
M_PLANCK_RED = 2.435e18       # reduced Planck mass, GeV
KAPLUNOVSKY = 5.27e17         # M_string = g_string * 5.27e17 GeV (DR-bar), Kaplunovsky

# ------------------------------------------------------------------ group theory

CASIMIR_G = (0.0, 2.0, 3.0)   # C(G) for U(1), SU(2), SU(3)


def _dynkin(d3: int, d2: int, y: Fraction | float) -> tuple[float, float, float]:
    """Dynkin indices S_i(R) of one chiral (or Weyl) multiplet, U(1) GUT-normalised."""
    s1 = 0.6 * float(y) ** 2 * d3 * d2
    s2 = (0.5 if d2 == 2 else 0.0) * d3
    s3 = (0.5 if d3 == 3 else 0.0) * d2
    return (s1, s2, s3)


def _casimir(d3: int, d2: int, y) -> tuple[float, float, float]:
    return (0.6 * float(y) ** 2, 0.75 if d2 == 2 else 0.0, 4 / 3 if d3 == 3 else 0.0)


def susy_betas(chiral) -> tuple[np.ndarray, np.ndarray]:
    """(b_i, b_ij) of a supersymmetric gauge theory with the given chiral superfields."""
    b = np.array([-3.0 * c for c in CASIMIR_G])
    bb = np.diag([-6.0 * c * c for c in CASIMIR_G])
    for d3, d2, y, n in chiral:
        s, cc = _dynkin(d3, d2, y), _casimir(d3, d2, y)
        for i in range(3):
            b[i] += n * s[i]
            bb[i, i] += n * 2 * s[i] * CASIMIR_G[i]
            for j in range(3):
                bb[i, j] += n * 4 * s[i] * cc[j]
    return b, bb


def family(n: int = 1) -> list:
    """n MSSM families as chiral superfields (left-handed: Q, u^c, d^c, L, e^c)."""
    F = Fraction
    return [(3, 2, F(1, 6), n), (3, 1, F(-2, 3), n), (3, 1, F(1, 3), n),
            (1, 2, F(-1, 2), n), (1, 1, F(1), n)]


HIGGS_PAIR = [(1, 2, Fraction(1, 2), 1), (1, 2, Fraction(-1, 2), 1)]
Q_PAIR = [(3, 2, Fraction(1, 6), 1), (3, 2, Fraction(-1, 6), 1)]
MSSM = family(3) + HIGGS_PAIR

# SM two-loop (Machacek-Vaughn), GUT-normalised, one Higgs doublet
SM_B = np.array([41 / 10, -19 / 6, -7.0])
SM_BB = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12.0], [11 / 10, 9 / 2, -26.0]])
SM_YT = np.array([17 / 10, 3 / 2, 2.0])        # top-Yukawa two-loop coefficients
MSSM_YT = np.array([26 / 5, 6.0, 4.0])


def chiral_from_states(states) -> list:
    """Vector-like pairs and lone states as chiral superfields: states = [(d3, d2, Y, n)]."""
    return [(d3, d2, Fraction(y), n) for d3, d2, y, n in states]


# ------------------------------------------------------------------ running

@dataclass
class Threshold:
    """Chiral superfields that decouple below `mass` (GeV)."""

    mass: float
    chiral: list
    label: str = ""


@dataclass
class Setup:
    """Everything above M_SUSY is supersymmetric; light content = MSSM + `light_extra`
    (decoupling at their own Threshold masses, given in `thresholds`)."""

    m_susy: float = 2.0e3
    thresholds: list = field(default_factory=list)
    two_loop: bool = True
    delta: tuple = (0.0, 0.0, 0.0)   # string threshold Delta_i: alpha_i^-1 += Delta_i/(4 pi)


def _rhs(t, a_inv, yt2, b, bb, cyt, two_loop):
    """d(alpha_i^-1)/dt, t = ln mu."""
    a = 1.0 / a_inv
    d = -b / (2 * math.pi)
    if two_loop:
        g2 = 4 * math.pi * a                    # g_j^2
        d = d - (bb @ g2 - cyt * yt2) / (2 * math.pi * 16 * math.pi ** 2)
    return d


def _yt_rhs(yt2, a_inv, susy):
    g2 = 4 * math.pi / a_inv
    if susy:
        return yt2 / (8 * math.pi ** 2) * (6 * yt2 - 13 / 15 * g2[0] - 3 * g2[1] - 16 / 3 * g2[2])
    return yt2 / (8 * math.pi ** 2) * (4.5 * yt2 - 17 / 20 * g2[0] - 9 / 4 * g2[1] - 8 * g2[2])


def _integrate(a_inv, yt2, t0, t1, betas, susy, two_loop, steps_per_unit=8):
    """RK4 in t = ln mu from t0 to t1 (either direction)."""
    b, bb, cyt = betas
    n = max(4, int(abs(t1 - t0) * steps_per_unit))
    h = (t1 - t0) / n
    y = np.concatenate([a_inv, [yt2]])

    def f(t, y):
        return np.concatenate([_rhs(t, y[:3], y[3], b, bb, cyt, two_loop),
                               [_yt_rhs(y[3], y[:3], susy)]])
    t = t0
    for _ in range(n):
        k1 = f(t, y)
        k2 = f(t + h / 2, y + h / 2 * k1)
        k3 = f(t + h / 2, y + h / 2 * k2)
        k4 = f(t + h, y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        t += h
    return y[:3], y[3]


def run_down(alpha_u_inv: float, m_string: float, s: Setup, yt2_string: float = 0.5):
    """alpha_i^-1(M_Z) (and y_t^2(M_Z)) from alpha_i^-1(M_string) = alpha_u^-1 + Delta_i/(4 pi)."""
    a_inv = np.full(3, alpha_u_inv) + np.array(s.delta) / (4 * math.pi)
    yt2 = yt2_string
    active = [th for th in s.thresholds if th.mass < m_string]
    marks = sorted({th.mass for th in active if th.mass > s.m_susy}, reverse=True)
    mu = m_string
    for nxt in marks + [s.m_susy]:
        chiral = MSSM + [c for th in active if th.mass <= nxt * (1 + 1e-9) for c in th.chiral]
        b, bb = susy_betas(chiral)
        cyt = MSSM_YT
        a_inv, yt2 = _integrate(a_inv, yt2, math.log(mu), math.log(nxt), (b, bb, cyt), True,
                                s.two_loop)
        mu = nxt
    # DR-bar -> MS-bar: alpha_MS^-1 = alpha_DR^-1 + C(G)/(12 pi)
    a_inv = a_inv + np.array(CASIMIR_G) / (12 * math.pi)
    # light non-supersymmetric states below M_SUSY are not modelled (all thresholds >= M_SUSY)
    a_inv, yt2 = _integrate(a_inv, yt2, math.log(s.m_susy), math.log(M_Z),
                            (SM_B, SM_BB, SM_YT), False, s.two_loop)
    return a_inv, yt2


def observables(a_inv) -> tuple[float, float, float]:
    """(alpha_em^-1, sin^2 theta_W, alpha_s) at M_Z from GUT-normalised alpha_i^-1."""
    with np.errstate(all="ignore"):
        aY_inv = 5 / 3 * a_inv[0]
        aem_inv = aY_inv + a_inv[1]
        return aem_inv, a_inv[1] / aem_inv, 1.0 / a_inv[2]


def string_prediction(s: Setup, kaplunovsky: float = KAPLUNOVSKY):
    """Fix alpha_string by alpha_em(M_Z) with M_string = g_string * kaplunovsky (bisection), and
    y_t(M_string) by y_t(M_Z) = YT_MZ (two outer passes: y_t enters only at two loops); return
    dict(alpha_u_inv, m_string, sin2, alpha_s, alpha_inv_mz, yt_mz)."""
    yt2s = 0.4

    def resid(au):
        ms = math.sqrt(4 * math.pi / au) * kaplunovsky
        with np.errstate(all="ignore"):
            a, yt2 = run_down(au, ms, s, yt2s)
        r = observables(a)[0] - ALPHA_EM_INV_MZ
        # a Landau pole on the way down: alpha_string^-1 too small
        return (r if np.isfinite(r) and np.all(a > 0) else -np.inf), a, yt2

    for _ in range(2):
        lo, hi = 1.0, 45.0
        rlo = resid(lo)[0]
        for _ in range(40):
            mid = (lo + hi) / 2
            if (resid(mid)[0] > 0) == (rlo > 0):
                lo = mid
            else:
                hi = mid
        au = (lo + hi) / 2
        ms = math.sqrt(4 * math.pi / au) * kaplunovsky
        ylo, yhi = 0.01, 2.0
        for _ in range(30):
            ymid = (ylo + yhi) / 2
            with np.errstate(all="ignore"):
                y_mz = run_down(au, ms, s, ymid)[1]
            if not np.isfinite(y_mz) or y_mz > YT_MZ ** 2:
                yhi = ymid
            else:
                ylo = ymid
        yt2s = (ylo + yhi) / 2
    r, a, yt2 = resid(au)
    if not abs(r) < 0.05:
        # no perturbative solution with alpha_string^-1 in [1, 45]: a Landau pole on the way
        # down for every alpha_string that could reproduce alpha_em
        return {"alpha_u_inv": float("nan"), "m_string": float("nan"), "sin2": float("nan"),
                "alpha_s": float("nan"), "alpha_inv_mz": [float("nan")] * 3,
                "yt_mz": float("nan"), "perturbative": False}
    _, s2, als = observables(a)
    return {"alpha_u_inv": au, "m_string": ms, "sin2": float(s2), "alpha_s": float(als),
            "alpha_inv_mz": [float(x) for x in a], "yt_mz": math.sqrt(max(yt2, 0.0)),
            "perturbative": True}


def one_loop_shift(thresholds, m_string: float) -> np.ndarray:
    """Leading-log shift of alpha_i^-1(low) from states heavier than M_SUSY but lighter than
    M_string: sum (Delta b_i / 2 pi) ln(M_string / m)."""
    out = np.zeros(3)
    for th in thresholds:
        if th.mass >= m_string:
            continue
        b, _ = susy_betas(th.chiral)
        b = b - np.array([-3.0 * c for c in CASIMIR_G])
        out += b / (2 * math.pi) * math.log(m_string / th.mass)
    return out


# ------------------------------------------------------------------ one loop, closed form

def one_loop_prediction(thresholds, m_susy: float = 2.0e3, delta=(0.0, 0.0, 0.0),
                        kaplunovsky: float = KAPLUNOVSKY) -> dict:
    """Leading-log version of string_prediction (instant; used for scans):
    alpha_i^-1(M_Z) = alpha_u^-1 + Delta_i/(4 pi) + b_i^MSSM/(2 pi) ln(M_s/M_SUSY)
    + b_i^SM/(2 pi) ln(M_SUSY/M_Z) + C(G_i)/(12 pi) + sum Delta b_i/(2 pi) ln(M_s/m),
    with alpha_u fixed by alpha_em(M_Z) and M_s = g * kaplunovsky (fixed-point iteration).
    Thresholds below M_SUSY are put at M_SUSY."""
    b_mssm = susy_betas(MSSM)[0]
    gauge = np.array([-3.0 * c for c in CASIMIR_G])
    dbs = [(susy_betas(th.chiral)[0] - gauge, max(th.mass, m_susy)) for th in thresholds]
    au = 22.0
    for _ in range(60):
        ms = math.sqrt(4 * math.pi / au) * kaplunovsky
        shift = sum((db / (2 * math.pi) * math.log(ms / m) for db, m in dbs if m < ms),
                    np.zeros(3))
        rest = (np.array(delta) / (4 * math.pi) + b_mssm / (2 * math.pi) * math.log(ms / m_susy)
                + SM_B / (2 * math.pi) * math.log(m_susy / M_Z)
                + np.array(CASIMIR_G) / (12 * math.pi) + shift)
        # alpha_em^-1 = (5/3) a1 + a2 = (8/3) alpha_u^-1 + (5/3) rest_1 + rest_2
        new = (ALPHA_EM_INV_MZ - 5 / 3 * rest[0] - rest[1]) * 3 / 8
        if new <= 0.05:
            return {"alpha_u_inv": new, "m_string": ms, "sin2": float("nan"),
                    "alpha_s": float("nan"), "perturbative": False}
        if abs(new - au) < 1e-10:
            break
        au = 0.5 * au + 0.5 * new
    a = au + rest
    _, s2, als = observables(a)
    ok = bool(min(a) > 0)        # alpha_3^-1(M_Z) <= 0: QCD has a Landau pole above M_Z
    return {"alpha_u_inv": au, "m_string": ms, "sin2": float(s2) if ok else float("nan"),
            "alpha_s": float(als) if ok else float("nan"),
            "alpha_inv_mz": [float(x) for x in a], "perturbative": ok}


def ky_prediction(k_y: float, m_susy: float = 1.0e3,
                  kaplunovsky: float = KAPLUNOVSKY, delta=(0.0, 0.0, 0.0)) -> dict:
    """One-loop MSSM prediction for a hypercharge of level k_Y (R242): at M_string
    alpha_Y^-1 = k_Y alpha_string^-1, i.e. the GUT-normalised alpha_1^-1 = (3/5) k_Y
    alpha_string^-1, alpha_2^-1 = alpha_3^-1 = alpha_string^-1; then the leading-log running of
    one_loop_prediction (no exotics, no string thresholds), alpha_string fixed by alpha_em(M_Z),
    M_string = g_string * kaplunovsky. k_Y = 5/3 reproduces one_loop_prediction([]).
    delta = (Delta_Y, Delta_2, Delta_3): string thresholds at M_string for the unit-normalised
    hypercharge Y / sqrt(k_Y) and the two non-abelian factors (R248): alpha_Y^-1 =
    k_Y (alpha_string^-1 + Delta_Y / 4 pi), alpha_i^-1 = alpha_string^-1 + Delta_i / 4 pi."""
    b_mssm = susy_betas(MSSM)[0]
    c = np.array([0.6 * k_y, 1.0, 1.0])
    dl = np.array(delta, dtype=float) / (4 * math.pi)
    au = 22.0
    for _ in range(200):
        ms = math.sqrt(4 * math.pi / au) * kaplunovsky
        rest = (b_mssm / (2 * math.pi) * math.log(ms / m_susy)
                + SM_B / (2 * math.pi) * math.log(m_susy / M_Z)
                + np.array(CASIMIR_G) / (12 * math.pi))
        # alpha_em^-1 = (5/3) a1 + a2 = (k_Y + 1) alpha_u^-1 + (5/3) rest_1 + rest_2
        new = (ALPHA_EM_INV_MZ - 5 / 3 * rest[0] - rest[1] - dl[0] * k_y - dl[1]) / (k_y + 1)
        if new <= 0.05:                     # no perturbative string coupling
            return {"alpha_u_inv": new, "m_string": ms, "sin2": float("nan"),
                    "alpha_s": float("nan")}
        if abs(new - au) < 1e-12:
            break
        au = 0.5 * au + 0.5 * new
    a = c * (au + dl) + rest
    _, s2, als = observables(a)
    return {"alpha_u_inv": au, "m_string": ms, "sin2": float(s2),
            "alpha_s": float(als) if a[2] > 0 else float("nan")}


def ky_needed(k_y: float, m_susy: float = 1.0e3) -> tuple[float, float]:
    """(x, y) = ((Delta_2 - Delta_Y) / 4 pi, (Delta_3 - Delta_2) / 4 pi): the string thresholds
    (for the unit-normalised Y / sqrt(k_Y), in alpha^-1 at M_string) that make ky_prediction
    hit the measured sin^2 theta_W and alpha_s (MSSM content, one loop; R248). A universal
    threshold changes nothing but alpha_string."""
    import warnings

    from scipy.optimize import fsolve

    def f(v, k):
        r = ky_prediction(k, m_susy, delta=(0.0, 4 * math.pi * v[0],
                                            4 * math.pi * (v[0] + v[1])))
        return [r["sin2"] - SIN2_MZ, 1 / r["alpha_s"] - 1 / ALPHA_S_MZ]
    # continuation in k_Y from 5/3 (where the answer is near (3.2, 1.7)) in steps <= 0.1
    n = max(1, math.ceil(abs(k_y - 5 / 3) / 0.1))
    v = [3.24, 1.73]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for k in np.linspace(5 / 3, k_y, n + 1)[1:] if n else [k_y]:
            v = fsolve(f, v, args=(float(k),), xtol=1e-12)
    x, y = v
    assert max(abs(t) for t in f([x, y], k_y)) < 1e-8
    return float(x), float(y)


def needed_shift(m_susy: float = 2.0e3, two_loop_offset=(0.0, 0.0, 0.0)) -> tuple[float, float]:
    """(x, y) = (Delta_2 - Delta_1, Delta_3 - Delta_2) of alpha_i^-1(M_Z) (beyond the MSSM, at
    one loop) that reproduces the measured sin^2 theta_W and alpha_s: with alpha_em fixed,
    alpha_2^-1 moves by (5/8) x and alpha_3^-1 by y + (5/8) x; universal shifts do not matter
    at one loop (they only change alpha_string)."""
    r = one_loop_prediction([], m_susy)
    a = np.array(r["alpha_inv_mz"]) + np.array(two_loop_offset)
    need2 = SIN2_MZ * ALPHA_EM_INV_MZ - a[1]
    need3 = 1 / ALPHA_S_MZ - a[2]
    x = need2 * 8 / 5
    return x, need3 - 5 / 8 * x


# ------------------------------------------------------------------ heavy masses from the vacuum

def entry_cost(mons, logw, log_a: float) -> float:
    """-log(entry / M) of one mass-matrix entry: the largest monomial prod_k eps_k over the
    rule-passing vev multisets `mons`, eps_k^2 = a w_k (logw = log w)."""
    return min(-sum(log_a + logw[k] for k in ms) / 2 for ms in mons)


def tropical_singular_values(n: int, m: int, costs: dict, sym: bool = False) -> list[float]:
    """Costs -log sigma_k (increasing) of the generic n x m matrix with entries exp(-c_rc)
    (missing entries zero): D_k - D_{k-1}, D_k the minimal k-matching cost. sym: the class is
    self-conjugate; costs holds r < c and the matrix has both (r, c) and (c, r), zero diagonal."""
    from scipy.optimize import linear_sum_assignment
    big, inf = 1e6, 1e12
    c = np.full((n, m), inf)
    for (r, k), v in costs.items():
        c[r, k] = v
        if sym:
            c[k, r] = v
    out, prev = [], 0.0
    for k in range(1, min(n, m) + 1):
        # exactly k real edges: n - k zero-cost dummy columns, real edges pay +big
        aug = np.hstack([c + big, np.zeros((n, n - k))])
        r, cc = linear_sum_assignment(aug)
        val = aug[r, cc].sum()
        real = sum(1 for x in cc if x < m)
        if real != k or val - k * big > inf / 2:
            break
        dk = val - k * big
        out.append(dk - prev)
        prev = dk
    return out


def load_edges(path) -> dict:
    with open(path) as fh:
        return json.load(fh)


def class_masses(cl: dict, logw, log_a: float, noise=None) -> list[float]:
    """Costs -log(m / M) of the masses of one vector-like class; noise(r, c): optional extra
    cost of an entry (O(1) coefficients, |log c| <~ 1)."""
    costs = {}
    for r, c, mons in cl["edges"]:
        costs[r, c] = entry_cost(mons, logw, log_a) + (noise(r, c) if noise else 0.0)
    return tropical_singular_values(cl["n"], cl["nbar"], costs, cl["self_conjugate"])


def class_chiral(cl: dict) -> list:
    """Chiral superfields removed by one mass eigenvalue of the class: an X and an Xbar
    (for a self-conjugate class, one X)."""
    d3 = 3 if any(cl["colour"]) else 1
    d2 = cl["weak"] + 1
    y = Fraction(cl["y"])
    if cl["self_conjugate"]:
        return [(d3, d2, y, 1)]
    return [(d3, d2, y, 1), (d3, d2, -y, 1)]


def fi_log_a(scale: str = "string", g2: float = 0.5, lam: float = 2.0) -> float:
    """log a with |<phi_k>|^2 / M^2 = a w_k from the FI term
    xi = g^2 Tr Q_A M_Pl^2 / (192 pi^2) and sum_k w_k q_k = -lam Tr Q_A (D-flat weights,
    Tr Q_A = an.an, Q_A = p.an): a = g^2 M_Pl^2 / (192 pi^2 lam M^2). Tr Q_A drops out.
    scale 'string': M = M_string = g * 5.27e17 GeV (a independent of g); 'planck': M = the
    reduced Planck mass."""
    if scale == "string":
        return math.log((M_PLANCK_RED / KAPLUNOVSKY) ** 2 / (192 * math.pi ** 2 * lam))
    return math.log(g2 / (192 * math.pi ** 2 * lam))


def vacuum_thresholds(data: dict, log_a: float, m_scale: float, weights=None, shift=0.0,
                      noise=None, kinds=("all",)) -> list[Threshold]:
    """Thresholds of every massive vector-like state: masses m_scale * sigma (tropical), log
    masses moved by `shift`; weights: D-flat weights (default: the stored vacuum; last entry
    lambda). kinds: 'all', or any of 'frac' / 'int'."""
    w = data["weights"] if weights is None else weights
    lam = w[-1]
    logw = [math.log(x / lam * 2.0) for x in w[:-1]]     # log_a is quoted for lambda = 2
    out = []
    for cl in data["classes"]:
        if "all" not in kinds and (("frac" if cl["fractional"] else "int") not in kinds):
            continue
        for cst in class_masses(cl, logw, log_a, noise):
            out.append(Threshold(m_scale * math.exp(-cst + shift), class_chiral(cl),
                                 f"{cl['colour']},{cl['weak']},{cl['y']}"))
    return out


def dflat_cone_sample(data: dict, rng, n_vertices: int = 12) -> list[float]:
    """A random D-flat weight vector (w_1..w_n, lambda) with every w_k > 0: the stored interior
    point plus a random convex combination of LP vertices of {w >= 0, sum w_k u1_k + lambda an
    = 0, lambda = 1} with random objectives (floats; checked to 1e-9)."""
    from scipy.optimize import linprog
    u1 = np.array([[float(Fraction(x)) for x in row] for row in data["u1"]])
    an = np.array([float(Fraction(x)) for x in data["an"]])
    n = len(u1)
    a_eq = np.vstack([u1.T, np.zeros(n)])
    a_eq = np.hstack([a_eq, np.concatenate([an, [1.0]])[:, None]])
    b_eq = np.zeros(25)
    b_eq[-1] = 1.0
    base = np.array(data["weights"], dtype=float)
    base = base / base[-1]
    pts = [base]
    for _ in range(n_vertices):
        lp = linprog(rng.normal(size=n + 1), A_eq=a_eq, b_eq=b_eq,
                     bounds=[(0, 50.0)] * n + [(1.0, 1.0)], method="highs")
        if lp.status == 0:
            pts.append(lp.x)
    lam = rng.dirichlet(np.ones(len(pts)))
    w = sum(c * p for c, p in zip(lam, pts, strict=True))
    assert np.allclose(u1.T @ w[:n] + an * w[n], 0, atol=1e-9) and (w[:n] > 0).all()
    return list(w)


# ------------------------------------------------------------------ DKL coefficients (test)

def quadratic_casimir(fac, hw) -> Fraction:
    """C_2 of the irrep of `fac` (three_family_point.Factor, simply laced) with highest weight
    hw (6 x coordinates): (lambda, lambda + 2 rho) / 2 from the Dynkin labels and the inverse
    Cartan matrix (roots of length^2 2: C_2(fund SU(N)) = (N^2 - 1) / (2N))."""
    import sympy as sp

    from strings4d.three_family_point import LF
    a = sp.Matrix([[sp.Rational(int(x @ LF @ y), 36) for y in fac.simple] for x in fac.simple])
    ai = a.inv()
    lab = fac.labels(hw)
    r = len(lab)
    v = sum(lab[j] * ai[j, k] * (lab[k] + 2) for j in range(r) for k in range(r))
    return Fraction(str(v / 2))


def modular_weight(field, plane: int) -> Fraction:
    """Geometric orbifold modular weight of a field along a complex plane, read off its
    bosonic H-momentum r_B (no oscillator states occur at P2): n = r_B - 1 on a plane twisted
    in the field's sector (r_B fractional), n = -r_B on an untwisted plane (untwisted moduli
    directions n = -1, fixed planes of N = 2 sectors n = 0). Standard for T^6/Z_N
    (Ibanez-Lust); an assumption here, see dkl_coefficients."""
    r = field.rb[plane]
    return r - 1 if r.denominator != 1 else -r


def dkl_coefficients(fields, factors, plane: int) -> list[Fraction]:
    """b'_a = -C(G_a) + sum_R T_a(R) (1 + 2 n_R) for every non-abelian factor a (fields: the
    full-group Fields of exotic_masses.fields_of). On a plane with no N = 2 sector these must be
    universal (= k_a delta_GS, k_a = 1) for the geometric modular weights to be right."""
    from strings4d.three_family_point import LF
    out = []
    for a, fac in enumerate(factors):
        dim_g = fac.rank + 2 * len(fac.pos)
        top = max(fac.pos, key=lambda x: int(x @ LF @ fac.rho))     # highest root
        s = -quadratic_casimir(fac, top)
        for fl in fields:
            if fl.dims[a] == 1:
                continue
            other = int(np.prod([d for b, d in enumerate(fl.dims) if b != a]))
            t = Fraction(fl.dims[a]) * quadratic_casimir(fac, fl.hw) / dim_g
            s += t * other * fl.n * (1 + 2 * modular_weight(fl, plane))
        out.append(s)
    return out
