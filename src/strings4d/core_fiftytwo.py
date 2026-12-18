"""core-52 (R870-): P47 without spacetime SUSY -- two-loop unification with a light vector-like
quark doublet Q = (3, 2, 1/6) + c.c., and its collider status.

Author: opus-5.5-high (2026-12-17), task #130. Note: notes/core-52.md.

Conventions (as core_fortynine, R843-R845): MS-bar inputs at M_Z, alpha_em^-1 = 127.951,
sin^2 theta_W = 0.23121, alpha_s = 0.1180; U(1) GUT-normalised (alpha_1 = (5/3) alpha_Y), which
for k_3 = k_2 = 2 and k_Y = 10/3 (k_Y / k_2 = 5/3) is the SU(5)_2 boundary condition
alpha_1 = alpha_2 = alpha_3 = alpha_X at the scale M_X where SU(5)_2 breaks.

Two-loop running (Machacek-Vaughn, arXiv: Nucl. Phys. B222 (1983) 83; general form as in
Luo, Wang, Xiao, hep-ph/0211440):

  d alpha_i^-1 / d ln mu = -b_i / 2 pi - sum_j b_ij alpha_j / (8 pi^2) + top-Yukawa term,

  b_i  = -11/3 C_i + 2/3 sum_Weyl S_i + 1/3 sum_cplx-scalar S_i,
  b_ij = -34/3 C_i^2 delta_ij + sum_Weyl S_i (2 C_j + 10/3 C_i delta_ij)
         + sum_cplx-scalar S_i (4 C_j + 2/3 C_i delta_ij),

with S_i the Dynkin index (times the dimension of the other factors) and C_j the quadratic
Casimir of the field. The SM values reproduce gauge_running.SM_B / SM_BB (checked in the tests).
Every fragment (light SM-charged state of the vector-like 5 + 5b, 10 + 10b and the physical 24)
enters at one and two loops above its mass (step-function decoupling, MS-bar); the top Yukawa
enters the gauge two-loop term with gauge_running.SM_YT and runs at one loop. The Yukawas of
the vector-like states are unknown and set to zero (they only lower alpha_i^-1 slopes at two
loops; see the note for the size).

Fit. For each trial M_X the two conditions alpha_1 = alpha_2 = alpha_3 at M_X, with alpha_em
exact, fix sin^2 and alpha_s (linear in alpha_i^-1(M_Z) once the running is known); the running
is integrated from the measured inputs and once more from the fitted ones (the two-loop part
depends on the inputs only at second order). The joint fit minimises
dev = max(|d sin^2| / sin^2, |d alpha_s| / alpha_s) over ln M_X (as R843-R845).
"""

from __future__ import annotations

import math
from fractions import Fraction as Fr

import numpy as np

from strings4d import core_fortynine as c49
from strings4d import gauge_running as G

M_Z = c49.M_Z
ALPHA_EM_INV = c49.ALPHA_EM_INV
SIN2 = c49.SIN2
ALPHA_S = c49.ALPHA_S
# experimental 1-sigma (PDG 2024 world averages: alpha_s(M_Z) = 0.1180 +- 0.0009,
# sin^2 theta_W(M_Z) MS-bar = 0.23121 +- 0.00004)
SIGMA_ALPHA_S = 0.0009
SIGMA_SIN2 = 0.00004

CASIMIR_G = (0.0, 2.0, 3.0)
_C2 = {1: 0.0, 2: 0.75, 3: 2.0}          # SU(2): doublet 3/4, triplet 2
_C3 = {1: 0.0, 3: 4 / 3, 8: 3.0}
_T2 = {1: 0.0, 2: 0.5, 3: 2.0}
_T3 = {1: 0.0, 3: 0.5, 8: 3.0}


def field_betas(d3: int, d2: int, y, kind: str, n: float = 1.0):
    """(b_i, b_ij) contributions of n copies of one field. kind: 'weyl' (two-component
    fermion), 'cscalar' (complex scalar), 'rscalar' (real scalar = half a complex one).
    A Dirac pair R + Rbar is two 'weyl' (same S and C)."""
    y = float(y)
    s = np.array([0.6 * y * y * d3 * d2, _T2[d2] * d3, _T3[d3] * d2])
    cas = np.array([0.6 * y * y, _C2[d2], _C3[d3]])
    cg = np.array(CASIMIR_G)
    if kind == "weyl":
        b = 2 / 3 * s
        bb = 2 * np.outer(s, cas) + np.diag(10 / 3 * cg * s)
    elif kind in ("cscalar", "rscalar"):
        f = 1.0 if kind == "cscalar" else 0.5
        b = f * s / 3
        bb = f * (4 * np.outer(s, cas) + np.diag(2 / 3 * cg * s))
    else:
        raise ValueError(kind)
    return n * b, n * bb


def gauge_betas():
    cg = np.array(CASIMIR_G)
    return -11 / 3 * cg, np.diag(-34 / 3 * cg * cg)


def sm_betas():
    """SM (3 families of Weyl fermions + one complex Higgs doublet) from field_betas."""
    b, bb = gauge_betas()
    fam = [(3, 2, Fr(1, 6)), (3, 1, Fr(-2, 3)), (3, 1, Fr(1, 3)), (1, 2, Fr(-1, 2)),
           (1, 1, Fr(1))]
    for d3, d2, y in fam:
        db, dbb = field_betas(d3, d2, y, "weyl", 3)
        b, bb = b + db, bb + dbb
    db, dbb = field_betas(1, 2, Fr(1, 2), "cscalar")
    return b + db, bb + dbb


# fragment name -> list of (d3, d2, Y, kind, n) for ONE copy (names as core_fortynine.FRAGMENTS)
FIELDS = {
    "D": [(3, 1, Fr(-1, 3), "weyl", 2)],
    "L": [(1, 2, Fr(1, 2), "weyl", 2)],
    "Q": [(3, 2, Fr(1, 6), "weyl", 2)],
    "U": [(3, 1, Fr(2, 3), "weyl", 2)],
    "E": [(1, 1, Fr(1), "weyl", 2)],
    "G": [(8, 1, 0, "weyl", 1)],
    "T": [(1, 3, 0, "weyl", 1)],
    "X": [(3, 2, Fr(-5, 6), "weyl", 2)],
    "sG": [(8, 1, 0, "cscalar", 1)],
    "sT": [(1, 3, 0, "cscalar", 1)],
    "sL": [(1, 2, Fr(1, 2), "cscalar", 1)],
}


def fragment_betas(name: str):
    b, bb = np.zeros(3), np.zeros((3, 3))
    for d3, d2, y, kind, n in FIELDS[name]:
        db, dbb = field_betas(d3, d2, y, kind, n)
        b, bb = b + db, bb + dbb
    return b, bb


SM_B, SM_BB = sm_betas()


def low_inverse(sin2: float = SIN2, alpha_s: float = ALPHA_S) -> np.ndarray:
    return np.array([0.6 * ALPHA_EM_INV * (1 - sin2), ALPHA_EM_INV * sin2, 1 / alpha_s])


def _content(thresholds, t):
    b, bb = SM_B.copy(), SM_BB.copy()
    for name, n, m in thresholds:
        if math.log(m) < t:
            db, dbb = fragment_betas(name)
            b, bb = b + n * db, bb + n * dbb
    return b, bb


def trajectory(thresholds=(), two_loop: bool = True, sin2: float = SIN2,
               alpha_s: float = ALPHA_S, t_max: float = math.log(1e19), h: float = 0.25):
    """alpha_i^-1 on the grid t = ln M_Z + k h (RK4, fragments switched on at their masses;
    the grid is refined so that each threshold falls on a step edge). Returns (t, a_inv[3, N])."""
    edges = sorted({math.log(m) for _, _, m in thresholds if M_Z < m} | {t_max})
    t0 = math.log(M_Z)
    ts, out = [t0], [low_inverse(sin2, alpha_s)]
    a = out[0].copy()
    yt2 = G.YT_MZ ** 2
    for e in edges:
        if e <= t0:
            continue
        nstep = max(1, math.ceil((e - t0) / h))
        dt = (e - t0) / nstep
        b, bb = _content(thresholds, 0.5 * (t0 + e))

        def f(y, b=b, bb=bb):
            ai, y2 = y[:3], y[3]
            al = 1 / ai
            d = -b / (2 * math.pi)
            if two_loop:
                d = d - (bb @ al) / (8 * math.pi ** 2) + G.SM_YT * y2 / (32 * math.pi ** 3)
            g2 = 4 * math.pi * al
            dy = y2 / (8 * math.pi ** 2) * (4.5 * y2 - 17 / 20 * g2[0] - 9 / 4 * g2[1]
                                             - 8 * g2[2])
            return np.concatenate([d, [dy]])

        y = np.concatenate([a, [yt2]])
        for _ in range(nstep):
            k1 = f(y)
            k2 = f(y + 0.5 * dt * k1)
            k3 = f(y + 0.5 * dt * k2)
            k4 = f(y + dt * k3)
            y = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            t0 += dt
            ts.append(t0)
            out.append(y[:3].copy())
        a, yt2 = y[:3], y[3]
        t0 = e
    return np.array(ts), np.array(out).T


def fit(thresholds=(), two_loop: bool = True, delta=(0.0, 0.0, 0.0), lmx_min=None,
        iterate: int = 1, h: float = 0.25) -> dict:
    """Joint fit. delta = extra (GUT/string) threshold corrections added to alpha_i^-1 at M_X
    (alpha_i^-1(M_X) = alpha_X^-1 + delta_i). Returns the minimax point and the classic
    one-condition predictions alpha_s (from alpha_1 = alpha_2) and sin^2 (from alpha_2 = alpha_3).
    lmx_min: lower bound on ln M_X (default: the proton bound of core_fortynine)."""
    s2, als = SIN2, ALPHA_S
    dl = np.asarray(delta, float)[:, None]
    classic = {}
    best = None
    for _ in range(iterate + 1):
        t, a = trajectory(thresholds, two_loop, s2, als, h=h)
        Bp = low_inverse(s2, als)[:, None] - a        # total running alpha_i^-1(M_Z) - (t)
        # alpha_1(M_X) - alpha_2(M_X) = d1 - d2  =>  0.6 A (1 - s) - Bp1 - d1 = A s - Bp2 - d2
        s = (0.6 * ALPHA_EM_INV - Bp[0] + Bp[1] - dl[0] + dl[1]) / (1.6 * ALPHA_EM_INV)
        ax = ALPHA_EM_INV * s - Bp[1] - dl[1]
        a3 = ax + dl[2] + Bp[2]
        ok = (ax > 0) & (a3 > 0)
        okp = ok.copy()
        if lmx_min is None:
            pb = np.log(4.0e15 * np.sqrt(40.0 / np.where(ax > 0, ax, 1.0)))
        else:
            pb = np.full_like(t, lmx_min)
        ok &= t >= pb
        with np.errstate(divide="ignore", invalid="ignore"):
            dev = np.maximum(np.abs(s - SIN2) / SIN2, np.abs(1 / a3 - ALPHA_S) / ALPHA_S)
        dev = np.where(ok, dev, np.inf)
        j = int(np.argmin(dev))
        best = {"dev": float(dev[j]), "M_X": float(math.exp(t[j])), "sin2": float(s[j]),
                "alpha_s": float(1 / a3[j]), "alpha_X_inv": float(ax[j])}
        classic = _classic(t, s, a3, ax, okp)
        s2, als = best["sin2"], best["alpha_s"]
        if not two_loop:
            break
    best.update(classic)
    return best


def _classic(t, s, a3, ax, ok) -> dict:
    """Along the one-parameter family (sin^2(t), alpha_s(t)) of exact unification at M_X = e^t
    (alpha_em fixed): alpha_s_pred where sin^2(t) = measured, sin2_pred where alpha_s(t) =
    measured (no proton bound applied here)."""
    out = {}
    good = a3 > 0
    for key, mk, g in (("alpha_s_pred", "M_12", s - SIN2),
                       ("sin2_pred", "M_23", 1 / np.where(good, a3, np.nan) - ALPHA_S)):
        gg = np.where(good, g, np.nan)
        k = np.nonzero(np.diff(np.sign(gg)) != 0)[0]
        k = [i for i in k if np.isfinite(gg[i]) and np.isfinite(gg[i + 1])]
        if not k:
            continue
        i = k[0]
        w = gg[i] / (gg[i] - gg[i + 1])
        if key == "alpha_s_pred":
            out[key] = float(1 / ((1 - w) * a3[i] + w * a3[i + 1]))
            out["alpha_X_inv_12"] = float((1 - w) * ax[i] + w * ax[i + 1])
        else:
            out[key] = float((1 - w) * s[i] + w * s[i + 1])
        out[mk] = float(math.exp((1 - w) * t[i] + w * t[i + 1]))
    return out


def two_loop_shift(thresholds=(), m_x: float = 1e16) -> list:
    """D_i = alpha_i^-1(m_x)|_2loop - alpha_i^-1(m_x)|_1loop from the measured inputs."""
    t1, a1 = trajectory(thresholds, False)
    t2, a2 = trajectory(thresholds, True)
    lm = math.log(m_x)
    return [float(np.interp(lm, t2, a2[i]) - np.interp(lm, t1, a1[i])) for i in range(3)]


def needed_delta(thresholds=(), two_loop: bool = True, m_x: float | None = None) -> dict:
    """The non-universal threshold (delta_3 - delta_2, delta_2 - delta_1 at M_X; delta_1 = 0)
    that makes the measured couplings unify EXACTLY at m_x (default: where alpha_1 = alpha_2
    in the running from the measured values). Returns the needed shifts and the scale."""
    t, a = trajectory(thresholds, two_loop)
    if m_x is None:
        g = a[0] - a[1]
        k = int(np.nonzero(np.diff(np.sign(g)))[0][0])
        w = g[k] / (g[k] - g[k + 1])
        lm = (1 - w) * t[k] + w * t[k + 1]
    else:
        lm = math.log(m_x)
    ai = [float(np.interp(lm, t, a[i])) for i in range(3)]
    return {"M_X": math.exp(lm), "alpha_X_inv": ai[1], "d21": ai[1] - ai[0],
            "d32": ai[2] - ai[1]}


# GUT-scale thresholds of SU(5)_2 -> SM (core-49, R845): the heavy states and their one-loop
# coefficients. Vectors (with their Goldstones): X/Y = (3, 2, -5/6) + c.c.: -(7/2) * 2 T for a
# complex pair as in core_fortynine.VECX; the physical scalars of the bifundamentals and of
# the 24 near M_X. A heavy state of mass M contributes delta_i = b_i / (2 pi) * ln(M / M_X)
# to alpha_i^-1(M_X) (it ran below M_X in the effective theory we did not include).
def gut_threshold_band(log_spread: float = math.log(3.0)) -> dict:
    """Range of delta_32 = delta_3 - delta_2 and delta_21 = delta_2 - delta_1 from the heavy
    SU(5)_2 states with masses in [M_X / f, f M_X], f = e^log_spread, varied independently
    (X/Y vectors fixed at M_X by definition; the 24 octet and triplet scalars and the
    octet/triplet/X' heavy vectors of the product group free)."""
    pieces = {"VG": c49._scale(c49._t(8, 1, 0), -7 / 2),      # massive vector octet
              "VT": c49._scale(c49._t(1, 3, 0), -7 / 2),      # massive vector triplet
              "VXp": c49.VECX,                                # X' = (3,2,-5/6) + c.c.
              "sG": c49.FRAGMENTS["sG"], "sT": c49.FRAGMENTS["sT"]}
    lo21 = hi21 = lo32 = hi32 = 0.0
    for v in pieces.values():
        d21 = (v[1] - v[0]) / (2 * math.pi) * log_spread
        d32 = (v[2] - v[1]) / (2 * math.pi) * log_spread
        lo21 -= abs(d21)
        hi21 += abs(d21)
        lo32 -= abs(d32)
        hi32 += abs(d32)
    return {"d21": (lo21, hi21), "d32": (lo32, hi32)}


def m_string(alpha_x_inv: float, m_x: float, n5pairs: int = 0, n10pairs: int = 0,
             adjoint=True) -> float | None:
    """Self-consistent M_string (core_fortynine.su5_above, k = 2) with SU(5)_2 running above
    M_X; n5pairs / n10pairs = vector-like pairs lighter than M_string but heavier than M_X."""
    b5 = c49.b5_nonsusy(n5pairs, n10pairs, adjoint, adjoint)
    return c49.su5_above(alpha_x_inv, m_x, b5)


# patterns of core-49 (R844, best two-type fits with one light Q): partner (name, n, log10 m)
PATTERNS = {
    "Q": [],
    "Q+D": [("D", 1, 8.0)],
    "Q+G": [("G", 1, 13.0)],
    "Q+2D": [("D", 2, 12.0)],
    "Q+sG": [("sG", 1, 11.0)],
}


def scan_mq(pattern: str, mqs, two_loop: bool = True, refit_partner: bool = True,
            partner_grid=None) -> list:
    """For each m_Q: the joint fit with the pattern's partner at its core-49 mass, and (if
    refit_partner) with the partner mass re-optimised on partner_grid (log10 GeV)."""
    if partner_grid is None:
        partner_grid = np.arange(4.0, 15.01, 0.25)
    rows = []
    for mq in mqs:
        base = [("Q", 1, mq)]
        part = PATTERNS[pattern]
        r = fit(base + [(nm, n, 10 ** lm) for nm, n, lm in part], two_loop)
        row = {"m_Q": mq, "fixed": r}
        if refit_partner and part:
            best = None
            for lm in partner_grid:
                rr = fit(base + [(nm, n, 10 ** lm) for nm, n, _ in part], two_loop,
                         iterate=0)
                if best is None or rr["dev"] < best[1]["dev"]:
                    best = (float(lm), rr)
            row["refit"] = {"log10_partner": best[0], **best[1]}
        rows.append(row)
    return rows


def exact_partner(pattern: str, m_q: float, two_loop: bool = True, lo: float = 3.0,
                  hi: float = 16.0, h: float = 0.1) -> list:
    """All partner masses (log10 GeV) for which the couplings unify EXACTLY with the measured
    alpha_em, sin^2 and alpha_s (alpha_s predicted from the alpha_1 = alpha_2 crossing equals
    0.1180), found by bisection between sign changes on a 0.25-decade grid. Each solution:
    log10_partner, M_X (= M_12), alpha_X^-1 and whether M_X passes the proton bound. A partner
    heavier than M_X does not run, so solutions need 10^log10_partner < M_X."""
    (nm, n, _), = PATTERNS[pattern]

    def g(lm):
        r = fit([("Q", 1, m_q), (nm, n, 10 ** lm)], two_loop, iterate=0, h=h)
        return r.get("alpha_s_pred", math.inf) - ALPHA_S, r

    grid = np.arange(lo, hi + 1e-9, 0.25)
    vals = [g(x)[0] for x in grid]
    sols = []
    for i in range(len(grid) - 1):
        if not (np.isfinite(vals[i]) and np.isfinite(vals[i + 1])) or vals[i] * vals[i + 1] > 0:
            continue
        a, b, fa = grid[i], grid[i + 1], vals[i]
        for _ in range(30):
            m = 0.5 * (a + b)
            fm = g(m)[0]
            if fa * fm <= 0:
                b = m
            else:
                a, fa = m, fm
        x = 0.5 * (a + b)
        r = g(x)[1]
        mx = r["M_12"]
        ax = r["alpha_X_inv_12"]
        if 10 ** x < mx:
            sols.append({"log10_partner": float(x), "M_X": mx, "alpha_X_inv": ax,
                         "proton_ok": bool(mx >= 4.0e15 * math.sqrt(40.0 / ax))})
    return sols
