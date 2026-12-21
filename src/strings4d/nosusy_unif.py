"""Gauge unification of astra's three-family models WITHOUT light superpartners (R370-).

Author: opus-5.5-high (2026-12-16), owner direction of 2026-12-16: worldsheet supersymmetry
stays, spacetime supersymmetry is not established and must not constrain us. Note:
notes/nosusy-unif.md.

Setup. Spacetime SUSY is broken at a scale M_S anywhere between 1 TeV and M_string:

* below M_S: Standard Model (one Higgs doublet) plus the FERMIONS of any light vector-like
  exotics (their scalar partners get masses ~ M_S);
* above M_S: MSSM plus the full chiral superfields of the exotics;
* M_S >= M_string: pure SM running up to the string scale.

Matching at the heterotic string scale (Kaplunovsky, arXiv:hep-th/9205070):
M_string = g_string * 5.27e17 GeV and, for a = Y, 2, 3 with levels (k_Y, 1, 1),

  alpha_a^-1(M_string) = k_a (alpha_string^-1 + Delta_a / 4 pi),

with Delta_a the string thresholds of the unit-normalised couplings (Y / sqrt(k_Y)), as in R248.
A universal threshold only redefines alpha_string: as in R248 we fix Delta_Y = 0. The needed
thresholds are then

  x = (Delta_2 - Delta_Y) / 4 pi = alpha_2^-1 - alpha_Y^-1 / k_Y,
  y = (Delta_3 - Delta_2) / 4 pi = alpha_3^-1 - alpha_2^-1          (all at M_string),

obtained by running the MEASURED couplings up from M_Z. This is the same convention as
strings4d.gauge_running.ky_needed (R248), which this module reproduces at M_S = 1 TeV.

Threshold structure (R233, R248, R331): Delta_a = b'_a^(2) X_2 + b'_a^(3) X_3 (+ universal),
X_i > 0 for the geometric reference. The columns are
c_i = (b'_2 - b'_Y, b'_3 - b'_2)^(i) and the model fits iff 4 pi (x, y) = c_2 X_2 + c_3 X_3.

Running: GUT-normalised alpha_1 = (5/3) alpha_Y as the variable (k_Y enters only the matching);
one loop is exact piecewise-linear; two loops use the Machacek-Vaughn SM and Martin-Vaughn MSSM
coefficients and the RK4 integrator of strings4d.gauge_running (top Yukawa at one loop; the
exotics enter at one loop only). DR-bar <-> MS-bar at M_S (at M_string when M_S >= M_string).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction

import numpy as np

from strings4d import gauge_running as G

F = Fraction
LN_KAP = math.log(G.KAPLUNOVSKY)
GAUGE_ONLY = np.array([-3.0 * c for c in G.CASIMIR_G])
B_MSSM, BB_MSSM = G.susy_betas(G.MSSM)


@dataclass
class Extra:
    """A vector-like exotic of mass `mass` (GeV), given by its chiral superfields (SUSY
    content). Below M_S only its fermions run: one-loop Delta b = (2/3) of the SUSY value."""

    mass: float
    chiral: list
    label: str = ""

    def db_susy(self) -> np.ndarray:
        return G.susy_betas(self.chiral)[0] - GAUGE_ONLY


def measured_inverse(sin2: float = G.SIN2_MZ, alpha_s: float = G.ALPHA_S_MZ) -> np.ndarray:
    """GUT-normalised alpha_i^-1(M_Z) from alpha_em^-1(M_Z), sin^2 theta_W and alpha_s."""
    aem = G.ALPHA_EM_INV_MZ
    return np.array([0.6 * aem * (1 - sin2), aem * sin2, 1 / alpha_s])


def _segments(m_s: float, mu_end: float, extras):
    """Scales where the content changes, between M_Z and mu_end."""
    marks = {m_s} | {e.mass for e in extras}
    return [m for m in sorted(marks) if G.M_Z < m < mu_end] + [mu_end]


def run_up(mu_end: float, m_s: float, extras=(), two_loop: bool = False,
           sin2: float = G.SIN2_MZ, alpha_s: float = G.ALPHA_S_MZ) -> np.ndarray:
    """alpha_i^-1(mu_end) (GUT-normalised, DR-bar above M_S) from the measured values."""
    a = measured_inverse(sin2, alpha_s)
    yt2 = G.YT_MZ ** 2
    mu = G.M_Z
    for nxt in _segments(m_s, mu_end, extras):
        mid = math.sqrt(mu * nxt)
        susy = mid > m_s
        light = [e for e in extras if e.mass < mid]
        if susy:
            b, bb = G.susy_betas(G.MSSM + [c for e in light for c in e.chiral])
            cyt = G.MSSM_YT
        else:
            b = G.SM_B + sum((2 / 3 * e.db_susy() for e in light), np.zeros(3))
            bb, cyt = G.SM_BB, G.SM_YT
        if two_loop:
            a, yt2 = G._integrate(a, yt2, math.log(mu), math.log(nxt), (b, bb, cyt), susy, True)
        else:
            a = a - b / (2 * math.pi) * math.log(nxt / mu)
        if not susy and nxt == m_s and nxt < mu_end:
            a = a - np.array(G.CASIMIR_G) / (12 * math.pi)       # MS-bar -> DR-bar
        mu = nxt
    if m_s >= mu_end:
        a = a - np.array(G.CASIMIR_G) / (12 * math.pi)           # match in DR-bar at M_string
    return a


def string_match(k_y: float, m_s: float, extras=(), two_loop: bool = False,
                 sin2: float = G.SIN2_MZ, alpha_s: float = G.ALPHA_S_MZ,
                 kaplunovsky: float = G.KAPLUNOVSKY) -> dict:
    """Self-consistent string scale (Delta_Y = 0: alpha_string^-1 = alpha_Y^-1 / k_Y there) and
    the needed thresholds (x, y). Returns dict(m_string, alpha_string_inv, x, y, a_inv)."""
    au = 25.0
    for _ in range(80):
        ms = math.sqrt(4 * math.pi / au) * kaplunovsky
        a = run_up(ms, m_s, extras, two_loop, sin2, alpha_s)
        new = 5 / 3 * a[0] / k_y
        if new <= 0.05:
            return {"m_string": ms, "alpha_string_inv": float("nan"), "x": float("nan"),
                    "y": float("nan"), "a_inv": [float(v) for v in a]}
        if abs(new - au) < 1e-10:
            break
        au = 0.5 * (au + new)
    return {"m_string": ms, "alpha_string_inv": float(au), "x": float(a[1] - au),
            "y": float(a[2] - a[1]), "a_inv": [float(v) for v in a]}


def predict(k_y: float, m_s: float, extras=(), two_loop: bool = False,
            delta=(0.0, 0.0, 0.0)) -> dict:
    """(sin^2 theta_W, alpha_s) at M_Z for given thresholds delta = (Delta_Y, Delta_2,
    Delta_3) (default none): solve x = (Delta_2 - Delta_Y)/4pi, y = (Delta_3 - Delta_2)/4pi."""
    from scipy.optimize import fsolve

    tx = (delta[1] - delta[0]) / (4 * math.pi)
    ty = (delta[2] - delta[1]) / (4 * math.pi)

    def f(v):
        r = string_match(k_y, m_s, extras, two_loop, v[0], v[1])
        return [r["x"] - tx, r["y"] - ty]

    with np.errstate(all="ignore"):
        s2, als = fsolve(f, [G.SIN2_MZ, G.ALPHA_S_MZ], xtol=1e-11)
    res = f([s2, als])
    ok = max(abs(t) for t in res) < 1e-6 and 0 < als < 5
    return {"sin2": float(s2) if ok else float("nan"),
            "alpha_s": float(als) if ok else float("nan")}


def ky_star(m_s: float, extras=(), two_loop: bool = False,
            kaplunovsky: float = G.KAPLUNOVSKY) -> dict:
    """The hypercharge level for which alpha_Y / k_Y meets alpha_2 at M_string with no
    thresholds (x = 0, alpha_string = alpha_2 there), and the remaining y."""
    au = 40.0
    for _ in range(80):
        ms = math.sqrt(4 * math.pi / au) * kaplunovsky
        a = run_up(ms, m_s, extras, two_loop)
        if abs(a[1] - au) < 1e-10:
            break
        au = 0.5 * (au + a[1])
    return {"k_y": float(5 / 3 * a[0] / a[1]), "m_string": ms, "alpha_string_inv": float(au),
            "y": float(a[2] - a[1])}


def sm_crossing(two_loop: bool = False) -> dict:
    """Scale where alpha_2 = alpha_3 in pure SM running (no SUSY anywhere) and the k_Y that
    would make alpha_Y / k_Y meet them there; also g there and M_string(g) = g * 5.27e17."""
    lo, hi = 1e14, 1e19
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        a = run_up(mid, 1e30, (), two_loop)
        if a[2] < a[1]:
            lo = mid
        else:
            hi = mid
    a = run_up(mid, 1e30, (), two_loop)
    g = math.sqrt(4 * math.pi / a[1])
    return {"m_23": mid, "alpha_inv": float(a[1]), "k_y": float(5 / 3 * a[0] / a[1]),
            "m_string_kaplunovsky": g * G.KAPLUNOVSKY}


# ------------------------------------------------------------------ threshold structure

@dataclass
class Model:
    """b' of the two N = 2 planes in the order (Y unit-normalised, SU(2), SU(3))."""

    name: str
    k_y: Fraction
    bp2: tuple
    bp3: tuple

    def columns(self) -> np.ndarray:
        c = [(b[1] - b[0], b[2] - b[1]) for b in (self.bp2, self.bp3)]
        return np.array(c, dtype=float).T      # columns c_2, c_3


def fit_planes(model: Model, x: float, y: float) -> dict:
    """X_2, X_3 with 4 pi (x, y) = c_2 X_2 + c_3 X_3 (least squares if singular), and whether
    the needed point lies in the cone X_2, X_3 >= 0 (exact cone test, works if singular)."""
    c = model.columns()
    t = 4 * math.pi * np.array([x, y])
    sol, *_ = np.linalg.lstsq(c, t, rcond=None)
    resid = float(np.linalg.norm(c @ sol - t))
    return {"X2": float(sol[0]), "X3": float(sol[1]), "residual": resid,
            "in_cone": in_cone(c, t)}


def in_cone(c: np.ndarray, t: np.ndarray, tol: float = 1e-9) -> bool:
    """Is t a non-negative combination of the two columns of c?"""
    from scipy.optimize import nnls

    _, r = nnls(c, t)
    return bool(r <= tol * max(1.0, float(np.linalg.norm(t))))


P2 = Model("P2 (R230/R294)", F(5, 3), (F(48, 5), 0, 0), (15, 15, 15))
K53_NEW = Model("k_Y = 5/3 nuevo (R327)", F(5, 3), (4, 12, 4), (F(171, 10), 9, 9))
R327_19_9 = Model("R327 k_Y = 19/9", F(19, 9), (F(36, 19), 12, 4), (F(243, 19), 9, 9))
R327_8_3 = Model("R327 k_Y = 8/3", F(8, 3), (10, 12, 4), (F(267, 16), 15, 15))


def r248_models(path) -> list[Model]:
    """The 58 (pair, Y) rows of R248 (tests/data/astra_line14_screen.json)."""
    import json

    with open(path) as fh:
        rows = json.load(fh)
    return [Model(f"{r['p']} {tuple(r['pair'])}", F(r["ky"]), tuple(r["bp2"]), tuple(r["bp3"]))
            for r in rows]


def plane2_colour_weak_vector_part(c_colour: int, c_weak: int) -> int:
    """Vector-multiplet part of (b'_3 - b'_2) on an N = 2 plane, -2 (C(G_c) - C(G_w)), with
    G_c, G_w the simple factors of the plane's gauge group holding colour and weak SU(2)."""
    return -2 * (c_colour - c_weak)


def p2_exotics(path, q_mass: float | None = None) -> list[Extra]:
    """The heavy vector-like states of the R175/R226 vacuum of P2 (string normalisation,
    tropical masses), plus the massless-to-degree-8 Q + Qbar pair at q_mass if given."""
    data = G.load_edges(path)
    ths = G.vacuum_thresholds(data, G.fi_log_a("string"), 4.4e17)
    out = [Extra(t.mass, t.chiral, t.label) for t in ths]
    if q_mass is not None:
        out.append(Extra(q_mass, G.Q_PAIR, "Q pair"))
    return out
