"""Top-down gauge running for any hypercharge level k_Y, with or without spacetime SUSY (R402).

Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/astra-line17.md.

Generalises strings4d.gauge_running.string_prediction (R201: MSSM, k_Y = 5/3) to any k_Y and
any SUSY-breaking scale M_S, including M_S >= M_string (pure Standard Model running, owner
direction of 2026-12-16; strings4d.nosusy_unif). At M_string = g_string * 5.27e17 GeV
(Kaplunovsky, arXiv:hep-th/9205070):

    alpha_Y^-1 = k_Y (alpha_string^-1 + Delta_Y / 4 pi),
    alpha_a^-1 = alpha_string^-1 + Delta_a / 4 pi      (a = 2, 3; levels 1),

with Delta_Y the threshold of the unit-normalised Y / sqrt(k_Y). The GUT-normalised variable
alpha_1 = (5/3) alpha_Y is run down: MSSM (DR-bar) above M_S, Standard Model (MS-bar) below,
two loops with the top Yukawa (Machacek-Vaughn / Martin-Vaughn coefficients of gauge_running),
or one loop. alpha_string is fixed by alpha_em(M_Z) (bisection), y_t(M_string) by y_t(M_Z)
(two outer passes, as in string_prediction). A Landau pole of alpha_3 above M_Z gives
alpha_s = nan ("not perturbative").
"""

from __future__ import annotations

import math

import numpy as np

from strings4d import gauge_running as G


def run_down(alpha_u_inv: float, k_y: float, m_s: float, delta=(0.0, 0.0, 0.0),
             two_loop: bool = True, yt2_string: float = 0.5):
    """alpha_i^-1(M_Z) (GUT-normalised, MS-bar) and y_t^2(M_Z)."""
    ms = math.sqrt(4 * math.pi / alpha_u_inv) * G.KAPLUNOVSKY
    dl = np.asarray(delta, dtype=float) / (4 * math.pi)
    a = np.array([0.6 * k_y * (alpha_u_inv + dl[0]), alpha_u_inv + dl[1], alpha_u_inv + dl[2]])
    yt2 = yt2_string
    b_mssm, bb_mssm = G.susy_betas(G.MSSM)
    mu = ms
    if m_s < ms:
        a, yt2 = _segment(a, yt2, mu, m_s, (b_mssm, bb_mssm, G.MSSM_YT), True, two_loop)
        mu = m_s
    a = a + np.array(G.CASIMIR_G) / (12 * math.pi)          # DR-bar -> MS-bar
    a, yt2 = _segment(a, yt2, mu, G.M_Z, (G.SM_B, G.SM_BB, G.SM_YT), False, two_loop)
    return a, yt2


def _segment(a, yt2, mu0, mu1, betas, susy, two_loop):
    if two_loop:
        with np.errstate(all="ignore"):
            return G._integrate(a, yt2, math.log(mu0), math.log(mu1), betas, susy, True)
    return a - betas[0] / (2 * math.pi) * math.log(mu1 / mu0), yt2


def prediction(k_y: float, m_s: float = 1.0e3, delta=(0.0, 0.0, 0.0),
               two_loop: bool = True) -> dict:
    """sin^2 theta_W(M_Z), alpha_s(M_Z), alpha_string^-1 and M_string for thresholds delta =
    (Delta_Y, Delta_2, Delta_3) (Kaplunovsky convention). m_s >= M_string: pure SM."""
    yt2s = 0.4

    def em(au, yt2):
        try:
            a, y2 = run_down(au, k_y, m_s, delta, two_loop, yt2)
        except (OverflowError, ValueError):
            return float("nan"), None, None
        if not np.all(np.isfinite(a)) or a[0] <= 0 or a[1] <= 0:
            return float("nan"), a, y2
        return 5 / 3 * a[0] + a[1] - G.ALPHA_EM_INV_MZ, a, y2

    for _ in range(2 if two_loop else 1):
        # bracket: alpha_em^-1(M_Z) grows with alpha_string^-1; walk down from weak coupling
        grid = np.geomspace(200.0, 0.5, 120)
        lo = hi = None
        prev = None
        for au in grid:
            f = em(au, yt2s)[0]
            if not math.isfinite(f):
                break
            if f < 0:
                lo, hi = au, prev
                break
            prev = au
        if lo is None or hi is None:
            # alpha_em(M_Z) cannot be reached with a perturbative running
            return {"sin2": float("nan"), "alpha_s": float("nan"),
                    "alpha_u_inv": float("nan"), "m_string": float("nan")}
        for _ in range(60):
            mid = (lo + hi) / 2
            f = em(mid, yt2s)[0]
            if math.isfinite(f) and f < 0:
                lo = mid
            else:
                hi = mid
        au = lo
        if two_loop:
            ylo, yhi = 0.01, 2.0
            for _ in range(30):
                ym = (ylo + yhi) / 2
                _, _, y2 = em(au, ym)
                if y2 is None or not np.isfinite(y2) or y2 > G.YT_MZ ** 2:
                    yhi = ym
                else:
                    ylo = ym
            yt2s = (ylo + yhi) / 2
    _, a, _ = em(au, yt2s)
    aem = 5 / 3 * a[0] + a[1]
    return {"sin2": float(a[1] / aem),
            "alpha_s": float(1 / a[2]) if np.isfinite(a[2]) and a[2] > 0 else float("nan"),
            "alpha_u_inv": float(au),
            "m_string": float(math.sqrt(4 * math.pi / au) * G.KAPLUNOVSKY)}


def both(k_y: float, delta=(0.0, 0.0, 0.0)) -> dict:
    """MSSM (M_S = 1 TeV) and SM-only (M_S above M_string) predictions, one and two loops."""
    out = {}
    for name, m_s in (("mssm", 1.0e3), ("sm", 1.0e30)):
        for loops, tl in (("1l", False), ("2l", True)):
            r = prediction(k_y, m_s, delta, tl)
            out[f"{name}_{loops}"] = {k: (round(v, 5) if math.isfinite(v) else None)
                                      for k, v in r.items()}
    return out
