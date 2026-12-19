"""R234: P2 vacua with lighter colour triplets / heavier (1,2)_0 doublets, and the running with the
true string thresholds (R230-R233).

Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/astra-line12.md.

Reuses the R175/R226 machinery (strings4d.gauge_running, the mass monomials of
tests/data/astra_line11_p2_edges.json). Two searches over the D-flat cone (points near its
vertices, unlike the interior sample of R227):

1. maximise y = Delta_3 - Delta_2 of the heavy exotics (string normalisation of the vevs):
   random cone points from 1-3 LP vertices, then a hill climb mixing in single vertices;
2. minimise chi (distance of (sin^2, alpha_s) from the measured values, tolerance
   (0.002, 0.005)) over: cone point, vev normalisation between M_Planck and M_string, an
   overall mass factor in [1/10, 100] (capped at M_string), M_SUSY in 1-10 TeV and the mass of
   the Q pair (optimised); one loop with the DKL thresholds of the true b' at the symmetric
   point (X_2 = X_3 = 2.07), and without string thresholds.

Usage: python scripts/astra_line12_search.py OUT.json [restarts] [seed]   (~6 min at 30)
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

import strings4d.gauge_running as G  # noqa: E402
import strings4d.string_thresholds as T  # noqa: E402

EDGES = ROOT / "tests" / "data" / "astra_line11_p2_edges.json"
TOL = (0.002, 0.005)
BP2, BP3 = (9.6, 0.0, 0.0), (15.0, 15.0, 15.0)          # (Y, SU(2), SU(3)), R230
M_S = 4.4e17


def chi(r) -> float:
    if not r["perturbative"]:
        return math.inf
    return math.hypot((r["sin2"] - G.SIN2_MZ) / TOL[0], (r["alpha_s"] - G.ALPHA_S_MZ) / TOL[1])


def thresholds(data, w, u, shift):
    la_s, la_p = G.fi_log_a("string"), G.fi_log_a("planck")
    la = la_p + u * (la_s - la_p)
    msc = math.exp(math.log(M_S) + (1 - u) * math.log(G.M_PLANCK_RED / M_S))
    ths = G.vacuum_thresholds(data, la, msc, weights=list(w), shift=shift)
    return [G.Threshold(min(t.mass, M_S), t.chiral) for t in ths]


def fit(ths, msusy, delta):
    best = (math.inf, None, None)
    for lm in np.linspace(math.log10(msusy), 17.6, 30):
        r = G.one_loop_prediction(ths + [G.Threshold(10 ** lm, G.Q_PAIR)], msusy, delta=delta)
        c = chi(r)
        if c < best[0]:
            best = (c, float(lm), r)
    return best


def perturb(data, rng, w, scale=0.4):
    w1 = np.array(G.dflat_cone_sample(data, rng, n_vertices=1))
    lam = rng.uniform(0, scale)
    return (1 - lam) * w + lam * w1 / w1[-1] * w[-1]


def max_y(data, rng, n0=150, n1=150):
    best_y, best_w = -math.inf, None
    for _ in range(n0):
        w = np.array(G.dflat_cone_sample(data, rng, n_vertices=int(rng.integers(1, 4))))
        s = G.one_loop_shift(thresholds(data, w, 1.0, 0.0), M_S)
        if s[2] - s[1] > best_y:
            best_y, best_w = s[2] - s[1], w
    for _ in range(n1):
        w = perturb(data, rng, best_w, 0.5)
        s = G.one_loop_shift(thresholds(data, w, 1.0, 0.0), M_S)
        if s[2] - s[1] > best_y:
            best_y, best_w = s[2] - s[1], w
    s = G.one_loop_shift(thresholds(data, best_w, 1.0, 0.0), M_S)
    return best_y, [round(float(x), 4) for x in s], best_w


def search(data, rng, restarts, climbs, delta):
    best, rows = None, []
    for _ in range(restarts):
        w = np.array(G.dflat_cone_sample(data, rng, n_vertices=int(rng.integers(1, 4))))
        u, ms = rng.uniform(), 10 ** rng.uniform(3, 4)
        sh = rng.uniform(-math.log(10), math.log(100))
        c, lm, r = fit(thresholds(data, w, u, sh), ms, delta)
        for _ in range(climbs):
            wn = perturb(data, rng, w)
            un = min(1.0, max(0.0, u + rng.normal(0, 0.1)))
            shn = min(math.log(100), max(-math.log(10), sh + rng.normal(0, 0.3)))
            msn = min(1e4, max(1e3, ms * math.exp(rng.normal(0, 0.3))))
            cn, lmn, rn = fit(thresholds(data, wn, un, shn), msn, delta)
            if cn < c:
                w, u, sh, ms, c, lm, r = wn, un, shn, msn, cn, lmn, rn
        s = G.one_loop_shift(thresholds(data, w, u, sh), M_S)
        rows.append({"chi": c, "y": float(s[2] - s[1]), "x": float(s[1] - s[0])})
        if math.isfinite(c) and (best is None or c < best["chi"]):
            best = {"chi": round(c, 3), "log10_mq": round(lm, 2), "u": round(u, 3),
                    "shift": round(sh, 3), "m_susy": round(ms, 1),
                    "sin2": round(r["sin2"], 5), "alpha_s": round(r["alpha_s"], 5),
                    "alpha_u_inv": round(float(r["alpha_u_inv"]), 3),
                    "exotic_shift_a1_a2_a3": [round(float(x), 3) for x in s]}
    return best, rows


def main():
    out_path = Path(sys.argv[1])
    restarts = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    data = G.load_edges(EDGES)
    rng = np.random.default_rng(seed)
    y, s, _ = max_y(data, rng)
    print("max y", y, s, flush=True)
    out = {"seed": seed, "restarts": restarts, "tolerance": TOL,
           "max_y_exotics": round(float(y), 4), "max_y_shift_a1_a2_a3": s[:3],
           "needed_xy_one_loop_1tev": [round(x, 4) for x in G.needed_shift(1e3)]}
    delta = tuple(float(x) for x in T.dkl_delta(BP2, BP3, 2.07, 2.07))
    for name, dl in (("dkl_symmetric_point", delta), ("no_string_thresholds", (0.0, 0.0, 0.0))):
        best, rows = search(data, rng, restarts, 25, dl)
        ys = [r["y"] for r in rows]
        nonpert = sum(1 for r in rows if not math.isfinite(r["chi"]))
        out[name] = {"no_perturbative_solution": nonpert,
                     "delta": [round(x, 4) for x in dl], "best": best,
                     "fits": sum(1 for r in rows if r["chi"] <= 1.0),
                     "y_range": [round(min(ys), 3), round(max(ys), 3)]}
        print(name, json.dumps(out[name]), flush=True)
    out["fits"] = sum(out[k]["fits"] for k in ("dkl_symmetric_point", "no_string_thresholds"))
    out["best"] = min((out[k]["best"] for k in ("dkl_symmetric_point", "no_string_thresholds")),
                      key=lambda b: b["chi"])
    out_path.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
