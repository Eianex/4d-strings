"""core-52 (R870-R875): two-loop non-SUSY unification of P47 with a light vector-like quark
doublet Q; writes tests/data/core52_unification.json.

Usage: python scripts/core52_scan.py        (about 3 minutes)
Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

import numpy as np  # noqa: E402

from strings4d import core_fiftytwo as c  # noqa: E402

MQS = [1.0e3, 1.5e3, 2.0e3, 3.0e3, 5.0e3, 1.0e4]
LOGS = [3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 7.0, 8.0]


def rnd(x):
    if isinstance(x, dict):
        return {k: rnd(v) for k, v in x.items()}
    if isinstance(x, list | tuple):
        return [rnd(v) for v in x]
    if isinstance(x, float):
        return float(f"{x:.6g}")
    return x


def q_alone_upper() -> float:
    """Largest m_Q (Q alone, two loops) with M_12 above the proton bound (bisection)."""
    lo, hi = 3.0, 8.0
    for _ in range(30):
        m = 0.5 * (lo + hi)
        nd = c.needed_delta([("Q", 1, 10 ** m)], True)
        ok = nd["M_X"] >= 4.0e15 * math.sqrt(40.0 / nd["alpha_X_inv"])
        lo, hi = (m, hi) if ok else (lo, m)
    return lo


def main():
    out = {"inputs": {"alpha_em_inv": c.ALPHA_EM_INV, "sin2": c.SIN2, "alpha_s": c.ALPHA_S,
                      "sigma_sin2": c.SIGMA_SIN2, "sigma_alpha_s": c.SIGMA_ALPHA_S}}
    out["sm"] = {"one_loop": c.fit([], False), "two_loop": c.fit([], True)}
    # Q alone: one vs two loops, needed non-universal threshold at M_12
    qa = []
    for x in LOGS:
        th = [("Q", 1, 10 ** x)]
        nd1, nd2 = c.needed_delta(th, False), c.needed_delta(th, True)
        qa.append({"log10_mQ": x, "fit_1loop": c.fit(th, False), "fit_2loop": c.fit(th, True),
                   "need_1loop": nd1, "need_2loop": nd2,
                   "proton_bound": 4.0e15 * math.sqrt(40.0 / nd2["alpha_X_inv"]),
                   "two_loop_shift_at_1e16": c.two_loop_shift(th, 1e16),
                   "m_string_min": c.m_string(nd2["alpha_X_inv"], nd2["M_X"]),
                   "m_string_max": c.m_string(nd2["alpha_X_inv"], nd2["M_X"], 20, 3)})
    out["q_alone"] = qa
    out["q_alone_log10_upper_proton"] = q_alone_upper()
    out["gut_threshold_band_factor3"] = c.gut_threshold_band()
    # patterns: fixed core-49 partner and re-optimised partner (grid), 1-10 TeV, both loops
    pats = {}
    for pat in c.PATTERNS:
        if pat == "Q":
            continue
        pats[pat] = {"one_loop": c.scan_mq(pat, MQS, False),
                     "two_loop": c.scan_mq(pat, MQS, True)}
    out["patterns_1_10TeV"] = pats
    # window: re-optimised partner, two loops, m_Q up to 1e12
    win = {}
    for pat in ("Q+D", "Q+G", "Q+2D", "Q+sG"):
        rows = c.scan_mq(pat, [10 ** x for x in (3, 4, 5, 5.5, 6, 7, 8, 10, 12)], True,
                         partner_grid=np.arange(3.0, 16.01, 0.25))
        win[pat] = [{"log10_mQ": math.log10(r["m_Q"]), "dev": r["refit"]["dev"],
                     "log10_partner": r["refit"]["log10_partner"], "M_X": r["refit"]["M_X"]}
                    for r in rows]
    out["window_two_loop"] = win
    # exact solutions (alpha_s = 0.1180 and sin^2 = 0.23121 reproduced exactly)
    ex = {}
    for pat in ("Q+D", "Q+G", "Q+2D", "Q+sG"):
        ex[pat] = {}
        for mq in (1.5e3, 1.0e4, 1.0e5, 1.0e6):
            sols = c.exact_partner(pat, mq)
            for s in sols:
                s["m_string_min"] = c.m_string(s["alpha_X_inv"], s["M_X"])
                s["m_string_max"] = c.m_string(s["alpha_X_inv"], s["M_X"], 20, 3)
            ex[pat][f"{mq:g}"] = sols
        ex[pat]["one_loop_1.5e3"] = c.exact_partner(pat, 1.5e3, two_loop=False)
    out["exact_two_loop"] = ex
    (ROOT / "tests/data/core52_unification.json").write_text(json.dumps(rnd(out), indent=1))
    print(json.dumps(rnd({k: out[k] for k in ("q_alone_log10_upper_proton",
                                              "gut_threshold_band_factor3", "exact_two_loop")}),
                     indent=1))


if __name__ == "__main__":
    main()
