"""R225-: gauge couplings of the P2 vacuum from the string scale to M_Z.

Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/astra-line11.md.

Uses strings4d.gauge_running and the mass monomials of tests/data/astra_line11_p2_edges.json
(scripts/astra_line11_edges.py). Writes a JSON summary:

* baseline: MSSM with alpha_1 = alpha_2 = alpha_3 at M_string = g * 5.27e17 GeV, one and two
  loops, M_SUSY = 1, 2, 10 TeV;
* qpair: MSSM + the light vector-like Q + Qbar pair at M_Q (two loops);
* vacuum: the heavy vector-like states of the stored R175 vacuum (masses from the tropical
  singular values), FI-fixed vevs with M = M_string or M = M_Planck, with the Q pair at M_SUSY;
* scan: random D-flat weights, O(1) coefficients, vev normalisation between the two, an
  overall mass shift, M_SUSY in 1-10 TeV and M_Q optimised: the best (sin^2, alpha_s) reached.

Usage: python scripts/astra_line11_running.py OUT.json [samples] [seed]   (~3 min at 300)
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

EDGES = ROOT / "tests" / "data" / "astra_line11_p2_edges.json"
TOL = (0.002, 0.005)   # tolerance on (sin^2, alpha_s) used for "fits"


def chi(s2, als) -> float:
    if not (math.isfinite(s2) and math.isfinite(als)):
        return float("inf")
    return math.hypot((s2 - G.SIN2_MZ) / TOL[0], (als - G.ALPHA_S_MZ) / TOL[1])


def brief(r) -> dict:
    if not r.get("perturbative", True) or not math.isfinite(r["sin2"]):
        return {"perturbative": False}
    return {k: (round(float(r[k]), 5) if k != "m_string" else float(f"{r[k]:.4g}"))
            for k in ("sin2", "alpha_s", "alpha_u_inv", "m_string")}


def shifts(ths, ms) -> list[float]:
    s = G.one_loop_shift(ths, ms)
    return [round(float(x), 4) for x in (s[0], s[1], s[2], s[1] - s[0], s[2] - s[1])]


def main():
    out_path = Path(sys.argv[1])
    samples = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    data = G.load_edges(EDGES)
    out: dict = {"inputs": {"alpha_em_inv": G.ALPHA_EM_INV_MZ, "sin2": G.SIN2_MZ,
                            "alpha_s": G.ALPHA_S_MZ, "kaplunovsky": G.KAPLUNOVSKY,
                            "tolerance": TOL}}
    # 1. MSSM baseline
    base = {}
    for ms in (1e3, 2e3, 1e4):
        base[f"{ms:.0e}"] = {"one_loop": brief(G.one_loop_prediction([], ms)),
                             "two_loop": brief(G.string_prediction(G.Setup(m_susy=ms))),
                             "needed_xy_one_loop": [round(x, 4) for x in G.needed_shift(ms)]}
    out["baseline"] = base
    offs = {}
    for ms in (1e3, 1e4):
        r1, r2 = G.one_loop_prediction([], ms), G.string_prediction(G.Setup(m_susy=ms))
        offs[ms] = [b - a for a, b in zip(r1["alpha_inv_mz"], r2["alpha_inv_mz"], strict=True)]
        base[f"{ms:.0e}"]["needed_xy_two_loop"] = [round(x, 4) for x in
                                                   G.needed_shift(ms, offs[ms])]
    print("baseline", json.dumps(base), flush=True)
    # 2. Q pair
    qp = []
    for ms in (1e3, 1e4):
        for lmq in (math.log10(ms), 6, 9, 12, 14, 16):
            r = G.string_prediction(G.Setup(m_susy=ms,
                                            thresholds=[G.Threshold(10 ** lmq, G.Q_PAIR)]))
            qp.append({"m_susy": ms, "log10_mq": lmq, **brief(r)})
    out["qpair"] = qp
    print("qpair", json.dumps(qp), flush=True)
    # 3. the stored vacuum
    vac = {}
    for scale in ("string", "planck"):
        la = G.fi_log_a(scale)
        ths = G.vacuum_thresholds(data, la, 4.4e17 if scale == "string" else G.M_PLANCK_RED)
        frac = G.vacuum_thresholds(data, la, 4.4e17 if scale == "string" else G.M_PLANCK_RED,
                                   kinds=("frac",))
        row = {"eps_range": [math.sqrt(math.exp(la) * w) for w in (2, 90)],
               "log10_masses": sorted(round(math.log10(t.mass), 2) for t in ths),
               "lightest_fractional_gev": min(t.mass for t in frac),
               "one_loop_shift_a1_a2_a3_x_y": shifts(ths, 4.4e17),
               "fractional_only": shifts(frac, 4.4e17)}
        for ms in (1e3, 1e4):
            q = [G.Threshold(ms, G.Q_PAIR)]
            row[f"two_loop_msusy_{ms:.0e}"] = brief(G.string_prediction(
                G.Setup(m_susy=ms, thresholds=ths + q)))
            row[f"one_loop_msusy_{ms:.0e}"] = brief(G.one_loop_prediction(ths + q, ms))
            row[f"one_loop_q_heavy_{ms:.0e}"] = brief(G.one_loop_prediction(
                ths + [G.Threshold(4e17, G.Q_PAIR)], ms))
            row[f"two_loop_q_heavy_{ms:.0e}"] = brief(G.string_prediction(
                G.Setup(m_susy=ms, thresholds=ths + [G.Threshold(4e17, G.Q_PAIR)])))
        vac[scale] = row
        print(scale, json.dumps({k: v for k, v in row.items() if k != "log10_masses"}),
              flush=True)
    out["vacuum"] = vac
    # 4. scan
    rng = np.random.default_rng(seed)
    la_s, la_p = G.fi_log_a("string"), G.fi_log_a("planck")
    best, ys, xs, rows, nonpert = None, [], [], [], 0
    for k in range(samples):
        w = G.dflat_cone_sample(data, rng)
        u = rng.uniform()
        la = la_p + u * (la_s - la_p)
        # suppression mass M between M_Planck (u = 0) and M_string (u = 1), log-linear
        m_scale = math.exp(math.log(4.4e17) + (1 - u) * math.log(G.M_PLANCK_RED / 4.4e17))
        sig = rng.uniform(0, 1.0)
        noise_tab: dict = {}

        def noise(r, c, sig=sig, tab=noise_tab):
            if (r, c) not in tab:
                tab[r, c] = float(rng.normal(0, sig))
            return tab[r, c]
        shift = rng.uniform(-math.log(10), math.log(10))
        msusy = 10 ** rng.uniform(3, 4)
        ths = G.vacuum_thresholds(data, la, m_scale, weights=w, shift=shift, noise=noise)
        sh = G.one_loop_shift(ths, 4.4e17)
        xs.append(float(sh[1] - sh[0]))
        ys.append(float(sh[2] - sh[1]))
        off = np.array(offs[1e3]) + (np.array(offs[1e4]) - np.array(offs[1e3])) * \
            math.log10(msusy / 1e3)
        cand = None
        for lmq in np.linspace(math.log10(msusy), 17.5, 30):
            r = G.one_loop_prediction(ths + [G.Threshold(10 ** lmq, G.Q_PAIR)], msusy)
            if not r["perturbative"] or r["alpha_u_inv"] < 1 or min(r["alpha_inv_mz"]) <= 0:
                continue
            a = np.array(r["alpha_inv_mz"]) + off
            if min(a) <= 0:
                continue
            _, s2, als = G.observables(a)
            c = chi(s2, als)
            if cand is None or c < cand[0]:
                cand = (c, float(s2), float(als), float(lmq), r["alpha_u_inv"])
        if cand is None:
            nonpert += 1
            continue
        rows.append(cand)
        if best is None or cand[0] < best[0]:
            best = cand + (u, sig, shift, msusy, k)
        if k % 50 == 0:
            print(k, best[:5], flush=True)
    out["scan"] = {"samples": samples, "seed": seed, "x_range": [min(xs), max(xs)],
                   "y_range": [min(ys), max(ys)],
                   "best": {"chi": best[0], "sin2": best[1], "alpha_s": best[2],
                            "log10_mq": best[3], "alpha_u_inv": best[4], "u_norm": best[5],
                            "sigma": best[6], "shift": best[7], "m_susy": best[8]},
                   "fits": sum(1 for r in rows if r[0] < 1.0),
                   "no_perturbative_solution": nonpert,
                   "sin2_range": [min(r[1] for r in rows), max(r[1] for r in rows)],
                   "alpha_s_range": [min(r[2] for r in rows), max(r[2] for r in rows)]}
    print("scan", json.dumps(out["scan"]), flush=True)
    out_path.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
