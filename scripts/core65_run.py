"""core-65 slow part: V16 mass matrices, light Higgs, top Yukawa, thresholds (R1000-R1006).

Usage: python scripts/core65_run.py  (about 1 minute, one process; local/core65/summary.json)
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from strings4d import core_fiftyone as c51  # noqa: E402
from strings4d import core_sixtyfive as m  # noqa: E402

OUT = ROOT / "local" / "core65"
SEEDS = range(4)


def spectra(T, vac, seed):
    out = {}
    for comp in "DLQUE":
        rows, cols, M = m.mass_matrix(T, comp, vac, seed)
        out[comp] = (rows, cols, M)
    return out


def main():
    t0 = time.time()
    res: dict = {"residual": {}}
    for name, v in (("min", m.VMIN), ("V16", m.V16)):
        for kind in ("5", "10"):
            r = m.residual_allowed(v, kind)
            res["residual"][f"{name}/{kind}"] = {c: [x["n_allowed"], x["rank"]]
                                                 for c, x in r.items()}
    T = m.pair_table(m.V16, 7)
    res["tropical"] = {c: m.tropical_exponents(m.order_matrix(T, c)[2]) for c in "DLQUE"}
    res["col4"] = {str(k): v for k, v in m.column_support(T, "L", m.H_TOP).items()}
    ytab = m.up_table(m.V16, 3)
    res["up_orders"] = sorted([list(k) + [v[0]] for k, v in ytab.items()], key=lambda t: t[3])
    res["up_h4_dmax6"] = {str(k): v[0] for k, v in m.up_table(m.V16, 6, (m.H_TOP,)).items()}
    print("tables", round(time.time() - t0, 1), flush=True)

    scan = []
    for eps in (0.2, 0.3):
        for r in (0.8, 0.5, 1e-3, 0.0):
            vac = m.vacuum_point(eps, r)
            for seed in SEEDS:
                sp = spectra(T, vac, seed)
                rows, cols, ML = sp["L"]
                lm = m.light_modes(ML, cols)
                sD = np.linalg.svd(sp["D"][2], compute_uv=False)
                row = {"eps": eps, "r": r, "seed": seed,
                       "L_low": [float(x) for x in sorted(lm["sv"])[:4]],
                       "D_low": [float(x) for x in sorted(sD)[:4]],
                       "n_L_below_1e-15": int(sum(1 for x in lm["sv"] if x < 1e-15)),
                       "lightest_doublet": lm["dominant"], "h4_sq": lm["h4_sq"]}
                if r > 0:
                    row["h4_bound"] = m.h4_bound(ML, rows, cols)
                    Ys = m.yukawa_matrices(ytab, vac, seed)
                    e4 = np.zeros(len(cols), dtype=complex)
                    e4[cols.index(m.H_TOP)] = 1
                    for nl in (3, 4):
                        PQ = m.light_projector(sp["Q"][2], nl)
                        PU = m.light_projector(sp["U"][2], nl)
                        row[f"yA_{nl}"] = m.y_eff(Ys, lm["h"], cols, PQ, PU)["sv"][:3]
                        row[f"yB_{nl}"] = m.y_eff(Ys, e4, cols, PQ, PU)["sv"][:3]
                    svs = {}
                    for comp in "DLQUE":
                        s = np.linalg.svd(sp[comp][2], compute_uv=False)
                        svs[comp] = [float(x) if x > 1e-20 else eps ** 12 for x in s]
                    th = m.susy_thresholds(svs)
                    th_nodrop = m.susy_thresholds(svs, drop_light_doublet=False)
                    row["sv"] = svs
                    row["unif_tuned"] = c51.unify_susy(th)
                    row["unif_tuned_adj_MSUSY"] = c51.unify_susy(
                        th + [("G", 1, 1e3), ("T", 1, 1e3)])
                    row["unif_tuned_adj_3.5e13"] = c51.unify_susy(
                        th + [("G", 1, 3.5e13), ("T", 1, 3.5e13)])
                    row["unif_no_light_higgs"] = c51.unify_susy(th_nodrop)
                    row["n_pieces_below_2e16"] = sum(1 for x in th if x[2] < 2e16)
                scan.append(row)
                print(eps, r, seed, "L_low", [f"{x:.1e}" for x in row["L_low"][:2]],
                      "D_low", [f"{x:.1e}" for x in row["D_low"][:2]],
                      f"#{row['lightest_doublet']}", f"h4^2 {row['h4_sq']:.1e}",
                      "yA", [f"{x:.1e}" for x in row.get("yA_3", [])[:2]],
                      "yB", [f"{x:.6f}" for x in row.get("yB_3", [])[:2]],
                      "as", row.get("unif_tuned", {}).get("alpha_s"), flush=True)
    res["scan"] = scan
    res["MSSM"] = c51.unify_susy([])
    res["seconds"] = round(time.time() - t0, 1)
    OUT.mkdir(parents=True, exist_ok=True)

    def conv(o):
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        if isinstance(o, float) and math.isnan(o):
            return None
        raise TypeError(type(o))
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, default=conv))
    print("done", res["seconds"])


if __name__ == "__main__":
    main()
