# ruff: noqa: E501
r"""Before and after the computed coefficients: the scores of the carried points and how much they depend on the draws (task exact-higher, section 4).

Reads the lines of exact_higher_apply.py carry. For each point (A = best certified point, B = degree-10 vacuum) and each score of b565_descent.SCORES:
median over the six draws of the mass terms in each draw of W, the range (max - min) of that median over the draws of W, and the mean range over the six draws of the masses,
before (old table, random coefficients of degree >= 5) and after (degree 5 and 6 computed).
Run: python FILE NEW.jsonl OUT.json
"""

import json
import sys

import numpy as np

SCORES = ("log mu GeV", "top weight", "log least Q d octet", "log least e", "log least L W3", "forces", "dim 5", "dim 6", "log up/top", "log charm/top", "log bottom/top", "log tau/bottom", "log nu eV", "log y_t")
KEY = "scores before, six draws of the masses (names in b565_descent.SCORES)"


def main(path, out):
    recs, six = {}, {}
    for r in map(json.loads, open(path, encoding="utf8")):
        if r.get("solved"):
            recs[r["tag"]] = r
        elif r.get("kind", "").startswith("six draws"):
            six[r["tag"]] = r
    res = {"note": "Scores are log10 except top weight and forces. range over W draws: max - min of the median over six mass draws; range over mass draws: mean over the W draws of (max - min).", "points": {}}
    for name in ("A", "B"):
        rows = sorted((r["draw"], r, six[t]) for t, r in recs.items() if f"| {name}," in t and t in six)
        if not rows:
            continue
        before = np.array([r[KEY] for _, r, _ in rows], float)        # draws of W x six draws of masses x scores
        after = np.array([s["scores (names in SCORES)"] for _, _, s in rows], float)
        tab = {}
        for k, nm in enumerate(SCORES):
            b, a = before[:, :, k], after[:, :, k]
            tab[nm] = {"median before, by draw of W": np.round(np.median(b, 1), 3).tolist(), "median after": np.round(np.median(a, 1), 3).tolist(),
                       "range over W draws: before, after": [round(float(np.ptp(np.median(b, 1))), 3), round(float(np.ptp(np.median(a, 1))), 3)],
                       "range over mass draws: before, after": [round(float(np.ptp(b, 1).mean()), 3), round(float(np.ptp(a, 1).mean()), 3)]}
        res["points"][name] = {"draws of W": [d for d, _, _ in rows], "V after": [r["V"] for _, r, _ in rows], "relative residual after": [r["relative residual"] for _, r, _ in rows], "generators": [r["generators"] for _, r, _ in rows],
                               "fields on": [r["on"] for _, r, _ in rows], "largest vev after": [round(r["largest vev"], 3) for _, r, _ in rows], "largest change of log10 |v|": [round(r["moved, largest change of log10 |v|"], 3) for _, r, _ in rows],
                               "computed coefficients of W": [r["computed coefficients"] for _, r, _ in rows], "moved by the projection on the hidden invariants: degree 5, all": [[r["moved by the projection, degree 5"], r["moved by the projection, all"]] for _, r, _ in rows],
                               "pass, points 2 to 13, before": [r["numbers before"]["consistent"]["pass, points 2 to 13"] for _, r, _ in rows], "pass, points 2 to 13, after": [s["pass, points 2 to 13"] for _, _, s in rows],
                               "cost after, six draws of the masses": [np.round(s["cost"], 2).tolist() for _, _, s in rows], "numbers after": [r["numbers"]["consistent"] for _, r, _ in rows], "numbers before": [r["numbers before"]["consistent"] for _, r, _ in rows], "scores": tab}
        print("point", name, "draws", res["points"][name]["draws of W"], "V", res["points"][name]["V after"], "moved", res["points"][name]["largest change of log10 |v|"])
        print("  pass before", res["points"][name]["pass, points 2 to 13, before"])
        print("  pass after ", res["points"][name]["pass, points 2 to 13, after"])
        for nm, t in tab.items():
            print(f"  {nm:22s} before {t['median before, by draw of W']} after {t['median after']} | W range {t['range over W draws: before, after']} | mass range {t['range over mass draws: before, after']}")
    json.dump(res, open(out, "w"), indent=1, default=float)


if __name__ == "__main__":
    main(*sys.argv[1:])
