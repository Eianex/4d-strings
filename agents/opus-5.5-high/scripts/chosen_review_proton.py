# ruff: noqa: E501
"""Proton decay by dimension 6 at a certified vacuum when the masses of the light colour triplets are chosen by hand.

Usage: chosen_review_proton.py TABLE VACUA NAME OUT [LOG10 OF m_S]

The vevs are not touched. For each of twelve draws (seeds 100 to 111) the input of the proton routine
(a2cubed_28_joint.proton, through b565_walk.proton) is captured, and the j lightest of the triplets that mediate
the decay (the even d pairs, `S`) are raised to 2e16 GeV, j = 0, 1, 2, ... The least j with the rate of dimension 6
under its limit is the number of chosen masses that the proton asks for. Dimension 5 is given at the same time.
"""

import json
import sys

import a2cubed_28_joint as jt
import a2cubed_alist_walk as aw
import b565_top_rule_walk as tw
import b565_walk as bk
import numpy as np

HEAVY = 2e16


def main(table, vacua, name, out, lms=10.0):
    rec = json.loads(open(vacua, encoding="utf8").read())[name]
    d, m, p = tw.setup(table, rec["degree of W"])
    m.draw(np.random.default_rng(rec["seed"]))
    v = np.array([complex(*z) for z in rec["certified"]["v"]])
    seen, old = [], bk.proton

    def catch(z):
        seen.append(z)
        return old(z)

    bk.proton = catch
    rows = []
    for seed in range(100, 112):
        p.draw(np.random.default_rng(seed))
        seen.clear()
        p.numbers(v, True)
        z = seen[-1]
        s = np.array(z["S"], float)
        order, row = np.argsort(s), {"draw": seed, "log10 triplet masses GeV": np.round(np.log10(aw.MS * np.sort(s)), 2).tolist(), "log10 rate over limit (dim 5, dim 6) by j": []}
        for j in range(len(s) + 1):
            t = s.copy()
            t[order[:j]] = np.maximum(t[order[:j]], HEAVY / aw.MS)
            with np.errstate(all="ignore"):
                row["log10 rate over limit (dim 5, dim 6) by j"].append([round(x, 2) for x in jt.proton(z | {"S": t}, 10 ** float(lms))])
        ok = [j for j, (_, p6) in enumerate(row["log10 rate over limit (dim 5, dim 6) by j"]) if p6 <= 0]
        row["least j for dimension 6"] = ok[0] if ok else None
        rows.append(row)
        print(name, "draw", seed, "triplets", row["log10 triplet masses GeV"], "least j", row["least j for dimension 6"], row["log10 rate over limit (dim 5, dim 6) by j"], flush=True)
    try:
        q = json.loads(open(out, encoding="utf8").read())
    except FileNotFoundError:
        q = {}
    q[f"{name}, m_S 1e{lms} GeV"] = {"triplets raised to GeV": HEAVY, "draws": rows, "least j by draw": [r["least j for dimension 6"] for r in rows]}
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(q, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
