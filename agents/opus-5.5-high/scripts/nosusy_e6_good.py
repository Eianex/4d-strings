# ruff: noqa: E501, E741
r"""Strings whose three families can have mass and whose extra pairs are not protected by the two halves; distance to the meeting of the forces  (task nosusy-e6).

Distance: smallest largest gap in 1/a3, 1/a2, 1/aY at M_s with free pair masses above 1 TeV and 1/alpha >= 2.  Also: number of extra Q pairs that the forces need for each k_Y.
Run: python FILE PARITY.json GOOD.json DATA.json
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_e6_forces import MZ, SM, A, beta, join
from scipy.optimize import linprog

NAME = {(3, 2, .167): "Q", (3, 1, .667): "u", (3, 1, -.333): "d", (1, 2, .5): "L", (1, 1, 1.): "e"}


def halves(x):
    return tuple("".join(sorted(NAME.get(tuple(t[:3]), "*") for t in x[k])) for k in ("a0", "a1"))


def gap(pr, kY, tev=1e3, xmin=2.):
    ks = list(pr)
    b, n = np.array([beta(k) for k in ks]).reshape(-1, 3) / (2 * np.pi), len(ks)
    best = (99., 0.)
    for x in np.arange(xmin, 25, 1.):
        Ms = 5.27e17 * np.sqrt(4 * np.pi / x)
        t = np.log(Ms / MZ)
        need = A - SM / (2 * np.pi) * t - np.array([1, 1, kY]) * x
        r = linprog(np.r_[np.zeros(n), 1], A_ub=np.vstack([np.c_[b.T, -np.ones(3)], np.c_[-b.T, -np.ones(3)]]), b_ub=np.r_[need, -need],
                    bounds=[(0, pr[k] * np.log(Ms / tev)) for k in ks] + [(0, None)], method="highs")
        best = min(best, (round(float(r.fun), 2), float(x)))
    return best


if __name__ == "__main__":
    o = json.loads(open(sys.argv[1]).read())
    z = [x for x in o if x["extra"] == 0]
    print("no protected extra matter:", len(z), "solutions", len({tuple(x["V"]) for x in z}), "strings; halves and forces:", Counter((halves(x), bool(x["join"])) for x in z))
    good, seen = [], {}
    for x in z:
        if "Qdu" in {"".join(c for c in h if c in "Qdu") for h in halves(x)} and "Le" in {"".join(c for c in h if c in "Le") for h in halves(x)}:
            k = x["kY"], json.dumps(x["pairs"])
            if k not in seen:
                seen[k] = gap({tuple(t[:3]): t[3] for t in x["pairs"]}, x["kY"])
            good.append((seen[k], x))
    good.sort(key=lambda t: t[0][0])
    print("all masses allowed:", len(good), "solutions", len({tuple(x["V"]) for _, x in good}), "strings; smallest gap by k_Y", {k: min(m[0] for m, x in good if x["kY"] == k) for k in {x["kY"] for _, x in good}})
    q = Counter((x["kY"], sum(t[3] for t in x["pairs"] if t[:2] == [3, 2] and abs(t[2] - .1667) < .001)) for _, x in good)
    print("extra Q pairs:", sorted(q.items()))
    for k in (5 / 3, 3, 13 / 3, 17 / 3, 23 / 3, 29 / 3):
        for n in np.arange(0, 12, .25):
            j = join({(3, 2, .1667): n, (3, 1, -.3333): 99, (1, 2, .5): 99, (3, 1, .6667): 99, (1, 1, 1.): 99}, k)
            if j:
                break
        print("k_Y", round(k, 3), "extra Q pairs needed at 1 TeV with free numbers of all the others:", n)
    with open(sys.argv[2], "w") as f:
        json.dump(good, f)
    with open(sys.argv[3], "w") as f:
        f.write("[\n" + ",\n".join(json.dumps({"V": x["V"], "algebra": "".join(x["algebra"]), "c": x["c"], "w": x["w"], "kY": x["kY"], "halves": halves(x), "pairs": x["pairs"], "gap": m[0]}) for m, x in good) + "\n]\n")
