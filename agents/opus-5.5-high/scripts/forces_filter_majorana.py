# ruff: noqa: E501, E741
r"""Check while integrating forces-filter: does "no extra massless U(1)" imply that charges allow every Majorana mass?  (integration 55, R10383 and R10392)

For each parity of a string with a cubic top, D = 0 and no extra U(1): is minus the charge of (L H_u)(L H_u) a sum of charges of the fields on, with coefficients >= 0 (real numbers, a weaker request than whole numbers)?
sum X p = -A/12 puts -A in the cone of the fields on (A = anomalous charge), not +A.  So the cone can be one-sided although its span is everything.
Run: python forces_filter_majorana.py OUT.json
"""
import json
import sys
from pathlib import Path

import numpy as np
from forces_filter_parity import left, load, neutrinos
from scipy.optimize import nnls
from sixth_susy_look import cubic_ranks
from sixth_susy_parity import Even, parities

DATA = Path(__file__).resolve().parents[1] / "data"
M37 = [17, 0, 33, 25, 24, 3]


def cone(on, q):
    """Distance from q to the cone of the rows of on."""
    return float(nnls(on.T, q)[1])


def main(path):
    r = next(x for x in json.load(open(DATA / "forces_filter.json"))["pass both"] if x["V"] == M37)
    M = load(r)
    _, X, Z = parities(M)
    fam = np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")])
    K = np.vstack([M.c, M.w])
    out = np.eye(M.P.shape[1]) - np.linalg.pinv(K) @ K
    seen, rows = set(), []
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        k = (odd[M.at["N"]].tobytes(), odd[fam].tobytes())
        if k in seen:
            continue
        seen.add(k)
        if not cubic_ranks(M, odd)["up"][0]:
            continue
        v = Even(M, odd, r["confining"])
        if not len(v.p) or not v.solvable():
            continue
        v.prepare()
        if left(v):
            continue
        on = v.p[v.i]
        L, H = M.at["L-"][odd[M.at["L-"]]], M.at["Hu-"][~odd[M.at["Hu-"]]]
        q = [(M.P[x] + M.P[y] + 2 * M.P[h]) @ out for x in L for y in L for h in H]
        rows.append({"neutrinos with a Majorana mass": int(neutrinos(v, odd)),
                     "charges outside the real span": sum(float(np.linalg.norm(t - np.linalg.pinv(on) @ on @ t)) > 1e-6 for t in q),
                     "terms": len(q), "terms outside the cone": sum(cone(on, -t) > 1e-6 for t in q),
                     "distance of -A and of A": [round(cone(on, -v.A), 4), round(cone(on, v.A), 4)]})
    bad = [x for x in rows if x["neutrinos with a Majorana mass"] == 0]
    res = {"string": M37, "parities with cubic top, D = 0 and no extra U(1)": len(rows), "of them with no Majorana mass at any order": len(bad), "those": bad,
           "least neutrinos in the others": min(x["neutrinos with a Majorana mass"] for x in rows if x not in bad)}
    json.dump(res, open(path, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
