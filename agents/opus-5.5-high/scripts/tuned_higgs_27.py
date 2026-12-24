# ruff: noqa: E501
r"""Task tuned-higgs: one tuned entry in content 27 (baryon triality), published sets of a2cubed_27_sets.json. The light H_u meets H_d and three L of the same charge, so the
block has three more columns than rows: how light can H_u become when ONE entry is changed at will (any factor), or when two, three or four are?
Rules: a2cubed_51_check_rules.py. Run: python FILE SETS.json NUMBER K DRAWS OUT.json"""

import itertools
import json
import sys
from fractions import Fraction
from math import log, pi

import a2cubed_51_check_rules as ru
import numpy as np

GEV = 1.22e18 * 1.12


def main(path, number, k, draws, out):
    s = json.load(open(path, encoding="utf8"))["sets"][int(number)]
    c = ru.Content()
    ids = [c.neutral[tuple(x)] for x in s["set"]]
    v = np.sqrt([float(Fraction(str(x))) / 48 for x in s["|v|^2"]]) / pi
    f = ru.Finder(c, ids, (int(k) + 1) // 2)
    pos = {j: i for i, j in enumerate(ids)}
    h, el = ru.legs(c, "H L")
    ent = {}
    for i, j in np.ndindex(len(h), len(el)):
        for n in range(1, int(k) + 1):
            for t in f.terms([h[i][1], el[j][1]], n):
                ent.setdefault((i, j), []).append([pos[x] for x in t])
    print(s["name"], "H x L", len(h), "x", len(el), "entries", len(ent), "terms", sum(map(len, ent.values())), "vevs", len(v), "|v|", v.min().round(3), v.max().round(3), flush=True)
    rng = np.random.default_rng(7322)
    res = {n: [] for n in range(5)}
    for _ in range(int(draws)):
        x = np.zeros((len(h), len(el)), complex)
        for (i, j), ts in ent.items():
            x[i, j] = sum(np.exp(rng.uniform(-log(3), log(3)) + 2j * pi * rng.random()) * v[t].prod() for t in ts)
        scale = np.linalg.norm(x, axis=1)
        w = np.flatnonzero(scale > 0)
        # the light H_u: left vector of the smallest singular value; its residual masses with every column, after the heavy pairs are integrated out
        u, sv, _ = np.linalg.svd(x)
        res[0].append(sv[-1] * GEV)
        row = min(w, key=lambda i: scale[i])
        r = np.delete(x, row, 0)
        q = np.linalg.svd(r)[2][len(r):].conj().T  # columns that stay light without this row: four
        m = x[row] @ q  # masses of this H_u with the four light doublets, all must vanish
        cols = [j for j in range(len(el)) if (row, j) in ent]
        for n in range(1, 5):
            best = np.inf
            for b in itertools.combinations(cols, n):
                a = q[list(b)].T  # change of m for a unit change of these entries
                d = np.linalg.lstsq(a, -m, rcond=1e-12)[0]
                best = min(best, np.linalg.norm(m + a @ d))
            res[n].append(best * GEV)
    z = {"set": s["name"], "terms up to": int(k), "block": [len(h), len(el)], "entries of the weakest row": len(cols), "supersymmetric mass of the lightest H_u (GeV) with 0, 1, 2, 3, 4 entries changed at will, quantiles 5, 50, 95 %": {n: [float(f"{a:.2g}") for a in np.quantile(q, [0.05, 0.5, 0.95])] for n, q in res.items() if np.isfinite(q).all()}}
    print(json.dumps(z))
    json.dump(z, open(out, "w", encoding="utf8", newline="\n"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
