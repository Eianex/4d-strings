# ruff: noqa: E501
"""Control of task hidden-invariants on the two stored vacua of B565D9970A05 (branch b565-top-rule @ bc5b9e6e): terms of W that are on, grouped by hidden multiplets.

Run in a copy of that branch (its table and `exact` step first): python FILE X18.pkl VACUA.json OUT.json
"""

import json
import sys
from collections import defaultdict

import b565_top_rule_true as tz
import b565_top_rule_walk as tw
import numpy as np


def main(table, vacua, out):
    d, m, _ = tw.setup(table, 8)
    res = {}
    for name, r in json.loads(open(vacua, encoding="utf8").read()).items():
        if "certified" not in r or f"class {d['line']}," not in name or "degree 8" not in name:
            continue
        m.draw(np.random.default_rng(r["seed"]))
        v = np.array([complex(*z) for z in r["certified"]["v"]])
        c = tz.sharp(m).astype(complex)
        x = np.asarray(m.x).astype(int)
        ok = (x.sum(1) <= 8) & (x[:, v == 0].sum(1) == 0)
        x, t = x[ok], c[ok] * np.prod(v[None] ** x[ok], 1)
        g = defaultdict(list)
        for e, z in zip(x, t, strict=True):
            g[tuple(sorted(str(d["keys"][i][0]) for i in np.repeat(np.arange(d["n"]), e)))].append(z)
        rel = [float(abs(sum(z)) / sum(map(abs, z))) for z in g.values()]
        # a common weight for all terms on: rank with and without a column of ones
        rk = [int(np.linalg.matrix_rank(a.astype(float), tol=1e-8)) for a in (x, np.c_[x, np.ones(len(x), int)])]
        res[name] = {"fields on": int((v != 0).sum()), "terms of W on": len(x), "groups": len(g), "largest |sum| / sum of moduli in a group": max(rel, default=0), "groups of one term": sum(len(z) == 1 for z in g.values()), "ranks without and with ones": rk}
        print(name, res[name], flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as h:
        json.dump(res, h, indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
