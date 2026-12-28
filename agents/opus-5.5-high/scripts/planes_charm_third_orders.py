# ruff: noqa: E501, E741
r"""Least orders of the mass terms in the three-line models of planes_charm_third (task planes-charm): the rules of planes_charm_rules with r_3 = f3 p.c and f1 + f2 + f3 each 0 modulo 3.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE THIRD.json
"""

import json
import sys
from collections import Counter
from fractions import Fraction

import numpy as np
import origin16_masses as M
import origin16_rules as R
import planes_charm_rules as PR
import planes_charm_third as T3

PR.MOD = np.array([0] * 16 + [3, 3, 3, 9, 9, 9])
PR.W = np.array([0] * 19 + [-3] * 3)


def normal(w):
    out = []
    for k, x in enumerate(w / 3):
        for s in R.shifts():
            y = x + s
            if R.whole((y @ y - (2 / 3 if k == 0 else 0)) / 2) and all(R.whole(y @ z) for z in out):
                out.append(y)
                break
        else:
            raise ValueError("no representative with whole products")
    return out


class Model3(PR.Model):
    def __init__(self, s):
        self.s = s
        self.y = np.array([float(Fraction(v)) for v in s["Y"]])
        V, *lines = normal(np.array(s["w"]) / 2)
        self.p, m, self.tw, self.f = T3.raw(np.array(s["w"]) / 2)
        r = 3 * self.f * (self.p @ np.array(lines).T)
        t = self.tw > 0
        assert np.abs(r[t] - np.rint(r[t])).max() < 1e-6
        self.r = np.rint(r).astype(int) % 3
        z = 3 * self.p[t] @ V + self.r[t].sum(1) + (self.tw[t] == 2)
        assert np.abs(z / 3 - np.rint(z / 3)).max() < 1e-6
        self.g = M.picks(self.p, self.y)
        self.trace = (m[:, None] * self.p).sum(0)
        self.S = self.support()
        c = {tuple(PR.reduce(PR.charge(self.p, self.tw, self.f, self.r, i, k))): None for i in self.S for k in (range(3) if self.tw[i] != 1 else [None])}
        self.one = np.array(list(c))


def group(m):
    rows = [list(map(int, x)) for x in m.one] + [[int(v) if i == j else 0 for j in range(22)] for i, v in enumerate(PR.MOD) if v]
    m.basis = PR.echelon(rows)


if __name__ == "__main__":
    seen = Counter()
    for s in json.load(open(sys.argv[1])):
        if not s["fields"]["u"][1]:
            continue
        m = Model3(s)
        group(m)
        f = {k: m.fields(k) for k in ("Q", "u", "d", "Hu", "Hd", "Hd_", "ub")}
        Q = {a: x for a, x in f["Q"]}
        out = {"singlets on": f"{len(m.S)}/{len(m.g['s'])}"}
        kinds = [(f"plane {k}", [x for a, x in f["Hu"] if a == k]) for k in (1, 2, 3)] + [("points", [x for a, x in f["Hu"] if a == "pt"])]
        out["mu"] = {k: PR.best(m, [(h, z) for h in hs for _, z in f["Hd_"]])[1] for k, hs in kinds}
        for k, hs in kinds:
            out[f"Q_i u_pt H_u({k})"] = [PR.best(m, [(Q[i], u, h) for a, u in f["u"] if a == "pt" for h in hs])[1] for i in (1, 2, 3)]
        out["Q_i d H_d"] = [PR.best(m, [(Q[i], d, h) for _, d in f["d"] for _, h in f["Hd"]])[1] for i in (1, 2, 3)]
        out["ubar_i u_pt"] = [PR.best(m, [(x, u) for a, x in f["ub"] if a == i for b, u in f["u"] if b == "pt"])[1] for i in (1, 2, 3)]
        out["plane differences allowed"] = [m.all_orders(np.array([0] * 19 + v)) for v in ([3, 0, -3], [0, 3, -3], [3, -3, 0])]
        key = json.dumps({k: sorted(map(str, v)) if isinstance(v, list) else v for k, v in out.items()}, sort_keys=True)
        seen[key] += 1
        print(s["class"], s["fields"]["Q"], json.dumps(out), flush=True)
    print(len(seen), "patterns up to the order of the planes")
