# ruff: noqa: E501
"""Which extra pairs can weigh at any order in a set of vevs: rank of each pair matrix that phases and charges allow (cone test:
-(charge of the pair) = sum n_i q_i with n_i >= 0). Charges only, so a rank below the number of pairs is a proof of massless pairs.
Run: python FILE ROW [SETS]   (sets of data/a2cubed_ROW_fields.json)
"""

import json
import sys

import a2cubed_16_18_mu as mu
import a2cubed_filters as fl
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import numpy as np


def frame(g):
    x = np.vstack([g.high[g.s], np.array(g.f.t, float)]).astype(float).T / fl.rf.en.U
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    return u[:, : int((s > 1e-8 * s[0]).sum())]


def ranks(g, u, p, gens):
    ph, w, _, mod = g.phases(gens)
    out = {}
    for ta, tb in g.pairs():
        a, b = g.set.get(ta, []), g.set.get(tb, [])
        if not a or not b:
            continue
        m = []
        for i in a:
            row = []
            for j in b:
                (x, h), (y, k) = g.comp[i], g.comp[j]
                v = u.T @ ((g.f.mult[x]["high"][h] + g.f.mult[y]["low"][k]).astype(float) / fl.rf.en.U)
                row.append(all((q + r - z) % n == 0 for q, r, z, n in zip(ph[i], ph[j], w, mod, strict=True)) and mu.cone(g.A[:, p], v))
            m.append(row)
        out[tb] = ps.rank(range(len(a)), range(len(b)), lambda r, s, m=m: m[r][s]), min(len(a), len(b))
    return out


def main(row, sets=""):
    d = json.loads((fl.DATA / f"a2cubed_{row}_fields.json").read_text())["sets"]
    _, f, _, _ = next(fl.known([int(row)]))
    g = ps.Group(f)
    u, at = frame(g), {tuple(z): i for i, z in enumerate(g.comp)}
    for n in map(int, sets.split(",")) if sets else range(len(d)):
        if not all(at.get(tuple(z)) in g.s for z in d[n]["set"]):
            print(n, d[n]["name"], "set of an older numbering of the fields")
            continue
        p = [g.s.index(at[tuple(z)]) for z in d[n]["set"]]
        r = ranks(g, u, p, pv.kept(g, p))
        lack = {str(t): f"{b - a} of {b}" for t, (a, b) in r.items() if a < b - (t in (ps.L, ps.HU))}
        print(n, d[n]["name"], "vevs", len(p), "| massless at every order:", lack or "nothing but one Higgs pair at most", {str(t): v for t, v in r.items() if t == ps.L}, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
