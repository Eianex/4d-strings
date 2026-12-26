# ruff: noqa: E501
"""The Z3 x Z6 models with three families in the format of zero_scan_cache.py (mu-nogo, third part).

One component of highest Standard Model weight for each copy; charges modulo the root lattice of SU(3) x SU(2) (a sum of highest weights then vanishes when the weights can close);
labels of z3xz6_labels.py (sectors, picture changes) as torsion; r = -2 R (sixths), so that R_i >= 1 reads as m_i >= 0 there.
Run: python FILE OUT.jsonl NAME ...      NAME = 2790, A6-0-0, A6-1-2
"""

import json
import sys
from collections import Counter

import numpy as np
import z3xz6_2790 as zz
import z3xz6_check_orders as zo
import z3xz6_labels as lb
import z3xz6_rank as rk


def components(m):
    """Union of the fields joined by hidden roots, and the Standard Model roots in the basis of Labels (a root of a level 2 factor can carry sector 3)."""
    f, par, sm = m.f, list(range(len(m.f.f))), {}

    def find(i):
        while par[i] != i:
            i = par[i]
        return i

    lab = lb.Labels(f)
    free = np.c_[lab.free, lab.tors]
    for t in zo.lowering(f):
        i, j = next(iter(t.items()))
        if f.f[i].lab != f.f[j].lab:
            sm[tuple(int(x) for x in free[j] - free[i])] = 1
        else:
            for a, b in t.items():
                par[find(a)] = find(b)
    return [find(i) for i in range(len(par))], list(sm)


def compact(name):
    m = zz.load(name)
    lab, (par, roots) = lb.Labels(m.f), components(m)
    assert len(roots) == 3
    k = len(lab.mods)
    mod = [[0] * (14 + j) + [int(y)] + [0] * (k - 1 - j) for j, y in enumerate(lab.mods)]
    d, v = lb.smith([*roots, *mod])
    x = np.c_[lab.free, lab.tors].astype(object) @ v
    wx = np.array([0] * 14 + [int(y) for y in lab.wt], object) @ v
    zero, more = [j for j, y in enumerate(d) if not y], [j for j, y in enumerate(d) if y > 1]
    q, co, div, w = x[:, zero] - 0, x[:, more], [d[j] for j in more], [int(wx[j]) % d[j] for j in more]
    assert len(zero) == 11 and not any(wx[zero])
    conv = [f.lab if m.sg == 1 else (f.lab[1], f.lab[0], f.lab[2], -f.lab[3]) for f in m.f.f]
    neutral = {int(i) for i in m.s}
    keep = [i for i, t in enumerate(conv) if min(t[:3]) >= 0 and (any(t) or i in neutral)]
    order = {}
    comp = [[order.setdefault(par[i], len(order)), 0] for i in keep]
    n = Counter()
    for c in comp:
        c[1] = n[c[0]]
        n[c[0]] += 1
    at = {i: k for k, i in enumerate(keep)}
    g, a = zz.aligned(m), rk.tensor(m, ("Q", "u", "Hu-"))
    top = {str(at[g["Hu+"][h]]): int(np.linalg.matrix_rank(a[:, :, h])) for h in range(a.shape[2]) if a[:, :, h].any()}
    return {"key": name, "list": "Z3xZ6", "comp": comp, "field": [int(i) for i in keep], "type": [list(map(int, conv[i])) for i in keep], "q": [[int(y) for y in q[i]] for i in keep],
            "t": [int(y) for y in q.sum(0)], "r": [[-2 * int(y) for y in m.f.f[i].r] for i in keep], "co": [[int(y) for y in co[i]] for i in keep], "div": div, "w": w,
            "eaten": [], "eaten labels": [], "top": [], "rank of H_u": top, "hidden": [[1, 2]] * (len(zo.lowering(m.f)) - 3)}  # fmt: skip


def main(out, *names):
    for name in names:
        r = compact(name)
        with open(out, "a", encoding="utf8") as f:
            f.write(json.dumps(r) + "\n")
        print(name, len(r["comp"]), "components", Counter(tuple(t) for t in r["type"]), "div", r["div"], "w", r["w"], "tops", r["rank of H_u"], "t", r["t"])


if __name__ == "__main__":
    main(*sys.argv[1:])
