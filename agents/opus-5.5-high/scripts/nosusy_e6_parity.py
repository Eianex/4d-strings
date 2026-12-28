# ruff: noqa: E501, E741
r"""Net families in the two halves of the fermion spectrum: untwisted by h (a = 0) and twisted by h (a = 1)  (task nosusy-e6).

Every massless scalar has a = 0 and the dual Z2 of the division by h counts a: it stays exact when massless scalars condense.  A pair with one member in each half never gets a mass.
For each exact three-family solution: net numbers (Q, u, d, L, e and other hypercharges) in each half.
Run: python FILE LATTICE FORCES.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left, states
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra


def nets(p, c, a, Y):
    x, y, q = np.round(p @ c.T).astype(int), np.round(p @ a[0]).astype(int), np.round(p @ Y, 3) + 0.
    n = Counter()
    for u, z, h in zip(x.tolist(), y.tolist(), q.tolist(), strict=True):
        k = {(1, 0): 3, (0, 1): -3, (0, 0): 1}.get(tuple(u))
        if k is None or z < 0:
            continue
        s = 1
        if k == -3 or (k == 1 and h < 0):
            k, h, s = abs(k), -h, -1
        if k == 1 and h == 0:
            continue
        n[k, z + 1, h] += s
    return {k: v for k, v in n.items() if v}


FAM = {(3, 2, .167): 3, (3, 1, .667): -3, (3, 1, -.333): -3, (1, 2, .5): -3, (1, 1, 1.): 3}


def light(a, b):
    """Extra multiplets that no vev of massless scalars can pair, beyond the three families."""
    ks = {*a, *b, *FAM}
    return sum(abs(a.get(k, 0)) + abs(b.get(k, 0)) - abs(FAM.get(k, 0)) for k in ks)


if __name__ == "__main__":
    L = Left(sys.argv[1])
    out, c, last = [], Counter(), None
    for o in json.loads(open(sys.argv[2]).read()):
        if o["V"] != last:
            s = states(L, o["V"], ("gauge", "fermion"))
            al, last = algebra(s["gauge"]), o["V"]
            p, k = s["fermion"][1], s["fermion"][0][:, 1]
        co, w, Y = al[o["c"]][1], al[o["w"]][1], np.array(o["Y"])
        co, _ = orient(p, co, w)
        a, b = nets(p[k == 0], co, w, Y), nets(p[k == 1], co, w, Y)
        tot = Counter(a)
        for x, v in b.items():
            tot[x] += v
        assert {x: v for x, v in tot.items() if v} == FAM, (a, b)
        e = light(a, b)
        c[o["kY"], bool(o["join"]), e] += 1
        out.append({k_: o[k_] for k_ in ("V", "algebra", "c", "w", "kY", "Y", "fermions", "scalars", "pairs", "join")} | {"a0": [[*x, v] for x, v in sorted(a.items())], "a1": [[*x, v] for x, v in sorted(b.items())], "extra": e})
    out.sort(key=lambda x: x["extra"])
    print("k_Y, forces can meet, protected extra multiplets: number")
    for t, v in sorted(c.items(), key=lambda t: t[0][2])[:30]:
        print(t, v)
    for x in out[:8]:
        print(x["V"], x["algebra"], x["kY"], x["a0"], x["a1"], x["extra"], x["join"][:1])
    with open(sys.argv[3], "w") as f:
        json.dump(out, f)
