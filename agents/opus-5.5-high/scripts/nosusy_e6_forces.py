# ruff: noqa: E501, E741
r"""Can the extra pairs of a string with three exact families join the three forces?  (task nosusy-e6)

One loop, no superpartners, every extra pair free between 1 TeV and M_s = 5.27e17 g GeV; 1/a3 = 1/a2 = x, 1/aY = k_Y x at M_s.  A linear programme for each x.
Run: python FILE LATTICE INT.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left, states
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra
from scipy.optimize import linprog

MZ, A = 91.19, np.array([8.47, 29.59, 98.38])                          # 1/a3, 1/a2, 1/aY (a_Y = g'^2 / 4 pi) at M_Z
SM = np.array([-7, -19 / 6, 41 / 6])


def content(p, c, a, Y):
    """{(colour, weak, Y): left-handed multiplets}; colour 3 only, conjugates as negative counts kept apart."""
    x, y, q = np.round(p @ c.T).astype(int), np.round(p @ a[0]).astype(int), np.round(p @ Y, 4)
    n = Counter()
    for u, z, h in zip(x.tolist(), y.tolist(), q.tolist(), strict=True):
        k = {(1, 0): 3, (0, 1): -3, (0, 0): 1}.get(tuple(u))
        if k and z >= 0:
            n[k, z + 1, h + 0.] += 1
    return n


def pairs(n):
    """Extra pairs {(colour dimension, weak dimension, |Y| of the triplet or of the singlet): number} after three families."""
    fam = Counter({(3, 2, .1667): 3, (-3, 1, -.6667): 3, (-3, 1, .3333): 3, (1, 2, -.5): 3, (1, 1, 1.): 3})
    r = Counter(n)
    r.subtract(fam)
    out = Counter()
    for (c, w, y), m in r.items():
        o = r.get((-c if c != 1 else 1, w, -y + 0.), 0)
        assert m >= 0 and m == o, (c, w, y, m, o)
        if c == 3 or (c == 1 and y > 0):
            out[c, w, y] += m
        elif c == 1 and y == 0 and w == 2:
            out[c, w, y] += m / 2
    return {k: v for k, v in out.items() if v}


def beta(k):
    c, w, y = k
    d = c * w
    return np.array([4 / 3 * (.5 * w if c == 3 else 0), 4 / 3 * (.5 * c if w == 2 else 0), 4 / 3 * d * y * y])


def join(pr, kY, tev=1e3):
    """Largest x for which the forces meet, and the pairs needed there (sum of logs)."""
    ks = list(pr)
    b = np.array([beta(k) for k in ks]).reshape(-1, 3) / (2 * np.pi)
    good = []
    for x in np.arange(2., 40, .5):
        Ms = 5.27e17 * np.sqrt(4 * np.pi / x)
        t = np.log(Ms / MZ)
        need = A - SM / (2 * np.pi) * t - np.array([1, 1, kY]) * x
        if need.min() < 0:
            continue
        r = linprog(np.ones(len(ks)), A_eq=b.T, b_eq=need, bounds=[(0, pr[k] * np.log(Ms / tev)) for k in ks], method="highs")
        if r.status == 0:
            good.append((float(x), round(float(r.fun), 1), {str(k): round(float(v), 1) for k, v in zip(ks, r.x, strict=True) if v > 1e-6}))
    return good


if __name__ == "__main__":
    L = Left(sys.argv[1])
    data = json.loads(open(sys.argv[2]).read())
    out, seen = [], {}
    stat = Counter()
    for o in data:
        sol = [(r, s) for r in o["sm"] for s in r["sol"] if s["miss"] == 0]
        if not sol or o["tachyons"]:
            continue
        s = states(L, o["V"])
        al = algebra(s["gauge"])
        p = s["fermion"][1]
        for r, q in sol:
            c, a, Y = al[r["c"]][1], al[r["w"]][1], np.array(q["Y"])
            c, _ = orient(p, c, a)
            pr = pairs(content(p, c, a, Y))
            key = (q["kY"], tuple(sorted(pr.items())))
            if key not in seen:
                seen[key] = join(pr, q["kY"])
            g = seen[key]
            stat[q["kY"], bool(g)] += 1
            out.append({"V": o["V"], "algebra": o["algebra"], "fermions": o["fermions"], "scalars": o["scalars"], "c": r["c"], "w": r["w"], "kY": q["kY"], "Y": q["Y"], "pairs": [[*k, v] for k, v in sorted(pr.items())], "join": g[-1:] + g[:1]})
    print("solutions", len(out), "distinct contents", len(seen), "k_Y, forces can meet:", dict(stat))
    for k in sorted({k for k, _ in stat}):
        z = [o for o in out if o["kY"] == k]
        ok = [o for o in z if o["join"]]
        print("k_Y", k, "fewest extra multiplets", min(sum(x[3] for x in o["pairs"]) for o in z), "of those that can meet", min((sum(x[3] for x in o["pairs"]) for o in ok), default=None), "largest 1/alpha", max((o["join"][0][0] for o in ok), default=None))
    with open(sys.argv[3], "w") as f:
        json.dump(out, f)
