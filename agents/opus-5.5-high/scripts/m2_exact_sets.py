# ruff: noqa: E501
r"""Class counting on a whole list of R-symmetric sets of vevs: mu against the ranks of the three Yukawa matrices, and the identity of m2_exact_identity.py checked set by set (task m2-exact).

For each set and each choice of a light pair (H_u, H_d) (the massless one; or, if none is massless, each pair of the class of W, to be tuned light): class of mu (K, W, 2w, other), largest ranks of up, down, leptons that the
classes allow, extra pairs without mass and their classes, top.  With no other light pair:  mu - t - delta_d + delta_e must be 0 in the quotient by the set.
Run: python FILE LABELS.pkl SETS.kept|LIST.pkl OUT.json      (SETS.kept of generic_count_sets.py; LIST.pkl of m1_m4_lists.py)
"""

import json
import pickle
import sys
import time
from collections import Counter

import numpy as np
from generic_count_lib import Model, reduce
from generic_count_protect import safe
from generic_count_sets import Count
from m1_exact_parts import matched

SIGN = {"d": -1, "Q": -1, "L": 1, "e": 1, "u": 0}


def look(ct, on, identity=None):
    m = ct.m
    b = m.lattice(ct.neu[list(on)])
    lost, light = ct.massless(b)
    red = lambda *v: reduce(b, sum(np.array(z) for z in v))  # noqa: E731
    t, zero = red(m.t), red(0 * m.t)
    for k, g in ct.gold.items():                                             # a root with Standard Model charge that finds no field of its class is not broken: more than the Standard Model group is left
        have, need = Counter(red(m.x[j]) for j, z in enumerate(m.type) if z == k), Counter(red(r) for r in g)
        if any(need[v] > have[v] for v in need):
            return b, light, None
    name = {zero: "K", t: "W", red(2 * m.t): "2w"}
    flat = lambda k: [np.array(c) for c, n in light[k].items() for _ in range(n)]  # noqa: E731
    out = []
    pairs = [(h, d, 0) for h in light["H"] for d in light["L"]]
    if not light["H"]:
        a, c = ct.blocks["L"]
        hs, ls = ({red(m.x[j]) for j in side} for side in (a, c))
        pairs = [(h, red(m.t - np.array(h)), 1) for h in hs if red(m.t - np.array(h)) in ls]
    extra = {}
    for k in "QudeL":
        if k not in ct.blocks:
            continue
        (a, c) = ct.blocks[k]
        x, y = light[m.type[a[0]]], light[m.type[c[0]]]
        if lost[k]:
            extra[k] = [(p, q, n) for p, n in x.items() for q in y], lost[k]
    for hu, hd, tuned in pairs:
        le = flat("L")
        if not tuned:
            le.pop(next(i for i, z in enumerate(le) if tuple(z) == tuple(hd)))
        rk = lambda x, y, h: matched([[red(p, q, h) == t for q in y] for p in x])  # noqa: E731, B023
        r = {"mu": name.get(red(hu, hd), "other"), "tuned": tuned, "ranks": [rk(flat("Q"), flat("u"), hu), rk(flat("Q"), flat("d"), hd), rk(le, flat("e"), hd)], "extra": {k: v for k, v in lost.items() if v and k != "L"} | ({"L": lost["L"] - 1} if lost["L"] > 1 else {})}
        up = [len(flat(k)) for k in ("Q", "u", "d", "e")] + [len(le)]
        if up == [3] * 5:
            dd = sum(flat("Q")) + sum(flat("d")) + 3 * np.array(hd) - 3 * m.t
            de = sum(le) + sum(flat("e")) + 3 * np.array(hd) - 3 * m.t
            du = sum(flat("Q")) + sum(flat("u")) + 3 * np.array(hu) - 3 * m.t
            r["delta up, down, leptons"] = [name.get(red(z), "other") for z in (du, dd, de)]
            r["identity"] = red(np.array(hu) + np.array(hd) - 4 * m.t - dd + de) == zero
        else:                                                                # one kind of extra pair: classes of the pairs that can be made
            for i, k, rows, back, h in ((0, "u", "Q", "ub", hu), (1, "d", "Q", "db", hd), (2, "e", "L", "eb", hd)):
                if lost.get(k):                                              # the partner and the families share the fields k: one matching for both
                    x, y, z = le if rows == "L" else flat(rows), flat(k), flat(back)
                    r["ranks"][i] = max(0, matched([*[[red(p, q, h) == t for q in y] for p in x], *[[red(p, q) == zero for q in y] for p in z]]) - len(z))
            r["pairs in K"] = {k: matched([[red(p, q) == zero for q in flat(m.type[ct.blocks[k][1][0]])] for p in flat(m.type[ct.blocks[k][0][0]])]) for k in "QudeL" if lost.get(k)}
        out.append(r)
    return b, light, out


def main(labels, sets, out):
    ct, t0 = Count(Model(labels)), time.time()
    with open(sets, "rb") as h:
        d = pickle.load(h)
    d = d[0] if isinstance(d, tuple) or (isinstance(d, list) and d and isinstance(d[0], list)) else d
    rows, tab, bad, seen, n, big = [], Counter(), 0, 0, 0, 0
    for z in d:
        on = z["on"] if isinstance(z, dict) else z[0]
        b, light, res = look(ct, on)
        n += 1
        if res is None:
            big += 1
            continue
        for r in res:
            if "identity" in r:
                seen += 1
                bad += not r["identity"]
            tab[r["mu"], r["tuned"], json.dumps(r["extra"]), json.dumps(r.get("pairs in K", {})), tuple(r["ranks"])] += 1
        good = [r for r in res if r["ranks"][0]]
        if good:
            rows.append({"on": [int(i) for i in on], "choices": good, "safe": safe(ct.m, b, light) if light["H"] else None})
        if n % 5000 == 0:
            print(n, "of", len(d), f"{time.time() - t0:.0f} s", flush=True)
    print(ct.m.d["key"], n, "sets,", big, "with a larger unbroken group left out; identity checked", seen, "times, false", bad, f"{time.time() - t0:.0f} s")
    order = sorted(tab.items(), key=lambda x: (x[0][0], x[0][1], x[0][2], -sum(x[0][4]), -x[1]))
    json.dump({"sets": n, "larger group": big, "identity checked, false": [seen, bad], "table [mu, tuned, extra pairs, of them with mass from K, ranks up down leptons, number]": [[*k[:4], list(k[4]), v] for k, v in order], "rows": rows}, open(out, "w"))
    best = {}
    for k, v in order:
        if sum(json.loads(k[2]).values()) <= 1:
            best.setdefault(k[:4], []).append((k[4], v))
    for k, v in best.items():
        print(k, [x for x in sorted(v, key=lambda x: (-sum(x[0]), x[0]))][:3], "| number", sum(x[1] for x in v), "| down and leptons 3, 3:", sum(x[1] for x in v if x[0][1:] == (3, 3)))


if __name__ == "__main__":
    main(*sys.argv[1:])
