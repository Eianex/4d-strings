# ruff: noqa: E501, E741
r"""Strings of nosusy_z3_class with an SU(5) factor and exactly three net families  (task nosusy-z3).

With net(10) = 3 the SU(5) anomaly gives net(5bar) = 3: no chiral exotic under SU(5) is possible.  `flipped`: is there a U(1)_X (orthogonal to every root) with net spectrum
3 x (10_1 + 5bar_-3 + 1_5)?  Then Y = X/5 - T/5, T = diag(-1/3, -1/3, -1/3, 1/2, 1/2) on the 5, is a hypercharge that a scalar 10 can leave unbroken.
Run: python FILE ALL.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_z3_class import algebra
from nosusy_z3_model import Model


def chain(s):
    """Simple roots of A4 in the order of the diagram, 10 = second fundamental weight; the end is chosen so that the first weight is a 5."""
    a = np.round(s @ s.T).astype(int)
    e = [i for i in range(4) if (a[i] == -1).sum() == 1][0]
    o = [e]
    while len(o) < 4:
        o.append(next(j for j in range(4) if a[o[-1], j] == -1 and j not in o))
    return s[o]


def abelian(al):
    J = np.zeros((3, 25))
    for k in range(3):
        J[k, 16 + 3 * k:19 + 3 * k] = 1
    S = np.vstack([x[1] for x in al] + [J])
    _, d, vt = np.linalg.svd(S)
    return vt[(np.abs(d) > 1e-8).sum():].T


def nets(p, s, B):
    lab = [tuple(x) for x in np.round(p @ s.T).astype(int)]
    kind = {(0, 1, 0, 0): ("10", 1), (0, 0, 1, 0): ("10", -1), (0, 0, 0, 1): ("5b", 1), (1, 0, 0, 0): ("5b", -1), (0, 0, 0, 0): ("1", 1)}
    q = np.round(p @ B, 5) + 0.
    n = {k: Counter() for k in ("10", "5b", "1")}
    for a, c in zip(lab, q, strict=True):
        if a in kind:
            k, sg = kind[a]
            n[k][tuple(sg * c + 0.)] += sg
            if k == "1":
                n[k][tuple(-c + 0.)] -= 1
    return {k: {a: b for a, b in v.items() if b} for k, v in n.items()}


def flipped(n):
    """All X from linear equations."""
    pos = {k: [c for c, m in v.items() if m > 0] for k, v in n.items()}
    part, out = {()}, {}
    for k, val in (("10", 1.), ("5b", -3.), ("1", 5.)):
        new = set()
        for rows in part:
            for c in pos[k]:
                m = np.array([*rows, (*c, val)])
                y, _, r, _ = np.linalg.lstsq(m[:, :-1], m[:, -1], rcond=None)
                if np.abs(m[:, :-1] @ y - m[:, -1]).max() < 1e-3:
                    new.add(tuple(map(tuple, m)))
        part = new
    for rows in part:
        m = np.array(rows)
        y = np.linalg.lstsq(m[:, :-1], m[:, -1], rcond=None)[0]
        ok = True
        for k, need in (("10", {1.: 3}), ("5b", {-3.: 3}), ("1", {5.: 3})):
            got = Counter()
            for c, v in n[k].items():
                got[round(float(np.dot(c, y)), 3) + 0.] += v
            got = {a: b for a, b in got.items() if b and (k != "1" or a > 0)}
            ok &= got == need
        if ok:
            out[tuple(np.round(y, 4))] = len(y) - np.linalg.matrix_rank(m[:, :-1], tol=1e-4)
    return out


if __name__ == "__main__":
    out = []
    for i, m in enumerate(json.loads(open(sys.argv[1]).read())):
        if m["tachyons"]:
            continue
        for f, v in m["single"].items():
            if m["algebra"][int(f)] == "A4" and abs(v.get("72", 0)) == 3:
                st = Model("E", m["v"], m["delta"]).massless()
                al = algebra(st["roots"])
                p = st["fe"][1][st["fe"][2][:, 0] > 0]
                s, B = chain(al[int(f)][1]), abelian(al)
                n = nets(p, s, B)
                if sum(n["10"].values()) < 0:
                    n = nets(-p, s, B)
                x = flipped(n)
                out.append({"i": i, "factor": int(f), "algebra": m["algebra"], "n": m["n"], "scalars": m["scalars"], "fermions": m["fermions"], "kac": m["kac"], "v": m["v"], "delta": m["delta"],
                            "net 10": sum(n["10"].values()), "net 5bar": sum(n["5b"].values()), "classes": {k: len(z) for k, z in n.items()}, "flipped X": [list(k) for k in x], "free": list(map(int, x.values()))})
                print({k: out[-1][k] for k in ("i", "algebra", "n", "scalars", "fermions", "net 10", "net 5bar", "classes", "flipped X")}, flush=True)
    with open(sys.argv[2], "w") as f:
        json.dump(out, f)
