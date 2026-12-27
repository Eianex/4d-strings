# ruff: noqa: E501, E741
r"""Quark doublets of the models with a half turn, without choosing a hypercharge (task w-minus).
kind A: half turn of the three planes (both lines change sign); kind B: half turn of the plane of the line a, the quiet plane is left alone.
The permutation r now acts on the six indices of SU(6).  A model counts as able to keep the forces apart if no gauge boson is a (3,2).
For each: net number N of (3,2), and the copies/3 of Q by origin (untwisted, twisted at points that r leaves alone, twisted at moved points; the same for the conjugates).
uniform(...): can the net three Q have one class?  Index per class: a triple of the planes splits 1 + 2 in kind B, a triple of the quiet plane splits 2 + 1 in kind A.
Run: python FILE A|B [OUT.json]
"""

import itertools
import json
import sys
from collections import Counter

import numpy as np
import wminus_all as AL
import wminus_charges as C
import wminus_flags as W

RS = [(0, 1, 2, 3, 4, 5), (1, 0, 2, 3, 4, 5), (1, 0, 3, 2, 4, 5), (1, 0, 3, 2, 5, 4)]
VEC = [x for x in itertools.product(range(3), repeat=6) if sum(x) % 3 == 0]


def first(kind):
    out = {}
    for r in RS:
        fx = [x for x in VEC if all(x[r[i]] == x[i] for i in range(6))]
        od = [x for x in VEC if all((x[r[i]] + x[i]) % 3 == 0 for i in range(6))]
        for v in fx:
            for a in od:
                for b in od if kind == "A" else fx:
                    out.setdefault(tuple(sorted(zip(v, a, b, strict=True))), ((v, a, b), r))
    return list(out.values())


def boson(v, a, b):
    return any(v[i] == a[i] == b[i] == 0 for i in range(6))


def quarks(w):
    """Copies/3 of (3,2) and of (3bar,2): untwisted, twisted with f1 = f2 = 0, f1 = 0, f1 not 0; and copies/3 with an oscillator."""
    p, m, tw, f = C.raw(w)
    m = np.where(tw > 0, m, 1)
    q = np.rint(np.c_[p[:, :8] @ C.A1, p[:, :8] @ C.A2, p[:, :8] @ C.B0] * 3).astype(int)
    out = []
    for h in ((3, 0, 3), (0, 3, 3)):
        k = (q == h).all(1)
        out.append([int(m[k & s].sum()) for s in (tw == 0, (tw > 0) & (f == 0).all(1), (tw > 0) & (f[:, 0] == 0) & (f[:, 1] != 0), (tw > 0) & (f[:, 0] != 0))])
    return out


def models(o, kind):
    sec = C.second(o, kind)
    for (v, a, b), r in first(kind):
        w1 = np.array([C.vec(x) for x in (v, a, b)])
        for t, m in sec.get(tuple(-x % 3 for x in AL.gram_first(w1)), []):
            yield (v, a, b), r, t, m, np.c_[w1, W.ALL[list(t)] @ C.SIMPLE]


if __name__ == "__main__":
    kind = sys.argv[1]
    o = W.orbits()
    tab, keep, n = Counter(), [], 0
    for vab, r, t, _, w in models(o, kind):
        n += 1
        x = boson(*vab)
        q, c = quarks(w)
        net = 3 * (sum(q) - sum(c))
        tab["(3,2) boson" if x else "no (3,2) boson", abs(net)] += 1
        if not x and net == 3:
            keep.append({"v,a,b": vab, "r": r, "second": t, "Q": q, "conj": c})
    print("kind", kind, "| first E8", len(first(kind)), "| models", n)
    for k in sorted(tab):
        print("  ", *k, tab[k])
    cnt = Counter((tuple(e["Q"]), tuple(e["conj"])) for e in keep)
    print("N = 3 without the boson, copies/3 of Q and conjugates (untwisted, 00, 0x, moved):")
    for k in sorted(cnt):
        print("  ", *k, cnt[k])
    if len(sys.argv) > 2:
        json.dump(keep, open(sys.argv[2], "w"))
