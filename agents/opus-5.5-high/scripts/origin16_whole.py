# ruff: noqa: E501, E741
r"""All hypercharges with whole electric charges at every mass level, for the classes of origin16_classes (task origin-16).

Write y' = Y + beta/2 - (colour coweight): p.y' whole for every state of the string asks y' in E8 + E8 with y'.(V, a, b) whole.  E8 + E8 is even and |y'|^2 = k_Y/2 + 1/2 + 2/3, so k_Y = 5/3 + 4 n: 5/3, 17/3, ...
For n = 0 (|y'|^2 = 2) and n = 1 (|y'|^2 = 4) the list of y' is finite and is run through here in full.  Kept: exactly three net families, nothing else net charged.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CLASSES.json OUT.json
"""

import json
import sys
from collections import Counter

import numpy as np
import origin2_weights as ow
import wminus_charges as C
import wminus_flags as W

E8 = ow.e8_vectors(4) / 2
N8 = np.rint((E8**2).sum(1)).astype(int)
CO = (2 * C.A2 + C.A1) / 3 - (2 * C.A1 + C.A2) / 3                   # (A2 - A1)/3: product with p is -(a1 - a2)/3 mod 1 up to whole numbers
SHIFT = C.B0 / 2
FAM = {(1, 0, 1, 1): "Q", (0, 1, 0, -4): "u", (0, 1, 0, 2): "d", (0, 0, 1, -3): "L", (0, 0, 0, 6): "e"}


def colour_part():
    """The colour vector c with Y = y' - beta/2 - c orthogonal to colour: y'.A1 = c.A1, y'.A2 = c.A2.  Chosen so that Q (weight w3, up) has charge 2/3 whole after adding c."""
    # electric charge + triality / 3 whole, triality of the 3 = 1:  c.p = -(2/3) mod 1 for the weights of the 3 -> c = colour coweight
    return (C.A1 + 2 * C.A2) / 3 * -1


def dual():
    """y1' in E8 with y1' = Y1 + beta/2 + c, Y1 orthogonal to colour and weak: products (A1, A2, B0) of y1' are those of c + beta/2; all Weyl images are equivalent, one is enough."""
    best = None
    for c in (colour_part(), -colour_part()):
        t = np.array([c @ C.A1, c @ C.A2, 1.0])
        k = (np.abs(E8 @ np.array([C.A1, C.A2, C.B0]).T - t) < 1e-9).all(1)
        q = C.QW[0] @ (c + C.B0 / 2) + 1 / 6                              # charge of a component of Q, must be whole
        if abs(q - round(q)) < 1e-9:
            best = E8[k], N8[k], c + C.B0 / 2
    return best


Y1, NY1, SUB = dual()


def hypers(w, total):
    """All Y (16 components) with |y'|^2 = total and y'.(V, a, b) whole."""
    g1 = np.rint(Y1 @ w[:, :8].T).astype(int) % 3
    g2 = np.rint(E8 @ w[:, 8:].T).astype(int) % 3
    by = {}
    for i, (g, n) in enumerate(zip(map(tuple, g2.tolist()), N8.tolist(), strict=True)):
        by.setdefault((g, n), []).append(i)
    for x, g, n in zip(Y1, g1.tolist(), NY1.tolist(), strict=True):
        for i in by.get((tuple(-k % 3 for k in g), total - n), []):
            yield np.r_[x - SUB, E8[i]]


def net(q, m):
    """Net number of every highest weight (labels a1, a2, b, 6Y)."""
    out = Counter()
    for t, k in zip(map(tuple, q.tolist()), m.tolist(), strict=True):
        c = (t[1], t[0], t[2], -t[3])
        if t != c:
            out[max(t, c)] += k if t > c else -k
    return {t: k for t, k in out.items() if k}


GOAL = {max(t, (t[1], t[0], t[2], -t[3])): 3 if t == max(t, (t[1], t[0], t[2], -t[3])) else -3 for t in FAM}


def study(e):
    w = np.c_[np.array([C.vec(x) for x in e["v,a,b"]]), W.ALL[list(e["second"])] @ C.SIMPLE]
    p, m, tw, _ = C.raw(w)
    mult = np.where(tw > 0, 3 * m, 3)
    lab = np.rint(p[:, :8] @ np.array([C.A1, C.A2, C.B0]).T).astype(int)
    hw = (lab >= 0).all(1)
    p, tw, mult, lab = p[hw], tw[hw], mult[hw], lab[hw]
    out = []
    for total in (2, 4):
        seen = set()
        for y in hypers(w, total):
            x = 6 * p @ y
            q = np.rint(x).astype(int)
            z = p @ y + lab[:, 2] / 2 + (lab[:, 0] - lab[:, 1]) / 3
            assert np.abs(z - np.rint(z)).max() < 1e-6, "charges not whole"
            if np.abs(x - q).max() > 1e-6:
                continue
            q = np.c_[lab, q]
            if net(q, mult) != GOAL:
                continue
            tab = Counter()
            for t, k, c in zip(map(tuple, q.tolist()), tw.tolist(), mult.tolist(), strict=True):
                tab[t, "U" if k == 0 else "T"] += c
            key = tuple(sorted(tab.items()))
            if key in seen:
                continue
            seen.add(key)
            out.append((total, y, tab))
    return out


def short(tab):
    """{name: (planes, planes conjugate, points, points conjugate)}"""
    out = {}
    for t, n in FAM.items():
        c = (t[1], t[0], t[2], -t[3])
        out[n] = tuple(tab.get((x, s), 0) for s in "UT" for x in (t, c))
    return out


if __name__ == "__main__":
    L = json.load(open(sys.argv[1]))
    keep, cnt = [], Counter()
    for i, e in enumerate(L):
        for total, y, tab in study(e):
            s = short(tab)
            other = sum(v for (t, _), v in tab.items() if t not in FAM and (t[1], t[0], t[2], -t[3]) not in FAM and t != (0, 0, 0, 0))
            k = "5/3" if total == 2 else "17/3"
            keep.append({"class": i, "row": e["row"], "k_Y": k, "Y": y.tolist(), "fields": s, "neutral": [tab.get(((0, 0, 0, 0), x), 0) for x in "UT"], "other charged": other})
            cnt[k, s["u"], s["d"][0] - s["d"][1] + 0, other > 0] += 1
    for k, v in sorted(cnt.items()):
        print("k_Y", k[0], "| u planes, conj, points, conj", k[1], "| net d of planes", k[2], "| other pairs", k[3], ":", v)
    print("solutions", len(keep), "classes", len({x["class"] for x in keep}))
    json.dump(keep, open(sys.argv[2], "w"))
