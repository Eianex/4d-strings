# ruff: noqa: E501, E741
r"""Third Wilson line c on the stored plane-Q models (task planes-charm): same hypercharge, same three plane Q, the cubic top kept.

c = 3 x (line) is a vector of E8 + E8 modulo 3 with c.w = 0 mod 3 for w = V, a, b (3 x), c.c = 0 mod 3; trivial on colour, weak force, plane Q, plane u and the plane H_u that couple at order 3.
c, c + a, c + b, -c ... are the same model.  Kept: exactly three net families and nothing else net charged under colour, weak force and Y.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT.json
"""

import itertools
import json
import pathlib
import sys
import time
from collections import Counter
from fractions import Fraction

import numpy as np
import origin16_masses as M
import origin16_rules as R
import origin16_whole as Wh
import origin3_quarks as qk
import wminus_charges as C
import wminus_flags as W

DATA = pathlib.Path(__file__).parents[1] / "data"
TAB = {}
ALL = W.ALL @ C.SIMPLE                                               # a vector of every class of E8 / 3 E8


def table(x):
    k = int(qk.label(x))
    if k not in TAB:
        TAB[k] = qk.table()[k]
    return TAB[k]


def raw(w):
    """w = rows V, a, b, c (3 x).  Matter: weights, copies (3 plane or oscillator, 1), kind 0 1 2, points (f1, f2, f3)."""
    r = qk.fam.e8_roots()
    ph = np.rint(r @ w.T).astype(int) % 3
    un = r[(ph[:, 1:] == 0).all(1) & (ph[:, 0] == 1)]
    out = [(un, np.full(len(un), 3), np.zeros(len(un), int), np.zeros((len(un), 3), int))]
    for f in itertools.product(range(3), repeat=3):
        s = w[0] + np.array(f) @ w[1:]
        a, na = table(s[:8])
        b, nb = table(s[8:])
        n = na[:, None] + nb[None]
        for level, mult in ((12, 1), (6, 3)):
            i, j = np.nonzero(n == level)
            out.append((np.c_[a[i], b[j]] / 3, np.full(len(i), mult), np.full(len(i), 1 + (mult == 3)), np.tile(f, (len(i), 1))))
    return [np.concatenate(z) for z in zip(*out, strict=True)]


def contents(p, mult, tw, y):
    """{(a1, a2, b, 6Y), 'U' or 'T': copies} of highest weights."""
    lab = np.rint(p[:, :8] @ np.array([C.A1, C.A2, C.B0]).T).astype(int)
    hw = (lab >= 0).all(1)
    q = np.round(6 * p[hw] @ y, 5) + 0.0
    out = Counter()
    for l, c, m, t in zip(lab[hw].tolist(), q.tolist(), mult[hw].tolist(), tw[hw].tolist(), strict=True):
        out[(*l, c), "T" if t else "U"] += m
    return out


def net(tab):
    n = Counter()
    for (t, _), k in tab.items():
        c = (t[1], t[0], t[2], -t[3] + 0.0)
        if t != c:
            n[max(t, c)] += k if t > c else -k
    return {t: k for t, k in n.items() if k}


GOAL = {}
for _t in Wh.FAM:
    _c = (_t[1], _t[0], _t[2], -_t[3])
    GOAL[tuple(map(float, max(_t, _c)))] = 3 if _t > _c else -3


def lines(w, y):
    """Representatives of the third lines c allowed by the docstring."""
    p, _, tw, _ = C.raw(w)
    g = M.picks(p, y)
    Q = [p[i] for i in g["Q"] if tw[i] == 0]
    H = {tuple(np.rint(6 * p[i]).astype(int)): p[i] for i in g["Hu"] if tw[i] == 0}
    tops = [(p[i], h) for i in g["u"] if tw[i] == 0 for k, h in H.items() if k == tuple(np.rint(-6 * (Q[0] + p[i])).astype(int))]
    seen = set()
    l2 = ALL
    for u, h in tops:
        must = np.array([*M.SM, Q[0], u, h])
        c1 = ALL
        ok1 = (np.rint(3 * (c1 @ must[:, :8].T)).astype(int) % 9 == 0) | (np.abs(must[:, 8:]).max(1) > 1e-9)
        c1 = c1[ok1.all(1)]
        for x in c1:
            z = np.c_[np.broadcast_to(x, (len(l2), 8)), l2]
            k = np.rint(z @ np.r_[w, must].T).astype(int) % 3
            good = (k == 0).all(1) & (np.rint((z * z).sum(1)).astype(int) % 3 == 0)
            for c in z[good]:
                key = min(lab16(s * c + i * w[1] + j * w[2]) for s in (1, -1) for i in range(3) for j in range(3))
                if key not in seen:
                    seen.add(key)
                    yield c


def lab16(x):
    return int(qk.label(x[:8])) * 6561 + int(qk.label(x[8:]))


if __name__ == "__main__":
    out = []
    for s in json.load(open(DATA / "origin16.json"))["models"]:
        t0 = time.time()
        y = np.array([float(Fraction(v)) for v in s["Y"]])
        w = R.model({"v,a,b": s["v,a,b"], "second": s["second"]})
        cnt = Counter()
        for c in lines(w, y):
            if lab16(c) == lab16(0 * c):
                continue
            z = np.r_[w, c[None]]
            p, m, tw, f = raw(z)
            tab = contents(p, m, tw, y)
            ok = net(tab) == GOAL
            cnt["three families" if ok else "no"] += 1
            if ok:
                out.append({"class": s["class"], "k_Y": s["k_Y"], "Y": s["Y"], "w": np.rint(2 * z).astype(int).tolist(), "fields": {n: [tab.get(((*map(float, x),), o), 0) for o in "UT" for x in (t, (t[1], t[0], t[2], -t[3]))] for t, n in Wh.FAM.items()}, "neutral": [tab.get(((0, 0, 0, 0.0), o), 0) for o in "UT"]})
        print(s["class"], s["k_Y"], dict(cnt), Counter(tuple(map(tuple, (o["fields"][k] for k in "Qud"))) for o in out if (o["class"], o["k_Y"]) == (s["class"], s["k_Y"])).most_common(6), f"{time.time() - t0:.0f}s", flush=True)
        json.dump(out, open(sys.argv[1], "w"))
