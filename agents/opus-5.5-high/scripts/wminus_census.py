# ruff: noqa: E501, E741
r"""All models of wminus_charges.half_turn with their net matter (task w-minus).  Run: python FILE A|B OUT.json
rank of the lines, unbroken SU(5) or not, net numbers of Q u d L e by origin (untwisted, first plane's point left alone, moved points), other net charged matter."""

import json
import sys
from collections import Counter, defaultdict

import numpy as np
import origin3_quarks as qk
import wminus_charges as C
import wminus_flags as W


def split(p):
    """[(vector16 norm data)] helper: labels and highest-weight mask for first-E8 parts."""
    q = np.rint(np.c_[p @ C.A1, p @ C.A2, p @ C.B0, 6 * p @ C.Y] * 100).astype(int)
    return q, (q[:, :3] >= 0).all(1)


_one = {}


def side(k, first):
    """class label -> {norm: Counter of highest weights (first E8) or number of vectors (second)}; vectors divided by 3."""
    if (k, first) not in _one:
        v, n = qk.table()[k]
        out = {}
        for m in set(n.tolist()):
            if first:
                q, hw = split(v[n == m] / 3)
                out[m] = Counter(map(tuple, q[hw].tolist()))
            else:
                out[m] = int((n == m).sum())
        _one[k, first] = out
    return _one[k, first]


def conj(t):
    return (t[1], t[0], t[2], -t[3])


def spectrum(w1, w2):
    """{(origin): Counter highest weight -> copies}; origins U, F (f1 = f2 = 0), M (other points), all left-handed."""
    out = {"U": Counter(), "00": Counter(), "0x": Counter(), "x": Counter()}
    r = C.E8R
    for w, first in ((w1, 1), (w2, 0)):
        ph = np.rint(r @ w.T).astype(int) % 3
        s = r[(ph[:, 1:] == 0).all(1) & (ph[:, 0] == 1)]
        if first:
            q, hw = split(s)
            for t in q[hw].tolist():
                out["U"][tuple(t)] += 3
        else:
            out["U"][0, 0, 0, 0] += 3 * len(s)
    for f1 in range(3):
        for f2 in range(3):
            k1, k2 = (int(qk.label(w[0] + f1 * w[1] + f2 * w[2])) for w in (w1, w2))
            a, b = side(k1, 1), side(k2, 0)
            o = "x" if f1 else "0x" if f2 else "00"
            for n1, c in a.items():
                for n2, m in b.items():
                    mult = {12: 3, 6: 9}.get(n1 + n2)
                    if mult:
                        for t, x in c.items():
                            out[o][t] += mult * x * m                 # same sign as the untwisted states of phase 1: fixed by the charge-sum law, see the test
    return out


NAMES = {"Q": (100, 0, 100, 100), "u": (0, 100, 0, -400), "d": (0, 100, 0, 200), "L": (0, 0, 100, -300), "e": (0, 0, 0, 600)}


def net(sp):
    tot = Counter()
    for c in sp.values():
        for t, x in c.items():
            k = max(t, conj(t))
            if t != conj(t):
                tot[k] += x if t == k else -x
    tot = {k: v for k, v in tot.items() if v}
    n = {}
    for f, h in NAMES.items():
        k = max(h, conj(h))
        n[f] = tot.pop(k, 0) * (1 if h == k else -1)
    return n, tot


def models(o, kind):
    h, s = C.half_turn(kind), C.second(o, kind)
    for (v, a, b), r in h.items():
        w1 = np.array([C.vec(x) for x in (v, a, b)])
        g = w1 @ w1.T
        g = [round(g[0, 0] / 2) % 3, round(g[1, 1] / 2) % 3, round(g[2, 2] / 2) % 3, round(g[0, 1]) % 3, round(g[0, 2]) % 3, round(g[1, 2]) % 3]
        for t, m in s.get(tuple(-x % 3 for x in g), []):
            w2 = W.ALL[list(t)] @ C.SIMPLE
            A = np.concatenate([np.array([a, b]), W.ALL[list(t[1:])]], 1) % 3
            rank = 0 if not A.any() else 1 if any(not ((x * A[0] + y * A[1]) % 3).any() for x, y in ((0, 1), (1, 0), (1, 1), (1, 2))) else 2
            yield (v, a, b), r, t, m, w1, w2, rank


if __name__ == "__main__":
    kind = sys.argv[1]
    o = W.orbits()
    tab, keep = Counter(), []
    dbl = Counter()
    for vab, r, t, _, w1, w2, rank in models(o, kind):
        sp = spectrum(w1, w2)
        n, rest = net(sp)
        su5 = all(x[5] == 0 for x in vab)
        dbl[su5, rank, abs(n["Q"])] += 1
        full = len(set(n.values())) == 1 and n["Q"] != 0
        tab[su5, rank, "families" if full else "no", "clean" if not rest else "other net charges", abs(n["Q"]) if full else 0] += 1
        if full and abs(n["Q"]) == 3 or (abs(n["Q"]) == 3 and not su5):
            keep.append({"v,a,b": vab, "r": r, "second": t, "rank": rank, "SU5": su5, "net": n, "other": [[*k, x] for k, x in rest.items()], "by origin": {o_: {f: c[h] - c[C_] for f, h in NAMES.items() for C_ in [conj(h)]} for o_, c in sp.items()}})
    print(kind, "models", sum(tab.values()))
    for k in sorted(tab, key=str):
        print("  SU(5) unbroken", k[0], "| rank of lines", k[1], "|", k[2:], tab[k])
    print("net quark doublets", {str(k): dbl[k] for k in sorted(dbl, key=str)})
    json.dump(keep, open(sys.argv[2], "w"))
    print("stored", len(keep))
