# ruff: noqa: E501, E741
r"""The three-family models of wminus_all, joined under renaming, with gauge group, extra pairs and where each field lives (task w-minus).
Run: python FILE ALL.json OUT.json"""

import json
import sys
from collections import Counter

import numpy as np
import origin3_quarks as qk
import wminus_census as S
import wminus_charges as C
import wminus_flags as W

MOVES = [((1, 0, 0), (0, -1, 0), (0, 0, 1)), ((1, 1, 0), (0, 1, 0), (0, 0, 1)), ((1, 0, 0), (0, 1, 0), (0, 1, 1))]        # keep a5 = 0, b5 = 1, v5 = 0


def canon1(x):
    x = np.array(x) % 3
    c = sorted(map(tuple, x[:, :5].T.tolist()))
    return tuple(tuple(int(q[k]) for q in c) + (int(x[k, 5]),) for k in range(3))


def group(w):
    r = qk.fam.e8_roots()
    r = r[(np.rint(r @ w.T).astype(int) % 3 == 0).all(1)]
    M = np.rint(r @ r.T) != 0
    seen, out = set(), []
    for i in range(len(r)):
        if i in seen:
            continue
        comp, fr = {i}, [i]
        while fr:
            for y in np.flatnonzero(M[fr.pop()]).tolist():
                if y not in comp:
                    comp.add(y)
                    fr.append(y)
        seen |= comp
        rk, n = int(np.linalg.matrix_rank(r[list(comp)])), len(comp)
        name = f"SU{rk + 1}" if n == rk * (rk + 1) else f"SO{2 * rk}" if n == 2 * rk * (rk - 1) else f"E{rk}"
        out.append((1 if np.abs(r[i][:8]).sum() else 2, name))
    return tuple(f"{n}{'' if e == 1 else chr(39)}" for e, n in sorted(out))


def classes(o, models):
    left = {(canon1((m["v"], m["a"], m["b"])), tuple(m["second"])): m for m in models}
    out = []
    keys = set(left)
    while keys:
        x = min(keys)
        keys.discard(x)
        cls, fr = [x], [x]
        while fr:
            f, t = fr.pop()
            for mv in MOVES:
                y = (canon1(np.array(mv) @ np.array(f)), W.canon(o, *(np.array(mv) @ W.ALL[list(t)]))[0])
                assert y in left, "a renamed model is missing from the list"
                if y in keys:
                    keys.discard(y)
                    cls.append(y)
                    fr.append(y)
        out.append((x, len(cls), left[x]))
    return out


def w_of(x):
    (v, a, b), t = x
    return np.array([C.vec(k) for k in (v, a, b)]), W.ALL[list(t)] @ C.SIMPLE


if __name__ == "__main__":
    o = W.orbits()
    models = [m for m in json.load(open(sys.argv[1])) if m["b"][5]]
    out = []
    for x, size, m in classes(o, models):
        w1, w2 = w_of(x)
        g = m["gross U, conj U, T, conj T"]
        typ = "U" if g["Q"][0] else "T"
        out.append({"v,a,b": x[0], "second": x[1], "copies": size, "type": typ, "group": group(np.c_[w1, w2]), "pairs": {k: (g[k][0] + g[k][2] - 3) for k in "Qude"}, "gross": g})
    out.sort(key=lambda e: (e["type"], e["group"], str(e["v,a,b"])))
    print("different models", len(out), Counter(e["type"] for e in out))
    for e in out:
        print(e["type"], " ".join(e["group"]), "| extra pairs", e["pairs"], "| L", e["gross"]["L"], "d", e["gross"]["d"], "| v a b", *("".join(map(str, k)) for k in e["v,a,b"]), "|", e["second"], "x", e["copies"])
    json.dump(out, open(sys.argv[2], "w"))
