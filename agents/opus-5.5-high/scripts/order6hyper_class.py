# ruff: noqa: E501, E731, E741
r"""The class test of order6_class.solve(e_last=True, mod 4) without its memory limit: the frontier is grown column by column and walked depth first in blocks (task order6-hyper).
A block is cut as soon as the net number of a class of a finished kind is wrong.  Same rows and same answer as solve(); `most` limits the number of solutions returned, `work` the number of rows looked at.
"""

import numpy as np
import order6_class as cl

KIND = cl.KIND


def solve(rows, sing, base, most=4096, work=400_000_000, block=1 << 18):
    kinds = sorted({r[0] for r in rows}, key=lambda k: ({"Q": 0, "u": 1, "e": 9, "d": 3, "L": 4}.get(KIND.get(k) or KIND.get((k[1], k[0], k[2], -k[3])), 5), sum(1 for r in rows if r[0] == k)))
    pairs, seen = [], set()
    for k in kinds:
        cc = (k[1], k[0], k[2], -k[3])
        if k in seen:
            continue
        seen |= {k, cc}
        pairs.append(k if k in KIND or cc not in KIND else cc)
    order = {}
    for i, k in enumerate(pairs):
        order[k] = order[k[1], k[0], k[2], -k[3]] = i
    rows = sorted(rows, key=lambda r: order[r[0]])
    nb = len(base)
    K = cl.echelon(cl.coordinates([*base, *(r[1] for r in rows), *(s[0] for s in sing)]))
    n = K.shape[1]
    K = np.array(K % 4, dtype=np.int64)
    last = [max([j for j in range(n) if K[i, j]], default=-1) + 1 for i in range(len(K))]
    G = np.zeros((1, 0), np.int64)
    for i in range(nb):
        while G.shape[1] < last[i]:
            G = np.c_[np.repeat(G, 4, 0), np.tile(np.arange(4), len(G))]
        G = G[(G @ K[i, :G.shape[1]]) % 4 == 0]
    idx = [[nb + a for a, r in enumerate(rows) if order[r[0]] == p] for p in range(len(pairs))]
    found, count = [], [0]
    deepest = [0]
    eye = np.eye(4, dtype=np.int64)

    def values(G, p):
        k = pairs[p]
        cc = (k[1], k[0], k[2], -k[3])
        D = np.zeros((len(G), 4), np.int64)
        a = np.arange(len(G))
        for i in idx[p]:
            r = rows[i - nb]
            v = (r[2] + G @ K[i, :G.shape[1]]) % 4
            if r[0] == k and k != cc:
                D[a, v] += r[3]
            elif k != cc:
                D[a, (2 - v) % 4] -= r[3]
            else:
                D[a, v] += r[3]
                D[a, (2 - v) % 4] -= r[3]
        return D

    def test(G, p, c):
        """(mask, new classes); c: classes of the kinds done, columns Q u d L Hu Hd."""
        D, kd, a = values(G, p), KIND.get(pairs[p]), np.arange(len(G))
        c = c.copy()
        if kd in ("Q", "u", "d", "e"):
            ok = (D.max(1) == 3) & (D.min(1) == 0) & (D.sum(1) == 3)
            x = D.argmax(1)
            if kd == "e":
                ok &= x == (2 - c[:, 3] - c[:, 5]) % 4
            else:
                c[:, "Qud".index(kd)] = x
        elif kd == "L":
            hu, hd = (2 - c[:, 0] - c[:, 1]) % 4, (2 - c[:, 0] - c[:, 2]) % 4
            ok, l = np.zeros(len(G), bool), np.zeros(len(G), np.int64)
            for x in range(4):
                W = 3 * eye[[x]].repeat(len(G), 0)
                W[a, hd] += 1
                W[a, (2 - hu) % 4] -= 1
                g = (W == D).all(1) & ((2 * x + 2 * hu) % 4 == 2)
                ok |= g
                l[g] = x
            c[:, 3:6] = np.c_[l, hu, hd]
        else:
            ok = (D == 0).all(1)
        return ok, c

    def walk(G, p, c):
        """False when a limit is met."""
        while True:
            if p == len(pairs):
                found.append((G, c))
                return sum(len(x[0]) for x in found) < most
            deepest[0] = max(deepest[0], p)
            need = max(last[i] for i in idx[p])
            if G.shape[1] >= need:
                count[0] += len(G)
                if count[0] > work:
                    return False
                ok, c = test(G, p, c)
                G, c, p = G[ok], c[ok], p + 1
                if not len(G):
                    return True
            elif len(G) * 4 <= block:
                G, c = np.c_[np.repeat(G, 4, 0), np.tile(np.arange(4), len(G))], np.repeat(c, 4, 0)
            else:
                h = len(G) // 2
                return walk(G[:h], p, c[:h]) and walk(G[h:], p, c[h:])

    full = walk(G, 0, np.zeros((len(G), 6), np.int64))
    if not found:
        return (None if full else "work"), [(KIND.get(pairs[deepest[0]]) or pairs[deepest[0]], 0, 0)]
    m = max(x[0].shape[1] for x in found)
    G = np.concatenate([x[0] for x in found if x[0].shape[1] == m])
    c = np.concatenate([x[1] for x in found if x[0].shape[1] == m])
    return {"G": G, "cls": dict(zip(["Q", "u", "d", "L", "Hu", "Hd"], c.T, strict=True)), "Ks": K[nb + len(rows):], "sing": sing, "scale": 1, "mod": 4, "all": full}, []
