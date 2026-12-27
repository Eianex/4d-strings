# ruff: noqa: E501, E741
"""D = 6 without supersymmetry: does a string hold quarks whose two hands feel the weak force differently?

All classes V = a/3 + (1,0^7; 1,0^7), a = (1^i 0^(8-i); 1^j 0^(8-j)), the order 2 part being the one that
leaves no tachyon in ten dimensions. For each class every regular or diagonal SU(3) and SU(2) is read.
"""

import sys
from itertools import combinations

import numpy as np
from origin_review_strings import NAMES, Model, factors, group


def classes():
    for i in range(9):
        for j in range(i, 9):
            V = np.array([2] * i + [0] * (8 - i) + [2] * j + [0] * (8 - j))
            for h, n in ((0, i), (8, j)):
                V[h] += 6  # the order 2 shift
                if n % 2:
                    V[h + 7] += 6  # keeps N V in E8
            yield (i, j), Model(V, 2, 6, True)


def embeddings(fs, n):
    """Cartan maps of SU(n), n = 2 or 3: regular in one factor, or diagonal in two (both conjugations)."""
    reg = []
    for fi, (r, cnt, R) in enumerate(fs):
        if r < n - 1:
            continue
        a = R[0]
        if n == 2:
            reg.append(((fi,), [a]))
        else:
            b = R[next(i for i in range(cnt) if R[i] @ a == -(a @ a) // 2)]
            reg.append(((fi,), [a, b]))
    diag = []
    for (f, s), (g, t) in combinations(reg, 2):
        diag.append((f + g, [x + y for x, y in zip(s, t, strict=False)]))
        if n == 3:
            diag.append((f + g, [s[0] + t[1], s[1] + t[0]]))
    return reg, diag


def main():
    seen = set()
    for lab, M in classes():
        if not M.ok:
            continue
        t = M.tachyons()
        fs = factors(M.roots(), 6)
        net, _ = M.net()
        key = (group(fs), tuple(sorted(net.values())))
        if key in seen:
            continue
        seen.add(key)
        Q = np.array(list(net))
        mu = np.array(list(net.values())) / 4  # two spin states, and field with its CPT image
        rn = int(fs[0][2][0] @ fs[0][2][0])
        ind = [(NAMES[f[:2]], float((mu * (2 * (Q @ f[2][0]) // rn) ** 2).sum() / 2)) for f in fs]
        print(lab, "tachyons", t, group(fs), ind, flush=True)
        if t:
            continue
        c1, c2 = embeddings(fs, 3)
        w1, w2 = embeddings(fs, 2)
        for f, col in c1 + c2:
            c = np.stack([2 * (Q @ a) // rn for a in col], 1)
            d = {}
            for x, m in zip(map(tuple, c), mu, strict=False):
                d[x] = d.get(x, 0) + m
            if any(abs(m) > 1e-9 for x, m in d.items() if x != (0, 0)):
                continue
            for g, weak in w1 + w2:
                if any((a @ b) for a in col for b in weak):
                    continue
                w = 2 * (Q @ weak[0]) // rn
                n = mu[(c == (1, 0)).all(1) & (w == 1)].sum() * 2
                if abs(n) < 1e-9:
                    continue
                wmax = max([abs(y) for y in range(-6, 7) if abs(mu[w == y].sum()) > 1e-9] or [0])
                cw = {}
                for x, y, m in zip(map(tuple, c), w, mu, strict=False):
                    cw[(*x, y)] = cw.get((*x, y), 0) + m
                big = [k for k, m in cw.items() if abs(m) > 1e-9 and k[:2] not in
                       ((0, 0), (1, 0), (0, 1), (-1, 1), (1, -1), (-1, 0), (0, -1))]
                T = mu[w == 1].sum()
                print("   colour", f, "weak", g, "net (3,2)", n, "doublets", T, "weak max", wmax,
                      "higher colour", len(big), flush=True)


if __name__ == "__main__":
    sys.exit(main())
