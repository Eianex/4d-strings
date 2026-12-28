# ruff: noqa: E501, E741
r"""Which quark doublets have a cubic coupling at tree level, by power of the turn  (task nosusy-quarter).

Coupling f f' phi of two left-handed fermions and a scalar: weights w + w' + w_phi = 0 and internal right charges (u; r_1, r_2, r_3) adding to zero.
For every pair SU(3) x SU(2) with net three (3, 2) of the stored strings:  copies of Q by power of the turn, and for each colour-singlet doublet scalar the powers of the (Q, q^c) it joins.
Run: python FILE STRINGS.json
"""
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from nosusy_quarter_fall import build
from origin22_half import TOL, factors


def light(M):
    F, B, V = [], [], []
    for a, s in M.light().items():
        for w, u, r, b, el, er, _ in s:
            if abs(er) > TOL or el < -.5:
                continue
            if b and abs(r[0]) > .5:
                V.append(w)
            elif b:
                B.append((a, w, np.r_[u, r[1:]]))
            elif r[0] > 0:
                F.append((a, w, np.r_[u, r[1:]]))
    return F, B, np.unique(np.round(np.array(V), 6), axis=0)


def table(M):
    F, B, R = light(M)
    fac = factors(R)
    w, k, sec = np.array([x[1] for x in F]), np.array([x[2] for x in F]), np.array([x[0][0] for x in F])
    bw, bk, bs = np.array([x[1] for x in B]), np.array([x[2] for x in B]), np.array([x[0][0] for x in B])
    ix = defaultdict(list)
    for i in range(len(F)):
        ix[tuple(np.round(np.r_[w[i], k[i]], 3) + 0.)].append(i)
    out = []
    for i, (a, c) in enumerate(fac):
        for j, (b, e) in enumerate(fac):
            if a != "A2" or b != "A1" or i == j:
                continue
            d, t = np.round(w @ c.T).astype(int), np.round(w @ e[0]).astype(int)
            q, qb = (d == [1, 0]).all(1) & (t == 1), (d == [0, 1]).all(1) & (t == 1)
            n = q.sum() - qb.sum()
            if abs(n) != 3:
                continue
            if n < 0:                                                  # conjugate colour
                c = c[::-1]
                d = d[:, ::-1]
                q, qb = qb, q
            low = (np.round(bw @ c.T).astype(int) == 0).all(1) & (np.round(bw @ e[0]).astype(int) == -1)
            y = Counter()
            for h in np.flatnonzero(low):                              # Q (t = +1) + H (t = -1) + q^c
                for z in np.flatnonzero(q):
                    for f in ix.get(tuple(np.round(-np.r_[w[z] + bw[h], k[z] + bk[h]], 3) + 0.), ()):
                        y[f"Q{sec[z]} q{sec[f]} H{bs[h]}"] += 1
            out.append({"Q": [int((q & (sec == z)).sum()) for z in range(4)], "mirror": [int((qb & (sec == z)).sum()) for z in range(4)], "couplings": dict(sorted(y.items()))})
    return "+".join(x for x, _ in fac), out


if __name__ == "__main__":
    for p in sys.argv[1:]:
        for r in json.loads(Path(p).read_text()):
            if 3 in r["families"].get("SU(3)xSU(2)", []):
                print(r["T"][0][1] if r["T"] else "D6", *table(build(r)), flush=True)
