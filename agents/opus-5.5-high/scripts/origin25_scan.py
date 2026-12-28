# ruff: noqa: E501, E741
r"""D = 8, turns by 1/4 and 1/6: all shifts, tachyons of the sectors k prime to N; the shifts without any go to a file  (task origin-25).

Run: python FILE kind OUT.pkl     (kinds: see origin25_frames.FAM)
"""
import pickle
import sys
from fractions import Fraction as Fr
from itertools import islice

import numpy as np
from origin20_room import enum
from origin25_frames import FAM, both, families
from origin25_shifts import GEN, Family, right_levels


def number(F, k, v, lev):
    """Physical tachyons of sector k (prime to N): momenta x oscillators x right states, without the common degeneracy."""
    s = F.left(k, v, sorted(lev))
    return sum(len(w) * z * len(lev[l]) for l, r in s.items() for w, o, z in r)


def scan(F, chunk=1500):
    n = F.n
    lev = {k: right_levels(k, n) for k in GEN[n]}
    D = F.dual1
    U = both(enum(D @ D.T, 3.6)) @ D
    if len(U) > 3000:
        U = U[np.argsort((U * U).sum(1), kind="stable")[:3000]]
    U = np.r_[np.zeros((1, F.d)), U]
    nu = (U * U).sum(1)
    E0, _, _, osc, _ = F.sector(1)
    goal = sorted({round(2 * float(l - o - E0), 6) for l in lev[1] for o in osc if l - o - E0 > -1e-9})
    it, tot, first, good, low = F.shifts(), 0, 0, [], 10**6
    while True:
        V = np.array(list(islice(it, chunk)))
        if not len(V):
            break
        tot += len(V)
        x = (V * V).sum(1)[:, None] + 2 * V @ U.T + nu
        bad = np.zeros(len(V), bool)
        for g in goal:
            bad |= (np.abs(x - g) < 1e-5).any(1)
        for v in V[~bad]:
            if goal and number(F, 1, v, lev[1]):
                continue
            first += 1
            c = number(F, GEN[n][1], v, lev[GEN[n][1]])
            low = min(low, c)
            if not c:
                good.append(v)
    return tot, first, low, good


if __name__ == "__main__":
    kind, out = sys.argv[1], []
    n = FAM[kind][1]
    for L, _, _, ok in families(kind):
        for m, z in ok:
            F = Family(L, m, n, (Fr(1, 4), Fr(3, 4)) if kind == "quarter2" else ())
            dg = [float(F.sector(k)[4]) for k in GEN[n]]
            head = f"{L.name} | {L.label()} order {F.ord} angles {F.mult} class {z} degeneracy^2 {np.round(dg, 4).tolist()}"
            if abs(np.sqrt(dg[0]) - round(np.sqrt(dg[0]))) > 1e-3:
                print(head, "not whole: no such string", flush=True)
                out.append((kind, L.name, L.label(), F.ord, F.mult, m, None, None, None, []))
                continue
            tot, first, low, good = scan(F)
            print(head, f"| shifts {tot} | clean in sector 1: {first} | also in sector {GEN[n][1]}: {len(good)} (least number {low})", flush=True)
            out.append((kind, L.name, L.label(), F.ord, F.mult, m, tot, first, low, good))
            pickle.dump(out, open(sys.argv[2], "wb"))
    pickle.dump(out, open(sys.argv[2], "wb"))
