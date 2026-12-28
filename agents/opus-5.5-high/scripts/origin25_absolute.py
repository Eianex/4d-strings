# ruff: noqa: E501, E741
r"""D = 8, turns by 1/4 and 1/6: the absolute phase of g in the sectors that do not generate the group, from modular invariance  (task origin-25).

origin19_lp.setup(N) gives every linear relation among the numbers m_c(E, y) of left states (c = sector, E <= 0 in 1/N, y = phase in 1/N relative to the right ground state).  Here the numbers are
counted in the string; the only unknowns are one constant for each class of momenta in the sectors 2 and 4.  All choices are tried and the residual is printed.
Sixth turn, sector 3: the right plane gives two ground states, exchanged phases y and y + 4 or y - 4 (g has order 3 on P/2P); the sign is one more unknown.
Printed: the choices with the least residual and, for them, the tachyons kept by g (E, y equal to those of a right state).
Run: python FILE kind LEFT.pkl [index ...]
"""
import itertools
import pickle
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np
from origin19_lp import setup
from origin25_frames import FAM, lefts
from origin25_shifts import Family
from origin25_square import h_units, no_right, oscillators, sector


def counts(F, c, v):
    """{class: Counter{(E, y without the constant): number}} of the states with E <= 0 of sector c that g keeps in place (its trace), plain phases."""
    M = F.N
    E0, C, beta, _, _ = F.sector(c)
    top = -E0
    out = defaultdict(Counter)
    if top < 0:
        return out
    if c == 0:
        w = C(np.zeros(F.d), 2 * float(top))
        d = w @ F.L.dual.T
        w = w[np.abs(d - np.round(d)).max(1) < 1e-6]                    # C itself: momenta with no right part
    else:
        w = C(c * v + beta, 2 * float(top))
        if c == F.n:                                                      # no right momentum
            w = w[no_right(F, w - c * v)]
    osc = oscillators(F, c, top)
    cat = Counter()
    for (e, p), z in osc.items():
        cat[e, p] += z
    # the oscillators of the right-plane and of the 6 transverse directions: the 6 transverse left ones
    full = Counter()
    for (e, p), z in cat.items():
        full[e, p] += z
        if e + 1 <= top:
            full[e + 1, p] += 6 * z
    I = F.I
    G = np.linalg.solve(I @ I.T, I)
    for x in w:
        if np.abs(x @ F.T - x).max() > 1e-6:
            continue
        k = tuple(np.round((G @ (x - (c * v + beta if c else 0))) % 1, 3) % 1)
        e = float(E0) + x @ x / 2
        for (o, p), z in full.items():
            E = (e + float(o)) * M
            if E < 1e-6:
                assert abs(E - round(E)) < 1e-5
                y = float(v @ x + float(p)) * M * GRID
                assert abs(y - round(y)) < 1e-4
                out[k][round(E), round(y) % (GRID * M)] += z
    return out


def solve(F, v):
    M, n = F.N, F.n
    unk, tach, A, _ = SETUP.setdefault(M, setup(M))
    idx = {u: i for i, u in enumerate(unk)}
    free = []
    for c in range(n + 1):
        two = n == 6 and c == 3 and abs(F.sector(3)[4] - 4) < 1e-6
        deg = 1 if c in (0, n) or two else round(float(np.sqrt(F.sector(c)[4])))
        for t in counts(F, c, v).values():
            uni = {}
            for s in range(GRID * M if c else 1):
                for sg in ((4, -4) if two else (0,)):
                    vec, ok = np.zeros(len(unk)), True
                    for (E, y), z in t.items():
                        for extra in ((0, sg) if two else (0,)):
                            u = (c, E, ((y + s) // GRID + extra) % M)
                            if (y + s) % GRID or u not in idx:
                                ok = False
                                break
                            vec[idx[u]] += z * deg
                    if ok:
                        uni[vec.tobytes()] = vec
            if not uni:
                return None
            free.append((c, list(uni.values())))
    # c = 0 and the generating sectors have one choice; the relations are linear, so the others are tried together
    best = []
    for ch in itertools.product(*[f[1] for f in free]):
        m = sum(ch)
        best.append((np.abs(A @ m).max(), m))
    best.sort(key=lambda x: x[0])
    out = []
    for r, m in best:
        if r < 1e-8 or not out:
            left = {(c, E, y): round(float(m[idx[c, E, y]])) for c in tach for E, y in tach[c] if (c, E, y) in idx and m[idx[c, E, y]] > 1e-9}
            out.append((r, left, {unk[i]: round(float(m[i])) for i in np.flatnonzero(m) if unk[i][1] < 0}))
    return out


GRID = 72                                                              # phases are whole multiples of 1/(72 N)
SETUP = {}

if __name__ == "__main__":
    kind = sys.argv[1]
    d = pickle.load(open(sys.argv[2], "rb"))
    fam = {(L.name, L.label()): L for L in lefts(FAM[kind][0])}
    for i in [int(x) for x in sys.argv[3:]] or range(len(d)):
        x = d[i]
        F = Family(fam[x[1], x[2]], x[5], FAM[kind][1])
        if x[7][0] == "open" and sector(F, 2, x[6])[0] == "forced":
            print(i, x[1], x[2], F.mult, "several ground states in sector 2: both signs of g, a tachyon stays")
            continue
        r = solve(F, x[6])
        print(i, x[1], x[2], x[7], "units", h_units(F, x[6]), "| choices that solve the relations:", None if r is None else sum(b[0] < 1e-8 for b in r))
        for b in r or []:
            print("   residual", f"{b[0]:.1e}", "tachyons kept by g:", b[1], "| states below zero:", b[2], flush=True)
