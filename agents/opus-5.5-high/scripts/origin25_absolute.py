# ruff: noqa: E501, E741
r"""D = 8, quarter turns: the absolute phase of g in the sectors of g^2 and h, from modular invariance  (task origin-25).

origin19_lp.setup(8) gives every linear relation among the numbers m_c(E, y) of left states (c = sector, E <= 0 in 1/8, y = phase in 1/8 relative to the right ground state).  Here the numbers are
counted in the string; the only unknowns are one constant for each class of momenta in the sectors 2 and 4.  All choices are tried and the residual is printed.
Tachyon left in the sector of g^2: E = -2, y = 0 (the relation c y = E + c mod 8 leaves y = 0 or 4).
Run: python FILE LEFT.pkl [index ...]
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
from origin25_square import h_units, no_right, oscillators

M = 8


def counts(F, c, v):
    """{class: Counter{(E, y without the constant): number}} of the states with E <= 0 of sector c that g keeps in place (its trace), plain phases."""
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
        if c == 4:                                                      # no right momentum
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
                out[k][round(E), round(float(v @ x + float(p)) * M * 4) % (4 * M)] += z
    return out


def solve(F, v, verbose=True):
    unk, tach, A, _ = setup(M)
    idx = {u: i for i, u in enumerate(unk)}
    base = np.zeros(len(unk))
    free = []
    for c in range(0, 5):
        cc = counts(F, c, v)
        deg = round(float(np.sqrt(F.sector(c)[4]))) if c in (1, 2, 3) else 1
        for _, t in cc.items():
            opts = []
            for s in range(4 * M):
                vec, ok = np.zeros(len(unk)), True
                for (E, y), z in t.items():
                    yy = y + s
                    if yy % 4 or (c, E, yy // 4 % M) not in idx:
                        ok = False
                        break
                    vec[idx[c, E, yy // 4 % M]] += z * deg
                if ok and (c or s == 0):
                    opts.append((s, vec))
            if not opts:
                return None
            # equal vectors once
            uni = {o[1].tobytes(): o for o in opts}
            free.append((c, list(uni.values())))
    best = []
    for ch in itertools.product(*[f[1] for f in free]):
        m = base + sum(x[1] for x in ch)
        best.append((np.abs(A @ m).max(), ch, m))
    best.sort(key=lambda x: x[0])
    res = [(b[0], {str(unk[i]): float(b[2][i]) for i in np.flatnonzero(b[2]) if unk[i][1] < 0}, {str(unk[i]): float(b[2][i]) for i in np.flatnonzero(b[2]) if unk[i][1] == 0}) for b in best[:3]]
    return res, best[0][2], unk, tach


if __name__ == "__main__":
    d = pickle.load(open(sys.argv[1], "rb"))
    fam = {(L.name, L.label()): L for L in lefts(FAM["quarter"][0])}
    for i in [int(x) for x in sys.argv[2:]] or range(len(d)):
        x = d[i]
        F = Family(fam[x[1], x[2]], x[5], 4)
        r = solve(F, x[6])
        print(i, x[1], x[2], x[7], "units", h_units(F, x[6]))
        if r is None:
            print("   no constant fits")
            continue
        for b in r[0]:
            print("   residual", f"{b[0]:.2e}", b[1], "massless", b[2])
