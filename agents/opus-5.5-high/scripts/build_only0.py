# ruff: noqa: E501, E741
"""build-only0: string 0 with a proton parity: the fields that give the Q pair, the octet and the triplet their masses are asked on, and D = F = 0 is solved once  (report build-only0.md)

solve LIST SECONDS SEED FLOOR CAP OUT.npy [ASK]  : exact points; ASK = all, or `Q` for the fields of the Q mass alone
Environment: PAR = parity, HIGGS=1 = one Higgs pair without mass, OFF = fields kept at zero (numbers with commas).  Coefficients: +-1 at three fields; at four and six drawn around the size computed for M65, with the products of six U and of six t put to zero
"""

import collections
import itertools
import json
import os
import sys
import time

import numpy as np
from build_light import Group, Masses, Str, Sys, Vacuum, even, newton
from build_onetop import Two  # noqa: F401  the stored list of strings asks for it here

SCALE = {4: 2 * 2.235 / 2**.5 / 4.47, 6: 8 * 1.861 / 2**.5 / 44.7}               # size computed over size drawn in build_light
NEED = {"Q": (282, 424, 288, 399), "trip": (282, 424, 288, 399, 318, 117, 116, 159, 245, 340), "all": (282, 424, 288, 399, 318, 246, 116, 117, 179, 172)}


def system(path, seed):
    S = Str(path, 0)
    s = Sys(S, Group(S), even(S), int(seed))
    kind = np.array([S.s.tag(S.fa[a]).split("/")[0].split("(")[0] for a in s.E])
    for n in (4, 6):
        M, c = s.terms[n]
        k = kind[M]
        c = np.where((k == "U").all(1) | (k == "t").all(1) & (n == 6), 0, c * SCALE[n])
        s.terms[n] = M[c != 0], c[c != 0]
    m = Masses(s)
    for b in m.b.values():
        for n in (2, 4):
            if n in b[3]:
                at, N, c = b[3][n]
                b[3][n] = at, N, c * SCALE[n + 2]
    return S, s, m


def tell(S, s, v, t, short=False):
    val = collections.defaultdict(float)
    for a, x in zip(s.E, abs(v.p), strict=True):
        val[int(S.fa[a])] = max(val[int(S.fa[a])], float(x))
    m = collections.defaultdict(list)
    for x, k in sorted(v.items):
        m[k].append(f"{x * 2.41e18:.0e}")
    print("  cost", np.round(v.cost(), 1), "without mass", {k: z for k, z in v.zero.items() if z}, "extra U(1)s", v.extra, "largest", abs(v.p).max().round(3), "top", t[1].round(3), "| Q", m["Q"], "octet", m["octet matter"], "triplet", m["triplet matter"], "d", m["d"][:3], "L", m["L"][:3], "e", m["e"][:3], flush=True)
    if not short:
        print("    values", {k: round(x, 3) for k, x in sorted(val.items()) if x > 1e-6})
    for ms in (1e6, 1e8):
        a, M, _, y = v.forces(ms)
        print("    superpartners", f"{ms:.0e}", "1/alpha", None if a is None else a.round(1), f"{M:.1e}", "top asked", y and round(float(y), 2))


def solve(path, secs, seed, floor, cap, out, ask="all"):
    S, s, m = system(path, seed)
    print("parity", os.environ["PAR"], "states", len(s.E), "terms", {n: len(x[0]) for n, x in s.terms.items()}, "net", m.net, flush=True)
    g, where = s.g, {}
    for i, a in enumerate(s.E):
        where.setdefault(int(S.fa[a]), []).append(i)
    s.ask = [(np.array([i for i, a in enumerate(s.E) if g.of[a] == g.of[s.E[where[f][0]]]]) if f in (288, 399, 424, 318) else np.array(where[f]), float(floor)) for f in NEED[ask]]
    s.mu = m if "HIGGS" in os.environ else None
    off = np.isin([S.fa[a] for a in s.E], [int(x) for x in os.environ.get("OFF", "").split(",") if x])
    if off.any():                                                                 # states kept at zero by hand; their F is still asked
        w, V = np.linalg.svd(s.B[off])[1:]
        s.B = s.B @ V[int((w > 1e-9).sum()):].T
        s.B[off], s.n = 0, s.B.shape[1]
    rng, t0, k, L, miss = np.random.default_rng(int(seed)), time.time(), 0, [], []
    while time.time() - t0 < float(secs):
        k += 1
        y, e = newton(s, rng.normal(size=2 * s.n) * .5 * float(cap), float(cap), 150)
        miss.append(e)
        if e < 1e-10:
            v = Vacuum(m, s.B @ (y[:s.n] + 1j * y[s.n:]))
            L.append((v, v.yukawa()))
    print("starts", k, "exact points", len(L), "least miss", f"{min(miss):.0e}")
    for q in ("Q", "u", "d", "L", "e", "octet", "triplet"):
        print("  ", q, "without mass", dict(sorted(collections.Counter(v.zero[q] for v, _ in L).items())))
    L.sort(key=lambda x: sum(x[0].cost()) + 5 * x[0].extra + 20 * (x[1][0] < .3))
    for v, t in L[:5]:
        tell(S, s, v, t, True)
    if L:
        np.save(out, np.array([v.p for v, _ in L]))


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True)
    dict(solve=solve)[sys.argv[1]](*sys.argv[2:])
