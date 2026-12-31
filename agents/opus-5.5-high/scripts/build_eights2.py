#!/usr/bin/env python3
# ruff: noqa: E402, E501, E701, E702, E731, E741, N803, N806
"""build-eights2: locked eights of a hidden SU(8) that carry colour; turn (1,2,3)/6 (report build-eights2.md)

C74 (environment): folder with build_turn123.py; PURE: folder with build_pureworld.py
hand             : miss of the three forces with three families, one Higgs pair and only the eights below the string, for every content
want             : slopes that would make the three forces meet
balance          : two hidden forces of sizes 6 and 5
sevens MOTHERS   : number of 56 of a whole hidden E7 in every string without a line (output of build_turn123.py mothers), against its families
"""
import collections
import math
import os
import pathlib
import pickle
import sys

import numpy as np

sys.path[:0] = [os.environ.get("C74", "."), str(pathlib.Path(__file__).resolve().parent), os.environ.get("PURE", ".")]
C = collections.Counter
# eights by their part under our forces, slopes (Y / k_Y, weak, colour) of one such eight, all eight states together
PART = {"3+3bar, Y 1/6": (6, (.8, 0., 8.)), "3+3bar, Y 5/6": (6, (20., 0., 8.)), "doublet, Y 0": (2, (0., 4., 0.)), "singlets, Y 1/2": (2, (2.4, 0., 0.)), "doublets, Y 1 and -1": (4, (19.2, 8., 0.))}


def meet(delta, T8, cox=6.):
    """least miss over 1/alpha of the string and the unknown factor 1/5, 1, 5 of the superpartner scale; T8(S) = log(string / mass of the eights), S = 2 pi / alpha"""
    import build_pureworld as PW
    from build_onesize import INV
    PW.SIZE_OF_FORCE[0] = cox; w, best = 1 / np.array([5 / 3, 1, 1]), (99,)
    for y in np.arange(9, 27, .05):
        for f in (.2, 1., 5.):
            m = PW.brake(y, f)
            if m < 1e3: continue
            T = math.log(PW.string(y) / m); t = min(T, T8(2 * math.pi * y)); v = (INV(m) + PW.BS * T / PW.PI2) * w - np.array(delta) * t / PW.PI2 - y; best = min(best, (round(float(abs(v).max()), 2), round(float(y), 1), f"{m:.0e}", f"{PW.string(y) * math.exp(-t):.0e}", np.round(v, 1).tolist()))
    return best


def hand():
    add = lambda *n: (sum(PART[k][0] for k in n), tuple(np.round(sum(np.array(PART[k][1]) for k in n), 2).tolist())); a, a5, d, s, d1 = PART
    print("nothing but three families and the Higgs pair:", meet((0, 0, 0), lambda S: 0))
    print("slopes the eights would need, colour - Y : weak - Y; free scale:", {k: min(meet(x, lambda S, t=t: t) for t in np.arange(0, 30, .25)) for k, x in (("colour 8, weak 4, Y 0.8", (.8, 4, 8)), ("colour 8, Y 3.2", (3.2, 0, 8)))})
    for net, sets in ((1, ((s, s), (d, s), (d, d))), (2, ((a, d), (a, s), (a5, d), (d, d, d, d), (d, d, s, s))), (3, ((a, d, d, s), (a, d, s, s), (a, d, d, d), (a, a)))):
        b = 24 - 5 * net; size = {1: 6, 2: 4, 3: 2}[net]
        for z in sets:
            n, x = add(*z); assert n == 4 * net
            print(f"net 28: {net}, b {b}, eights {n}:", " + ".join(z), "| slopes", x, "| eights at the scale of SU(8), exp(-S/b):", meet(x, lambda S, b=b: S / b), f"| at lambda A = exp(-S/{4 * size}):", meet(x, lambda S, q=size: S / 4 / q))


def sevens(path):
    import build_turn123 as TT
    r, _, lab = TT.comp("E8"); A2 = TT.comp("A2")[2]; D4 = [np.zeros(4), np.array([1., 0, 0, 0])]; RC, _ = TT.hand(); out, tot = {}, C()
    for i, j, d, m, size, net, _ in pickle.load(open(path, "rb")):
        v = lab[j][1]; big = max(TT.blocks(r[abs(r @ v - np.round(r @ v)) < 1e-6]), key=len, default=[])
        if len(big) != 126: continue
        s = np.linalg.svd(big)[2][:7]; V = [lab[i][1], v, D4[d], A2[m][1]]; V2, n = TT.V2_of(V), []
        for a in range(6):
            x, k = TT.table("E8", 0, a, v); q = abs(((x @ s.T)**2).sum(1) - 1.5) < 1e-6; h7 = np.bincount(k[q], minlength=37 * 36)[:37 * 36].reshape(37, 36).astype(float); t = 0
            for (g, ph), mult in RC[a].items():
                H = TT.conv(TT.conv(h7, TT.hist(TT.table("E8", 0, a, V[0])[1])), TT.conv(TT.hist(TT.table("D4", g[0], a, V[2])[1]), TT.hist(TT.table("A2", g[1], a, V[3])[1]))); t += mult * H[36, (round(18 * a * V2) - ph) % 36]
            n.append(round(t / 56, 3))
        tot[size, abs(net[0]), sum(n)] += 1; out.setdefault((size, abs(net[0]), tuple(n)), []).append((i, j, d, m))
    print("(roots of the visible force, families, number of 56): strings", dict(sorted(tot.items())))
    for k, z in sorted(out.items()): print("  ", k, len(z), z[:3])


def want():
    """slopes with which the three forces would meet exactly, if the eights weigh exp(-S/q) of the string; and the two best contents with their mass free"""
    import build_pureworld as PW
    from build_onesize import INV
    for k, x in (("two net 28: 3+3bar + doublet", (.8, 4, 8)), ("three net 28: 3+3bar + two doublets + singlets", (3.2, 8, 8))): print("mass of the eights free,", k, ":", min(meet(x, lambda S, t=t: t) for t in np.arange(0, 30, .5)))
    PW.SIZE_OF_FORCE[0] = 6.; w = 1 / np.array([5 / 3, 1, 1])
    for q in (24, 20, 16, 14, 8):
        for y in (21, 23, 25): m = PW.brake(y); T = math.log(PW.string(y) / m); t = min(T, 2 * math.pi * y / q); print(f"eights at exp(-S/{q}), 1/alpha {y}: slopes (Y, weak, colour)", np.round(((INV(m) + PW.BS * T / PW.PI2) * w - y) * PW.PI2 / t, 1).tolist())


def balance():
    """W = A exp(-S/6) + B exp(-S/5), signs opposite: dW/dS = 0 at S = 30 log(6 B / 5 A); string (8,5,4): A = 6 x^(27/6), B = (5/3) (9 h k)^(1/5) x^(5/5), h = x^6, k = x^3"""
    for y in (15, 20, 25): print("1/alpha", y, "asks B / A =", round(5 / 6 * math.exp(2 * math.pi * y / 30), 1))
    r = 5 / 3 * 9**.2 / 6; print("(8,5,4): B / A =", round(r, 2), "x^(-1.7)", {x: (round(r * x**-1.7, 1), "1/alpha", round(30 * math.log(1.2 * r * x**-1.7) / 2 / math.pi, 1)) for x in (.37, .2, .1, .03)}, "| powers of x = 0.37 that B / A = 157 needs beyond 0.43:", round(math.log(157 / r) / -math.log(.37), 1))


if __name__ == "__main__": {"hand": hand, "sevens": sevens, "want": want, "balance": balance}[sys.argv[1]](*sys.argv[2:])
