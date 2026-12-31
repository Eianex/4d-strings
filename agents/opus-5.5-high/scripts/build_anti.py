#!/usr/bin/env python3
# ruff: noqa: E402, E501, E701, E702, E731, E741, N803, N806
"""build-anti: where the opposite families live (report build-anti.md)

C74 (environment): folder with build_turn123.py and build_line3.py of the branch build-excess
mothers : the 604 strings of the turn (1,2,3)/6 without a line: tens, antitens, antifives and fives of the visible SU(5) (or of the SU(5) inside SO(10), E6), sector by sector
places N OUT [A B] [e7] : (M in the environment = mother, or 13,26,31) every line of order N (2 or 3): places with three net families, with the numbers of Q, u, d, L, e and of their opposites; part A of B; e7: only lines that leave a hidden E7 whole or cut it to SU(8) (lock)
table IN ...      : how many places by numbers of opposites
"""
import ast
import collections
import itertools
import os
import pathlib
import pickle
import sys
import time
import types

import numpy as np

sys.path[:0] = [os.environ.get("C74", "."), str(pathlib.Path(__file__).resolve().parent)]
import build_turn123 as TT

C = collections.Counter


def mothers():
    """as TT.mothers, with a field and its opposite counted apart; every left-handed field once"""
    RC, _ = TT.hand(); A, B = TT.comp("E8")[2], TT.comp("A2")[2]; D = [np.zeros(4), np.array([1., 0, 0, 0])]; P = np.arange(36); H, out = {}, []
    T3 = {(d, m, a, g): TT.conv(TT.hist(TT.table("D4", g[0], a, v4)[1]), TT.hist(TT.table("A2", g[1], a, v2)[1])) for d, v4 in enumerate(D) for m, (_, v2) in enumerate(B) for a in range(6) for g in {g for g, _ in RC[a]}}
    T2 = {(j, a): TT.hist(TT.table("E8", 0, a, v)[1]) for j, (_, v) in enumerate(A) for a in range(6)}; W = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 0, 0, 0))
    for i, (_, v) in enumerate(A):
        for b in TT.visible(v):
            s = TT.sample(b); F = []
            for a in range(6):
                x, k = TT.table("E8", 0, a, v); q = np.round(x @ s.T).astype(int); F.append([np.bincount(k, (q == w).all(1) * 1., minlength=37 * 36)[:37 * 36].reshape(37, 36) for w in W])
            for j, d, m in itertools.product(range(len(A)), range(2), range(len(B))):
                V2 = TT.V2_of([v, A[j][1], D[d], B[m][1]])
                if abs(3 * V2 - round(3 * V2)) > 1e-6: continue
                n = np.zeros((6, 4))
                for a in range(6):
                    for (g, ph), mult in RC[a].items():
                        if (j, d, m, a, g) not in H: H[j, d, m, a, g] = TT.conv(T2[j, a], T3[d, m, a, g])
                        G = H[j, d, m, a, g][::-1][:, (round(18 * a * V2) - ph - P) % 36]; n[a] += [mult * (f * G).sum() for f in F[a]]
                out.append((i, j, d, m, len(b), n.round().astype(int)))
    print("strings x blocks", len(out)); name = {20: "SU(5)", 40: "SO(10)", 72: "E6"}; seen = {}
    for *o, size, n in out:
        t = n.sum(0); n = n if t[0] >= t[1] else n[:, [1, 0, 3, 2]]; t = n.sum(0)                                      # ten, antiten, five of W[2], its opposite
        assert t[0] - t[1] == t[2] - t[3], (o, t); seen.setdefault((name[size], int(t[0] - t[1]), tuple(map(tuple, n.tolist()))), []).append(tuple(o))
    for (g, net, n), v in sorted(seen.items(), key=lambda t: (t[0][0], t[0][1], t[0][2])):
        t = np.array(n).sum(0).tolist(); print(f"{g:6s} net {net:3d} | tens {t[0]}+{t[1]} fives {t[2]}+{t[3]} | by sector 0..5", " ".join(f"{a}/{b},{c}/{e}" for a, b, c, e in n), "|", len(v), "strings, e.g.", v[0])


def engine(order):
    """build_line3.py for this mother, order two with the changes of build_six2.py; count() keeps a field and its opposite apart"""
    M = tuple(map(int, os.environ["M"].split(",")))
    if len(M) == 4: TT.patch(); os.environ.update(THIRD="D4A2", MOTHER=",".join(map(str, TT.index(*M))))
    else: os.environ.update(THIRD="E6", MOTHER=",".join(map(str, M)))
    t = pathlib.Path(TT.__file__).with_name("build_line3.py").read_text()
    if order == 2:
        f = next(n for n in ast.parse(pathlib.Path(__file__).with_name("build_six2.py").read_text()).body if getattr(n, "name", "") == "order_two"); new = next(n.value for n in f.body if isinstance(n, ast.Assign) and n.targets[0].id == "new")
        for a, b in ast.literal_eval(new): assert t.count(a) == 1, a; t = t.replace(a, b)
    for a, b in (("f = (q == v).all(1) * 1 - (q == (v[1], v[0], v[2], -v[3])).all(1)", "z.append(np.bincount(inv, (q == v).all(1) * 1., len(c)))"), ("z.append(np.bincount(inv, f, len(c)))", "z.append(np.bincount(inv, (q == (v[1], v[0], v[2], -v[3])).all(1) * 1., len(c)))"),
                 ("np.zeros(5 * len(pl[i]))", "np.zeros(10 * len(pl[i]))"), (".reshape(-1, 5)\n", ".reshape(-1, 10)\n                full, net = net, net[:, ::2] - net[:, 1::2]\n"), ("out += [(i, j, m, e, q) for q in three]", "out += [((i, j, m, e, q), full[q].tolist()) for q in three]")):
        assert t.count(a) == 1, a; t = t.replace(a, b)
    t = t[:t.index('if __name__ == "__main__"')]; m = types.ModuleType("build_line3"); m.__file__ = "build_line3"; exec(compile(t, "build_line3_anti", "exec"), m.__dict__); return m


def places(order, out, a="0", b="1", lock="", limit="100"):
    L = engine(int(order)); O = L.classes(); full = L.classes; r = L.comp("E8")[0]; g = r[abs(r @ L.VV[1] - np.round(r @ L.VV[1])) < 1e-6]; big = max(L.blocks(g), key=len) if len(g) else g; J = list(range(len(O[1]))); t0 = time.time()
    left = lambda w: "+".join(sorted(L.name(x)[0] for x in L.blocks(big[abs(big @ w - np.round(big @ w)) < 1e-6])))
    if lock: assert len(big) == 126; J = [j for j in J if left(O[1][j]) in ("E7", "SU(8)")]; L.classes = lambda: [O[0], [O[1][j] for j in J], O[2]]
    L.count(out, a, b, limit); L.classes = full; z = [((o[0], J[o[1]], *o[2:]), n) for o, n in pickle.load(open(out, "rb"))]; pickle.dump(z, open(out, "wb")); print("mother", os.environ["M"], "order", order, "hidden", L.name(big)[0] if len(g) else "-", "classes", [len(o) for o in O], "used", len(J), "places", len(z), round(time.time() - t0), "s", flush=True)
    if len(big) == 126: print("  hidden force left by the line:", dict(C(left(O[1][o[1]]) for o, _ in z)))
    table(out)


def table(*files):
    """opposites (Qbar, dbar, ubar, ebar, Lbar), hand of the families put to three"""
    n = C(); e = {}
    for f in files:
        for o, k in pickle.load(open(f, "rb")):
            k = k if k[0] > k[1] else [k[i ^ 1] for i in range(10)]; key = (k[1], k[5], k[3], k[9], k[7]); n[key] += 1; e.setdefault(key, o)
    two = sum(v for k, v in n.items() if k[0] >= 2 and k[1] >= 3); print("  places", sum(n.values()), "| with two Qbar", sum(v for k, v in n.items() if k[0] >= 2), "| two Qbar and three dbar", two, "| two Qbar and four dbar", sum(v for k, v in n.items() if k[0] >= 2 and k[1] >= 4), "| and at most one ubar, ebar", sum(v for k, v in n.items() if k[0] >= 2 and k[1] >= 3 and k[2] <= 1 and k[3] <= 1))
    for k, v in sorted(n.items(), reverse=True): print("   Qbar dbar ubar ebar Lbar", k, "x", v, "e.g.", e[k])


if __name__ == "__main__": {"mothers": mothers, "places": places, "table": table}[sys.argv[1]](*sys.argv[2:])
