#!/usr/bin/env python3
# ruff: noqa: E402, E501, E701, E702, E731, E741, N803, N806
"""build-six: rules of order six (order three with W charged, times a matter parity) and the parity of the quarks they leave at m (report build-six.md)

C74, PURE, M (environment): as in build_six2.py
parities PLACE      : every sign rule with net three odd Q, u, d, L, e (first-order top or not): even and odd fields of each kind, D = 0
sets PLACE OUT      : every rule of order six with D = 0 and no U(1) left: light pairs by parity
"""
import collections
import itertools
import pickle
import sys

import build_light25 as G
import numpy as np

C, Z, B, L = collections.Counter, G.Z, G.B, G.L


def signs(s):
    """all sign rules with net three odd families and none even, some odd-odd-even Q u H in charge: {even singlets: signs of the fields}; for each set of even singlets the first one"""
    K = G.fields(s); return Z.signs(s, [(q, u, h) for q in K["Q"] for u in K["u"] for h in K["Hu'"]])[0]


def parities(place):
    s = Z.string(place); K = G.fields(s); P = signs(s); print("string", Z.M0, place, "| even sets", len(P)); n = C()
    for e, p in P.items():
        flat = L.flat(s.X[list(e)], s.t) if e else None; rank = np.linalg.matrix_rank(s.X[np.array(e)[flat]], tol=1e-6) if flat is not None and len(flat) else 0
        n[len(e), rank, tuple((k, sum(1 for i in v if not p[i]), sum(1 for i in v if p[i])) for k, v in K.items() if k in ("Q", "Qbar", "d", "dbar", "Hd", "Hu", "u"))] += 1
    for k, v in sorted(n.items()): print("  ", v, "x even singlets", k[0], "rank with D = 0", k[1], "| (kind, even, odd)", *k[2], flush=True)


def sets(place, out):
    s, V, mod, w, roots, E, at, o, e, ww = G.rules(place, "0"); r = len(o) - 1; assert o[-1] == 3; test = G.Flat(s, E); bit = 1 << np.arange(len(E), dtype=np.int64); kinds = {k: v for k, v in B.kinds(s.c, s.w, s.y).items() if k[0] != "1"}; use = sorted({int(i) for v in kinds.values() for I in v for i in I})
    size = lambda M: int((Z.match(Z.csr_matrix(M), "column") >= 0).sum()) if M.size else 0; ch = np.array(list(itertools.product(range(3), repeat=r))); m = np.unique((((ch @ e[:, :r].T + e[:, r]) % 3) == 0) @ bit); res = {}
    for pe, p in signs(s).items():
        m0 = int(np.isin(E, pe) @ bit); done = set()
        for u in np.unique(m & m0):
            if bin(int(u)).count("1") < r or not all(int(u) & int(b) for b in test.bad) or not test(np.int64(u)): continue
            F = E[(int(u) >> np.arange(len(E))) & 1 == 1]; f = L.flat(s.X[F], s.t)
            if f is None or np.linalg.matrix_rank(s.X[F[f]], tol=1e-6) < r: continue
            F = tuple(int(i) for i in F[f])
            if F in done: continue
            done.add(F); at2, o2 = G.group(np.vstack([V[use], w, V[list(F)]]), mod, np.vstack([roots, V[list(F)]])); q = np.array([v or 10**9 for v in o2]); a = dict(zip(use, at2(V[use]), strict=True)); W0 = at2(w)[0] % q; light = {}
            if not W0.any(): continue
            for k, (I, J) in kinds.items():
                for sign in (0, 1):
                    A, D_ = [i for i in I if p[i] == sign], [j for j in J if p[j] == sign]
                    if not A or not D_: continue
                    z = (np.array([a[i] for i in A])[:, None] + np.array([a[j] for j in D_])[None]) % q; up, mid = (z == W0).all(2), (z == 0).all(2); b, c = size(up), size(up | mid); full = min(up.shape)
                    if full - b: light[G.name(k) + " " + "eo"[sign]] = (c - b, full - c)
            res[F] = (len(pe), light)
    pickle.dump(res, open(out, "wb")); n = C(str(v) for v in res.values()); print("rules of order six with D = 0 and no U(1) left: sets of values", len(res), "| different results", len(n), "| light by the rule: kind, sign (e even, o odd): (at m, needs a bridge)")
    for k, v in sorted(n.items(), key=lambda t: (t[0].count("Q(1/6)"), t[0]), reverse=True): print("  ", v, k)


def numbers():
    """W = 2, theta = 1, modulo six; odd = matter.  2 A = 2 C + sum over triplets (doublets) of (number - 1).  Families with number 1 and the Higgs pair 0, but some family fields have 5 and take their mass through a new pair at m (number 1 and 5) and a neutral S of number 4"""
    W, S = 2, 4
    for (d, D, Q), qu, le in (((4, 1, 2), {"d": 1}, 0), ((3, 0, 2), {"d": 2}, 1), ((5, 2, 2), {}, 0)):
        fam = {k: [1, 1, 1] for k in "Qudle"}
        for k, n in qu.items(): fam[k][:n] = [5] * n
        fam["l"][:le] = [5] * le
        three = 6 + 2 * sum(q - 1 for q in fam["Q"]) + sum(q - 1 for k in "ud" for q in fam[k]) - 2 * d - 4 * Q; two = 4 + 3 * sum(q - 1 for q in fam["Q"]) + sum(q - 1 for q in fam["l"]) - 2 - 2 * D - 6 * Q
        print("content d, D, Q", (d, D, Q), "numbers", fam, "| 2 A colour, weak modulo six", three % 6, two % 6, "| direct masses:", {k: [(1 + q + 0) % 6 == W for q in fam[k]] for k in "udle"}, "| a 5 joined by S to the new partner 5:", (5 + 5 + S) % 6 == W)
        z = {n: any(sum(f) % 6 == W for f in itertools.product(*g)) for n, g in {"u d d": (fam["u"], fam["d"], fam["d"]), "Q L d": (fam["Q"], fam["l"], fam["d"]), "L L e": (fam["l"], fam["l"], fam["e"]), "mu": ((0,), (0,)), "S mu": ((S,), (0,)), "Q Q Q L": (*[fam["Q"]] * 3, fam["l"]), "u u d e": (fam["u"], fam["u"], fam["d"], fam["e"])}.items()}; print("   allowed in W:", z)


if __name__ == "__main__": {"parities": parities, "sets": sets, "numbers": numbers}[sys.argv[1]](*sys.argv[2:])
