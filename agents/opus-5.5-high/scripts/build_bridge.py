#!/usr/bin/env python3
# ruff: noqa: E402, E501, E701, E702, E731, E741, N803, N806
"""build-bridge: neutral fields of number 1 or 2 of the order-three rule of (8,5,4) as a bridge for the missing quark masses (report build-bridge.md)

C74, PURE, M (environment): as in build_six2.py
neutrals : numbers of the 37 neutrals; masses of the ones of number 1 among themselves, to all orders and with four values or fewer; what each S couples
"""
import collections
import itertools
import sys

import build_light25 as G
import numpy as np

C, Z, B, L = collections.Counter, G.Z, G.B, G.L
PLACE = "8,5,4,0,9"; VALUES = (89, 280, 285, 297, 302, 310, 311, 313, 317, 347, 350, 359, 370, 382)


def start():
    """string, vectors, function field -> number of the rule (0, 1, 2 with W = 2), function (fields) -> allowed to all orders"""
    s = Z.string(PLACE); V, mod, w, roots = G.every(s); s.set(np.array(VALUES)); at, o = G.group(np.vstack([V, w]), mod, np.vstack([roots, V[list(VALUES)]])); j = next(i for i, q in enumerate(o) if q % 3 == 0 and q and at(w)[0][i]); W0 = at(w)[0]; a = at(V); q = np.array([v or 10**9 for v in o])
    allowed = lambda *f: bool((a[list(f)].sum(0) % q == W0 % q).all()); E = [int(i) for i in s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)]]; num = lambda i: int(a[i][j]) % 24 // 8; assert o[j] == 24 and W0[j] == 16
    return s, V, mod, w, roots, a, q, W0, num, allowed, E


def least(s, *f, most=4): n = s.find(*f, most=most)[0]; return n if n < 99 else None


def neutrals():
    s, V, mod, w, roots, a, q, W0, num, allowed, E = start(); K = G.fields(s); off = [i for i in E if i not in VALUES]; N = {n: [i for i in off if num(i) == n] for n in (0, 1, 2)}; print("off:", {n: len(v) for n, v in N.items()}); by = lambda I: {n: [i for i in I if num(i) == n] for n in (0, 1, 2)}
    size = lambda M: int((Z.match(Z.csr_matrix(M), "column") >= 0).sum()); one = N[1]; M = np.array([[allowed(i, j) for j in one] for i in one]); Mn = [[least(s, i, j) for j in one] for i in one]; print("S(1) S(1) in the superpotential: rank to all orders", size(M), "of", len(one), "| rank with n values or fewer", {n: size(np.array([[z is not None and z <= n for z in r] for r in Mn])) for n in range(1, 5)}); print("\\n".join(f"   {i}: " + " ".join("." if z is None else str(z) for z in r) for i, r in zip(one, Mn, strict=True)))
    c = {k: by(v) for k, v in K.items()}; print("numbers", {k: {n: len(z) for n, z in v.items() if z} for k, v in c.items()})
    for S in one:
        r = {}
        for what, I, J in (("Qbar(2) Q(2) S", c["Qbar"][2], c["Q"][2]), ("dbar(0) d(1) S", c["dbar"][0], c["d"][1])): r[what] = dict(sorted(C(str(least(s, i, j, S)) if allowed(i, j, S) else "no" for i, j in itertools.product(I, J)).items()))
        print("   S", S, "sector", s.sec[S].tolist(), r, "| S S H_u(0) H_d(0) allowed", any(allowed(S, S, i, j) for i in c["Hu"][0] for j in c["Hd'"][0]))
    print("S(2) alone in the superpotential, least number of values:", {i: least(s, i) if allowed(i) else "no" for i in N[2]})


def proton():
    s, V, mod, w, roots, a, q, W0, num, allowed, E = start(); vis = lambda z, b, y: [int(i) for i in np.flatnonzero((s.c == z).all(1) & (s.w == b) & (abs(s.y - y) < .01))]; O = (0, 0)
    Q, u, d, Lm, Lp, e, H, d2, d3 = vis((1, 0), 1, 1), vis((-1, 0), 0, -4), vis((-1, 0), 0, 2), vis(O, -1, -3), vis(O, 1, -3), vis(O, 0, 6), vis(O, -1, 3), vis((1, -1), 0, 2), vis((0, 1), 0, 2)
    def n(*f): z = least(s, *f); z = z if z is not None else Z.deep(s, *f, top=7) if allowed(*f) else 99; return "never" if not allowed(*f) else ">7" if z == 99 else z
    def table(what, *g):
        z = {}
        for f in itertools.product(*g):
            r = n(*f)
            if r != "never": z.setdefault(tuple(num(i) for i in f), C())[r] += 1
        print("  ", what, {k: dict(sorted(v.items(), key=lambda t: str(t[0]))) for k, v in sorted(z.items())}, flush=True)
    print("least number of values, by numbers of the fields"); table("Q u H", Q, u, [i for i in H if num(i) == 0]); table("Q d L (Yukawa or lepton number)", Q, d, [i for i in Lm if num(i) == 0]); table("L L e (Yukawa or lepton number)", [i for i in Lm if num(i) == 0], [i for i in Lp if num(i) == 0], e); table("L(1) L(0) e", [i for i in Lm if num(i) == 1], [i for i in Lp if num(i) == 0], e); table("u d d", u, [i for i in d2 if num(i) == 1], [i for i in d3 if num(i) == 1])
    one = [i for i in E if i not in VALUES and num(i) == 1]; print("  S S masses:", {(i, j): n(i, j) for i in one for j in one if i <= j and n(i, j) != "never"})


def leptons():
    s, V, mod, w, roots, a, q, W0, num, allowed, E = start(); K = G.fields(s); n = lambda *f: least(s, *f) if allowed(*f) else None; L0b = [i for i in K["Hd"] if num(i) == 0]; Q1, u1, d1 = ([i for i in K[k] if num(i) == 1] for k in ("Q", "u", "d"))
    print("L(0) Hu(2) mass, values:", {i: [n(i, j) for j in K["Hu"] if num(j) == 2] for i in L0b})
    for i in L0b: print("   Q(1) d(1) L", i, "sector", s.sec[i].tolist(), {(x, y): n(x, y, i) for x in Q1 for y in d1 if n(x, y, i) is not None})
    for i in [i for i in K["Hu'"] if num(i) == 0]: print("   Q(1) u(1) H", i, {(x, y): n(x, y, i) for x in Q1 for y in u1 if n(x, y, i) is not None})
    print("   d(1) dbar(1):", {(x, y): n(x, y) for x in d1 for y in K["dbar"] if num(y) == 1})


def other(values, bridge=""):
    s = Z.string(PLACE); V, mod, w, roots = G.every(s); F = [int(v) for v in values.split(",")]; E = [int(i) for i in s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)]]; K = G.fields(s); S = [int(v) for v in bridge.split(",")] if bridge else []
    at, o = G.group(np.vstack([V, w]), mod, np.vstack([roots, V[F + S]])); W0 = at(w)[0]; a = at(V); q = np.array([v or 10**9 for v in o]); print("rules left", o, "W", W0.tolist(), "bridge", S)
    for k, I in K.items():
        if I: print("  ", k, dict(C(tuple(a[i].tolist()) for i in I)))
    print("   neutrals off", dict(C(tuple(a[i].tolist()) for i in E if i not in F + S)), {i: a[i].tolist() for i in E if i not in F + S}); s.set(np.array(F)); X = Z.size(s, s.N)[15]; tab, fam = Z.content(s, 6); print("   size", X, {G.name(k): v for k, v in tab.items()}, "never", {G.name(k): v for k, v in fam.items() if v})
    cut = lambda v: v % q; ok = lambda *f: (cut(a[list(f)].sum(0)) == cut(W0)).all(); vis = lambda z, b, y: [int(i) for i in np.flatnonzero((s.c == z).all(1) & (s.w == b) & (abs(s.y - y) < .01))]
    print("   u d d possible, by classes:", dict(C((tuple(a[i].tolist()), tuple(a[j].tolist()), tuple(a[k].tolist())) for i in K["u"] for j in vis((1, -1), 0, 2) for k in vis((0, 1), 0, 2) if ok(i, j, k))))
    odd = {("1", 3.): 16.}; load = Z.cost(Z.heavy(s)); T = {k: np.array([[cut(a[i] + a[j]) for j in J] for i in I]) for k, (I, J) in B.kinds(s.c, s.w, s.y).items()}; size = lambda M: int((Z.match(Z.csr_matrix(M), "column") >= 0).sum()); low = {k: min(v.shape[:2]) - size((v == cut(W0)).all(2)) for k, v in T.items() if k[0] != "1"}; hot = G.rest(tab, low); low["2", 3.] = max(low["2", 3.] - 1, 0)
    for ex in (8, 13, 18, 27): g = G.grid(ex, X, Z.b8(s), load); m = abs(G.misses(g, hot, odd, X) - np.outer(g[:, 2], sum(G.slope(k) * n for k, n in low.items()) * G.W) / G.PW.PI2).max(1); i = int(m.argmin()); print("   light besides the Higgs", {G.name(k): v for k, v in low.items()}, f"brake x^({ex}/6) miss", round(float(m[i]), 2), "1/alpha", round(float(g[i, 0]), 1), "m", f"{g[i, 1]:.0e}", flush=True)


def second(values):
    s = Z.string(PLACE); V, mod, w, roots = G.every(s); F = [int(v) for v in values.split(",")]; at, o = G.group(np.vstack([V, w]), mod, np.vstack([roots, V[F]])); W0 = at(w)[0]; a = at(V); s.set(np.array(F)); E = [int(i) for i in s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)]]
    signs = Z.signs(s, Z.tops(s))[0]; P = next(p for e, p in signs.items() if set(F) <= set(e)); q = np.array([v or 10**9 for v in o]); assert o[1] == 24 and W0[1] == 16
    y = np.round(s.y).astype(int); num = lambda i: int((a[i][1] - y[i]) % 24) // 8; cls = lambda i: f"{num(i)}{'o' if P[i] else 'e'}"; assert all((a[i][1] - y[i]) % 8 == 0 for v in G.fields(s).values() for i in v)
    allowed = lambda *f: bool((a[list(f)].sum(0) % q == W0 % q).all()); vis = lambda z, b, t: [int(i) for i in np.flatnonzero((s.c == z).all(1) & (s.w == b) & (abs(s.y - t) < .01))]; O = (0, 0)
    K = G.fields(s); print("rules left", o, "size", Z.size(s, s.N)); print("numbers and signs (W = 2):", {k: dict(sorted(C(cls(i) for i in v).items())) for k, v in K.items() if v}); print("neutrals off:", {c: [i for i in E if i not in F and cls(i) == c] for c in sorted({cls(i) for i in E if i not in F})})
    def table(what, *g):
        z = {}
        for f in itertools.product(*g):
            if allowed(*f): r = least(s, *f); z.setdefault(" ".join(cls(i) for i in f), C())["more" if r is None else r] += 1
        print("  ", what, {k: dict(sorted(v.items(), key=lambda t: str(t[0]))) for k, v in sorted(z.items())}, flush=True)
    of = lambda I, *c: [i for i in I if cls(i) in c]; hu, hd = of(vis(O, -1, 3), "1e"), of(vis(O, -1, -3), "2e"); Q1, Q2 = vis((1, 0), 1, 1), vis((-1, 1), -1, 1)
    table("Q u Hu", Q1, vis((-1, 0), 0, -4), hu); table("Q d Hd", Q1, vis((-1, 0), 0, 2), hd); table("L e Hd", vis(O, 1, -3), vis(O, 0, 6), hd); table("triplet: Q L d(2e)", of(Q1, "1o", "0o"), of(vis((-1, 0), 0, 2), "2e"), of(vis(O, -1, -3), "0o", "1o", "2o")); table("triplet: Q Q dbar(1e)", of(Q2, "1o", "0o"), of(vis((0, -1), 1, 1), "1o", "0o"), of(vis((1, 0), 0, -2), "1e"))
    for S in E:
        if S not in F and cls(S) in ("1e", "2e"): table(f"S {S} Q Qbar", [S], Q1, K["Qbar"]); table(f"S {S} Hu Hd", [S], hu, of(vis(O, 1, -3), "2e")); table(f"S {S} S", [S], [i for i in E if i not in F and cls(i) in ("1e", "2e", "0e")])


if __name__ == "__main__": {"neutrals": neutrals, "proton": proton, "leptons": leptons, "other": other, "second": second}[sys.argv[1]](*sys.argv[2:])
