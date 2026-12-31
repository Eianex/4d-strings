#!/usr/bin/env python3
# ruff: noqa: B023, E402, E501, E701, E702, E731, E741, N803, N806
"""build-anti: where the opposite families live (report build-anti.md)

C74 (environment): folder with build_turn123.py and build_line3.py of the branch build-excess
mothers : the 604 strings of the turn (1,2,3)/6 without a line: tens, antitens, antifives and fives of the visible SU(5) (or of the SU(5) inside SO(10), E6), sector by sector
places N OUT [A B] [e7] : (M in the environment = mother, or 13,26,31) every line of order N (2 or 3): places with three net families, with the numbers of Q, u, d, L, e and of their opposites; part A of B; e7: only lines that leave a hidden E7 whole or cut it to SU(8) (lock)
odd N IN Q,d,u,e,L [PLACES] [LIMIT] : for the places of IN with these opposites: every sign rule that leaves our forces alone, three net odd families and no net even one: odd and even opposites, and whether the even neutrals pay D = 0
best N IN [LIMIT]  : one place for each content with two Qbar and three dbar and each table of sectors, after taking out the pairs that the broken bosons eat (string = more than our forces): the most odd Qbar and dbar that an exact parity with D = 0 allows
still N IN         : unturned fields: for each content how many Q, Qbar, u, ubar of the sector 00, and the lone-sign rule of the report (A.7)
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


def seen(L, o):
    """fields of a place: charges, kinds with the hand of the families put to that of Q = (3, 2, 1/6)"""
    O = L.classes(); i, j, m, e, q = o; ln = L.Line([O[0][i], O[1][j], O[2][m]], L.ZZ[e]); col, k, Y = L.broken(O[0][i])[q]; sm = np.hstack([np.vstack([col, k, Y]), np.zeros((4, 21))]); lab, X = ln.fields(); g = ln.gauge(); c = np.round(np.c_[X @ sm[:2].T, X @ sm[2], 6 * X @ sm[3]], 3) + 0.
    at = lambda s, w: np.flatnonzero((c == ([v * s for v in w] if s > 0 else (-w[0], -w[1], w[2], -w[3]))).all(1))
    n = lambda s: len(at(s, (1, 0, 1, 1))) - len(at(-s, (1, 0, 1, 1))); s = 1 if n(1) > 0 else -1
    if s < 0: c[:, :2] *= -1; c[:, 3] *= -1                                                                            # name the opposite hand
    at = lambda *w: np.flatnonzero((c == w).all(1)); K = dict(Q=at(1, 0, 1, 1), Qbar=at(0, 1, 1, -1), u=at(0, 1, 0, -4), ubar=at(1, 0, 0, 4), d=at(0, 1, 0, 2), dbar=at(1, 0, 0, -2), e=at(0, 0, 0, 6), ebar=at(0, 0, 0, -6), L=at(0, 0, 1, -3), Lbar=at(0, 0, 1, 3), N=at(0, 0, 0, 0))
    return X, lab, sm, g, K


def odd(order, inp, want, only="", limit="45", cap="19"):
    from build_fewloose import solve
    L = engine(int(order)); want = tuple(map(int, want.split(","))); t0 = time.time(); P0 = [o for o, k in pickle.load(open(inp, "rb")) if (lambda k: (k[1], k[5], k[3], k[9], k[7]))(k if k[0] > k[1] else [k[i ^ 1] for i in range(10)]) == want]; P0 = [tuple(map(int, z.split(","))) for z in only.split("/")] if only else P0
    print("places with", want, len(P0))
    for o in P0:
        if time.time() - t0 > float(limit): print("clock"); break
        X, lab, sm, g, K = seen(L, o); ours = g[abs(g - g @ np.linalg.pinv(sm[:3]) @ sm[:3]).max(1) < 1e-6]; assert len(ours) == 8; Z = L.integers(np.vstack([X, ours])); R, Z = Z[len(X):], Z[:len(X)]; _, k = solve(R, [0] * len(R), 2); n = len(k); assert n <= int(cap), n
        # the neutral fields by their row modulo two; a rule acts on rows of k
        A = (Z @ k.T) % 2; got = {}; tot = 0; pr = [(K["Q"], K["Qbar"]), (K["u"], K["ubar"]), (K["d"], K["dbar"]), (K["e"], K["ebar"]), (K["L"], K["Lbar"])]
        for part in range(0, 2**n, 2**13):
            r = (np.arange(part, min(2**n, part + 2**13))[:, None] >> np.arange(n)) & 1; f = lambda I: ((r @ A[I].T) % 2).sum(1); ok = np.ones(len(r), bool)
            for a, b in pr: ok &= f(a) - f(b) == len(a) - len(b)
            r = r[ok]; tot += len(r)
            if len(r):
                c = np.stack([((r @ A[b].T) % 2).sum(1) for _, b in pr], 1); even = (r @ A[K["N"]].T) % 2 == 0
                for v, w in zip(c.tolist(), even, strict=True): got.setdefault(tuple(v), {}).setdefault(w.tobytes(), w)
        print("place", o, "forces", "/".join(sorted(L.name(b)[0] for b in L.blocks(g))), "| neutral", len(K["N"]), "| sign rules", 2**n, "with odd families", tot, "| D = 0 with all neutrals", L.flat(X[K["N"]], X.sum(0)) is not None, flush=True); sh = 0
        print("   by sector (kθ, line):", {q: dict(sorted(C(f"{lab[i][0]}{lab[i][1]}" for i in K[q]).items())) for q in ("Q", "Qbar", "u", "e", "ubar", "ebar")})
        for v, w in sorted(got.items(), key=lambda t: (-min(t[0][0], 2), -t[0][2])):
            if time.time() - t0 > float(limit) or sh > 14: print("   ..."); break
            z = sorted(w.values(), key=lambda q: -q.sum()); yes = [q for q in z[:60] if q.any() and L.flat(X[K["N"][q]], X.sum(0)) is not None]; sh += 1
            print("   odd Qbar ubar dbar ebar Lbar", v, "even", tuple(len(b) - x for (_, b), x in zip(pr, v, strict=True)), "| sets of even neutrals", len(w), "of the 60 largest pay D = 0:", len(yes), "largest", int(yes[0].sum()) if yes else 0, flush=True)


EATS = dict(Qbar=(0, 1, 1, -1), ubar=(1, 0, 0, 4), dbar=(1, 0, 0, -2), ebar=(0, 0, 0, -6), Lbar=(0, 0, 1, 3))


def eaten(X, K, sm, g):
    """roots with the charges of Qbar, ubar, dbar, ebar, Lbar: each takes one field and one opposite of that kind (hand as in seen)"""
    c = np.round(np.c_[g @ sm[:2].T, g @ sm[2], 6 * g @ sm[3]], 3) + 0.; q = np.round(np.r_[X[K["Q"][0]] @ sm[:2].T], 3); c = c if tuple(q) == (1, 0) else c * [-1, -1, 1, -1]
    return {k: np.flatnonzero((c == w).all(1)) for k, w in EATS.items()}


def best(order, inp, limit="50", cap="19"):
    from build_fewloose import solve
    L = engine(int(order)); t0 = time.time(); done, n = {}, 0
    for o, k in sorted(pickle.load(open(inp, "rb")), key=lambda t: str(t[1])):
        k = k if k[0] > k[1] else [k[i ^ 1] for i in range(10)]
        if k[1] < 2 or k[5] < 3: continue
        if time.time() - t0 > float(limit): print("clock: places looked at", n); break
        n += 1; X, lab, sm, g, K = seen(L, o); sig = (tuple(k), tuple(sorted(L.name(b)[0] for b in L.blocks(g))), tuple(tuple(sorted(C((lab[i][0], lab[i][1]) for i in K[q]).items())) for q in ("Q", "Qbar", "u", "d", "dbar", "e", "L")))
        eat = eaten(X, K, sm, g); ne = [len(eat[q]) for q in ("Qbar", "ubar", "dbar", "ebar", "Lbar")]; sig += (tuple(ne),)
        if sig in done: done[sig][0] += 1; continue
        done[sig] = [1]
        if k[1] - ne[0] < 2 or k[5] - ne[2] < 3 or min(k[3] - ne[1], k[9] - ne[3], k[7] - ne[4]) < 0: done[sig] += [o, []]; continue
        ours = g[abs(g - g @ np.linalg.pinv(sm[:3]) @ sm[:3]).max(1) < 1e-6]; Z = L.integers(np.vstack([X, g, ours])); R, G, Z = Z[len(X) + len(g):], Z[len(X):len(X) + len(g)], Z[:len(X)]; _, q = solve(R, [0] * len(R), 2); m = len(q); assert m <= int(cap), m
        A, AG = (Z @ q.T) % 2, (G @ q.T) % 2; pr = [(K["Q"], K["Qbar"]), (K["u"], K["ubar"]), (K["d"], K["dbar"]), (K["e"], K["ebar"]), (K["L"], K["Lbar"])]; got = {}
        for part in range(0, 2**m, 2**13):
            r = (np.arange(part, min(2**m, part + 2**13))[:, None] >> np.arange(m)) & 1; f = lambda I: ((r @ A[I].T) % 2).sum(1)
            for a, b in pr: r = r[f(a) - f(b) == len(a) - len(b)]
            if len(r):
                c = np.stack([f(b) - ((r @ AG[eat[u]].T) % 2).sum(1) for (_, b), u in zip(pr, EATS, strict=True)], 1); even = (r @ A[K["N"]].T) % 2 == 0
                for v, w in zip(c.tolist(), even, strict=True): got.setdefault(tuple(v), {}).setdefault(w.tobytes(), w)
        out = []
        for v, w in got.items():
            if min(v) < 0 or any(len(b) - e_ - x < 0 for (_, b), x, e_ in zip(pr, v, ne, strict=True)): continue      # a boson needs a pair of its own sign to eat
            z = sorted(w.values(), key=lambda q: -q.sum()); yes = next((q for q in z[:20] if q.any() and L.flat(X[K["N"][q]], X.sum(0)) is not None), None)
            if yes is not None: out.append((min(v[0], 2), min(v[2], 4), v, int(yes.sum())))
        out.sort(reverse=True); done[sig] += [o, [(v, tuple(len(b) - e_ - x for (_, b), x, e_ in zip(pr, v, ne, strict=True)), n_) for _, _, v, n_ in out[:3]]]
    hit = 0; print("  after the bosons have eaten: places with two Qbar and three dbar", sum(v[0] for v in done.values() if v[2] or v[2] is None), "| the kinds with too few, or with no parity whose signs let the bosons eat, are not printed")
    print("  most odd (Qbar, dbar) -> places:", dict(sum((C({((v[2][0][0][0], v[2][0][0][2]) if v[2] else "none"): v[0]}) for v in done.values()), C())))
    for s, v in sorted(done.items(), key=lambda t: (-min(t[1][2][0][0][0], 2) if t[1][2] else 0, -t[1][2][0][0][2] if t[1][2] else 0)):
        if not v[2]: continue
        k = s[0]; good = [z for z in v[2] if z[0][0] >= 2 and z[0][2] >= 3]; hit += v[0] * bool(good)
        print("  ", v[0], "places, e.g.", v[1], "opposites Q d u e L", (k[1], k[5], k[3], k[9], k[7]), "eaten Q u d e L", s[3], "/".join(s[1]), "| (odd Qbar ubar dbar ebar Lbar), (even), even neutrals:", *v[2][:2], "<==" if good else "", flush=True)
    print("mother", os.environ["M"], "order", order, "places with two Qbar and three dbar", n, "kinds", len(done), "| with two odd Qbar and three odd dbar", hit)


def still(order, inp, limit="45"):
    """the five numbers i of a ten under the hidden half SU(5)' of the first E8: what the unturned sector keeps of each"""
    L = engine(int(order)); O = L.classes(); r = L.comp("E8")[0]; t0 = time.time(); n = C(); memo = {}
    for o, k in pickle.load(open(inp, "rb")):
        if time.time() - t0 > float(limit): print("clock"); break
        k = k if k[0] > k[1] else [k[i ^ 1] for i in range(10)]; i, q = o[0], o[4]
        if (i, q, k[0] - k[1]) not in memo:
            X, lab, sm, g, K = seen(L, o); f = lambda a: sum(1 for j in K[a] if lab[j][0] == 0 and lab[j][1] == 0); h = np.flatnonzero((abs(g[:, 8:]) < 1e-6).all(1)); e = eaten(X, K, sm, g[h]); memo[i, q, 3] = f("Q"), f("Qbar"), len(e["Qbar"]), f("u"), f("ubar"), len(e["ubar"])
        n[(k[1], k[3], k[9]), memo[i, q, 3]] += 1
    for (a, b), v in sorted(n.items(), reverse=True): print("   opposites Q u e", a, "| unturned Q Qbar boson, u ubar boson", b, "| five in all" if sum(b) == 5 else "| NOT FIVE", "| of kind u", "odd" if sum(b[3:]) % 2 else "even", "x", v)


def table(*files):
    """opposites (Qbar, dbar, ubar, ebar, Lbar), hand of the families put to three"""
    n = C(); e = {}
    for f in files:
        for o, k in pickle.load(open(f, "rb")):
            k = k if k[0] > k[1] else [k[i ^ 1] for i in range(10)]; key = (k[1], k[5], k[3], k[9], k[7]); n[key] += 1; e.setdefault(key, o)
    two = sum(v for k, v in n.items() if k[0] >= 2 and k[1] >= 3); print("  places", sum(n.values()), "| with two Qbar", sum(v for k, v in n.items() if k[0] >= 2), "| two Qbar and three dbar", two, "| two Qbar and four dbar", sum(v for k, v in n.items() if k[0] >= 2 and k[1] >= 4), "| and at most one ubar, ebar", sum(v for k, v in n.items() if k[0] >= 2 and k[1] >= 3 and k[2] <= 1 and k[3] <= 1))
    for k, v in sorted(n.items(), reverse=True): print("   Qbar dbar ubar ebar Lbar", k, "x", v, "e.g.", e[k])


if __name__ == "__main__": {"mothers": mothers, "places": places, "odd": odd, "best": best, "still": still, "table": table}[sys.argv[1]](*sys.argv[2:])
