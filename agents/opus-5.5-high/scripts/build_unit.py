# ruff: noqa: E501, E701, E702, E731, E741
"""build-unit: the extra unit of colour, and what a whole SO(10) swallows (R18079, R18188-R18189, R18260-R18269)

seek PLACE X LINES VECTOR (2: bosons and pair weigh as the values; 0: at the string) : content at m under every rule of order three once the swallowed pairs are out, and the miss
every FILE  : free Q and Qbar of every place of a list of build_six2.py lines
one         : least miss of the forces with at most one Q at m
unit PLACE  : gauge blocks; 2 A of the rule of order three with the gauginos of the whole block of colour and weak force; pairs that the breaking to our forces swallows; fields left
(M, C74, PURE in the environment, helpers of branch opus-5.5-high/build-m72vac, as in build_rule3_strings.py)
2 A = sum of index x (number of the scalar - W / 2) + C x W, C of the whole block.
"""
import collections
import itertools
import sys

import build_light25 as Y
import numpy as np

C = collections.Counter
NAMES = {(1, 1, 1): "Q", (1, 0, -4): "ubar'", (1, 0, 2): "d'", (0, 1, 3): "D", (0, 0, 6): "e", (1, 1, -5): "X"}


def kinds(X, sm, g=1):
    """{(triplet or not, doublet or not, 6 Y)}: number of multiplets, counted by the states of one colour and one weak weight; the opposite kind has the opposite Y"""
    c = np.round(X @ sm[:2].T).astype(int); w = np.round(X @ sm[2]).astype(int); y = np.round(6 * g * X @ sm[3]).astype(int); out = C()
    for t in ((1, 0), (0, 1), (0, 0)):
        k = (c == t).all(1)
        for d in (0, 1):
            for v, n in C(y[k & (w == d)].tolist()).items(): out[{(1, 0): "3", (0, 1): "3b", (0, 0): "1"}[t], 1 + d, v] += n
    return dict(out)


def unit(place):
    s = Y.Z.string(place); V, _, _, _ = Y.every(s); sm = s.x["sm"]; g = s.x["g"]; sg = 1 if any(tuple(w) == (0, 0, 0, 6) for w in s.x["left"]) else -1
    B = [(Y.L.name(b), b) for b in Y.L.blocks(g)]; print("string", Y.Z.M0, place, "fields", len(s.X), "gauge blocks", [n[0] for n, _ in B])
    G = []
    for n, r in (("colour", sm[0]), ("weak", sm[2])):
        b = next(b for b in B if (abs(b[1] @ r) > 1e-6).any()); G.append((f"{n} in {b[0][0]}", r, b[0][1]))
    G += [(n[0], b[0], n[1]) for n, b in B if not (abs(b @ sm[:3].T) > 1e-6).any()]
    n = [(s.X @ r)**2 / 2 for _, r, _ in G]
    for nm, x, W, M in (("height in D4", V[:, -2], 24, 36), ("height in A2", V[:, -1], 6, 18)):
        print(f"  {nm}: 2 A modulo {M}:", {a[0]: round(float(q @ (x - W / 2)) + a[2] * W) % M for q, a in zip(n, G, strict=True)})
    big = [b for _, b in B if (abs(b @ sm[:3].T) > 1e-6).any()]; r = np.vstack(big); z = sm[:3]; inside = abs(r - r @ np.linalg.pinv(z) @ z).max(1) < 1e-6; lost = r[~inside]
    print("  bosons outside our forces", len(lost), "| swallowed, one opposite pair for each pair of lines:", kinds(lost, sm, sg))
    f = kinds(s.X, sm, sg); print("  massless fields:", {k: f[k] for k in sorted(f, key=str)})
    e = kinds(lost, sm, sg); left = {k: f.get(k, 0) - e.get(k, 0) for k in f}; print("  after the swallowed ones:", {k: v for k, v in left.items() if k[0] != "1" or k[1] == 2 or k[2]})


def seek(place, x=".37", show="6", vector="2", worst="1.3"):
    """rules of order three of seek() of build_light25.py, with the swallowed pairs (2 Q, 1 d) taken out of the class of the broken bosons; D = 0, all seven U(1) broken"""
    s = Y.Z.string(place); V, mod, w, roots = Y.every(s); sm = s.x["sm"]; E = s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)]; z, hid, opp = Y.tables(s); g = s.x["g"]
    lost = g[(abs(g @ sm[:3].T) > 1e-6).any(1)]; own = Y.ours(s); lost = np.array([r for r in lost if not (abs(own - r) < 1e-6).all(1).any()]); lost = lost[[any((abs(b @ sm[:3].T) > 1e-6).any() and (abs(b - r) < 1e-6).all(1).any() for b in Y.L.blocks(g)) for r in lost]]
    # the same whole coordinates as every(): redo with the lost bosons at the end
    keep = np.vstack([s.eight, s.root, own]); X = Y.L.integers(np.vstack([s.X, keep, lost])); n, m = len(s.X), len(keep); nc = X.shape[1]
    V = np.c_[X[:n], V[:, -(len(mod) - mod.count(0)):]]; tail = [q for q in mod if q]; mod = [0] * nc + tail; w = np.r_[np.zeros(nc, int), w[-len(tail):]]; pad = lambda a: np.c_[a, np.zeros((len(a), len(tail)), int)]; roots, A = pad(X[n:n + m]), pad(X[n + m:])
    look = {}; gens = []; wt = lambda v: (tuple(np.round(v @ sm[:3].T).astype(int)), round(float(v @ sm[3]), 3))
    for k, (I, J) in z.items():
        look[k] = [b for a, b in enumerate(A) if wt(lost[a]) == wt(s.X[I[0]])]
        for b in look[k]: gens += [V[i] - b for i in I] + [V[j] + b for j in J]
    print("string", Y.Z.M0, place, "| swallowed pairs by kind:", {Y.name(k): len(v) for k, v in look.items() if v})
    at, o = Y.group(np.vstack([V[E], w, [V[i] + V[j] for I, J in z.values() for i in I for j in J], *([gens] if gens else [])]), mod, roots); assert o[-1] == 3 and o.count(0) == len(o) - 1, o
    r = len(o) - 1; e = at(V[E]); size = lambda M: int((Y.Z.match(Y.Z.csr_matrix(M), "column") >= 0).sum()); test = Y.Flat(s, E); bit = 1 << np.arange(len(E), dtype=np.int64); s.set(E); tab, fam = Y.Z.content(s, 5); e8 = Y.B.content(s, 4)[2]; load = Y.Z.cost(Y.Z.heavy(s)); odd = {k: v for k, v in fam.items() if v}
    par = {(): None, **Y.Z.signs(s, Y.Z.tops(s))[0]}; masks = {k: int(np.isin(E, k) @ bit) if k else (1 << len(E)) - 1 for k in par}
    T = {k: at((V[I][:, None] + V[J][None]).reshape(-1, V.shape[1])).reshape(len(I), len(J), r + 1) for k, (I, J) in z.items()}; pay = {k: np.array([[s.paid(i, j) for j in J] for i in I]) for k, (I, J) in z.items()}
    gone = {k: [(at(V[I] - b), at(V[J] + b)) for b in look[k]] for k, (I, J) in z.items()}
    To = at(V[opp[:, 0]] + V[opp[:, 1]]); num = {v: k for k, v in enumerate(hid)}; ij = np.array([(num[i], num[j]) for i, j in opp]); out, bad, total, lone, empty = {}, 0, 0, set(), set()
    for c in itertools.product(range(3), repeat=r):
        for t in (1, 2):
            c1 = np.array([*c, t]); key = {}; ok = True; total += 1
            for k, M in T.items():
                v = M @ c1 % 3; I, J = np.ones(v.shape[0], bool), np.ones(v.shape[1], bool)
                for a, b in gone[k]:
                    i, j = np.flatnonzero((a @ c1 % 3 == 0) & I), np.flatnonzero((b @ c1 % 3 == 0) & J)
                    if not len(i) or not len(j):
                        ok = False
                        if (a @ c1 % 3).all() or (b @ c1 % 3).all(): empty.add(int((e @ c1 % 3 == 0) @ bit))
                        break
                    I[i[0]] = J[j[0]] = False
                f = .5 if k == ("2", 0.) else 1.; v, q = v[I][:, J], pay[k][I][:, J]; a, b, full = size((v == t) & q), size(((v == t) | (v == 0)) & q), size(q); key[k] = ((b - a) * f, (full - b) * f)
            if not ok: bad += 1; lone.add(int((e @ c1 % 3 == 0) @ bit)); continue
            H = np.zeros((len(hid),) * 2, bool); H[ij[:, 0], ij[:, 1]] = To @ c1 % 3 == t; key["SO(8)"] = (len(hid) - size(H), 0); out.setdefault(tuple(key.items()), []).append(int((e @ c1 % 3 == 0) @ bit))
    vec = int(vector); found, l, wrong, res, low9 = {}, [], 0, C(), []
    none = 0
    for u in {q & m0 for q in lone for m0 in masks.values()}:                # control: a rule under which no field can be swallowed must not have D = 0 with every U(1) broken
        if any(not u & int(b) for b in test.bad) or not test(np.int64(u)): continue
        F = E[(u >> np.arange(len(E))) & 1 == 1]; f = Y.L.flat(s.X[F], s.t); full = f is not None and np.linalg.matrix_rank(s.X[F[f]], tol=1e-6) == r; wrong += full; none += full and u in empty
    for key, v in out.items():
        for k, m0 in masks.items():
            for u in {q & m0 for q in v}:
                if any(not u & int(b) for b in test.bad) or not test(np.int64(u)): continue
                F = E[(u >> np.arange(len(E))) & 1 == 1]; f = Y.L.flat(s.X[F], s.t)
                if f is not None and np.linalg.matrix_rank(s.X[F[f]], tol=1e-6) == r: found.setdefault((key, bool(k)), []).append(tuple(int(i) for i in F[f]))
    base = Y.rest(tab, {k: len(v) for k, v in look.items() if v})
    for k, v in look.items():
        if v: base[k][1] = base[k].get(1, 0) - vec * len(v)                       # above the values: the swallowed pair (+1) and its bosons (-3)
    X0, h, memo = float(x), ("2", 3.), {}
    def rest(light):
        t = {k: dict(v) for k, v in base.items()}
        for k, u in light.items():
            while u > 0:
                q = max(a for a, b in t[k].items() if b > 0 or (a == 1 and b + vec * len(look[k]) > 0)); have = t[k][q] + (vec * len(look[k]) if q == 1 else 0); d = min(u, have); t[k][q] -= d; u -= d
        return t
    K = Y.fields(s); side = {'Q': ('Q', 1), 'd': ('d', 1), 'dbar': ('d', -1), 'Qbar': ('Q', -1)}
    for (key, p), sets in found.items():
        q = dict(key); light = {a: sum(b) for a, b in q.items() if a != "SO(8)" and sum(b)}; rule = light.get(h, 0) >= 1
        if not rule: light[h] = 1
        u = (tuple(sorted(light.items())), q["SO(8)"][0] == 0)
        if u not in memo:
            G = Y.grid(e8 if u[1] else 13., X0, Y.Z.b8(s), load); low = dict(light); low[h] -= 1; a = abs(Y.misses(G, rest(light), odd, X0) - np.outer(G[:, 2], sum((Y.slope(b) * n for b, n in low.items()), np.zeros(3)) * Y.W) / Y.PW.PI2).max(1); i = int(a.argmin()); memo[u] = round(float(a[i]), 2), f"{G[i, 1]:.0e}"
        L = {a: sum(b) for a, b in q.items() if a != "SO(8)"}; D = L.get(h, 0) - 1; diff = 4 + D + 3 * L[("Q", 1.)] - 2 * L[("Q", 1.)] - sum(v for a, v in L.items() if a[0] == "3")
        l.append((*memo[u], "parity" if p else "", "Higgs by the rule" if rule else "Higgs by hand", {a if a == "SO(8)" else Y.name(a): b for a, b in key if any(b)}, "b2 - b3", diff))
        if memo[u][0] > float(worst): continue
        for F in sets:                                                       # masses of quarks and leptons, all powers, the swallowed fields out
            F = list(F); use = sorted({i for v in K.values() for i in v}); extra = []
            for nm in side:
                for i in K[nm]:
                    for a, ro in zip(A, lost, strict=True):
                        for sg in (1, -1):
                            if wt(sg * ro) == wt(s.X[i]): extra.append((nm, i, tuple((sg * a).tolist())))
            at2, o2 = Y.group(np.vstack([V[use], w, V[F], *[V[i] - np.array(b) for _, i, b in extra]]), mod, np.vstack([roots, V[F]])); K2 = {a: list(v) for a, v in K.items()}; fine = True
            for nm in side:
                for b in sorted({b for a, _, b in extra if a == nm}):
                    c = [i for a, i, q in extra if a == nm and q == b and i in K2[nm] and not at2(V[i] - np.array(b)).any()]
                    if c: K2[nm].remove(c[0])
                    else: fine = False
            if not fine: res["swallowed field missing"] += 1; continue
            R = Y.ranks(K2, dict(zip(use, at2(V[use]), strict=True)), at2(w)[0], o2)
            num = lambda q: sum(99 if v == "no" else v for v in q[1]) + 99 * sum(q[0])
            for kind in ("m", "W", "never"):
                q = [R[b] for b in R if b[0] == kind]
                if q: b = min(q, key=num); low9.append((num(b), memo[u][0], kind, "parity" if p else "", l[-1][4], "never (Q, d, L)", b[0], "orders lacked (up, down, lepton)", b[1], F))
    print("  rules", total, "| without the numbers of the swallowed pairs", bad, "(of them with D = 0 and no U(1) left:", wrong, "; a class wholly empty in", none, ") | results", len(out), "| with D = 0 and no U(1) left", len(found), "| b2 - b3 modulo 3, Higgs by the rule:", dict(C(int(v[-1]) % 3 for v in l if "rule" in v[3])), "| most Q at m", max(sum(v[4].get("Q(1/6)", (0,))) for v in l))
    for how in ("Higgs by the rule", "Higgs by hand"):
        for v in sorted((v for v in l if v[3] == how), key=lambda q: q[0])[:int(show)]: print("   ", *v)
    print("  masses, miss below", worst, dict(res), "| sets", len({tuple(v[-1]) for v in low9}))
    for kind in ("m", "W"):
        for v in sorted((v for v in low9 if v[2] == kind), key=lambda q: q[:2])[:int(show)]: print("    Higgs pair", kind, *v)


def one():
    """least miss of the forces (one loop, forces() of build_rule3.py) with at most one Q at m, for each b2 - b3"""
    import build_rule3 as R
    U = [(d, u, q, e, D) for d in range(9) for u in range(3) for q in range(2) for e in range(3) for D in range(7)]; S = np.array([sum(n * R.SLOPE[k] for n, k in zip(v, ("d", "u", "Q", "e", "D"), strict=True)) for v in U]); key, inv = np.unique(np.round(S, 3), axis=0, return_inverse=True); inv = inv.ravel(); print("contents", len(U))
    for nm, e in (("no eights", (0, 0, 1)), ("eights with hypercharge", (4.8, 19, 1)), ("the same, SU(4) above 0.2 M", (4.8, 19, .2))):
        for heavy in ((0, 0), (8, 10), (16, 20)):
            r = R.forces(key, e, heavy); best = {}
            for i, v in enumerate(U):
                k = v[2], 4 + v[4] + v[2] - v[0] - v[1]
                if k[1] in (2, 3, 5) and r[inv[i]][0] < best.get(k, (99,))[0]: best[k] = round(r[inv[i]][0], 2), {a: b for a, b in zip("duQeD", v, strict=True) if b}
            print(f"  {nm}, heavy pairs {heavy}: (Q, b2 - b3): least miss", {k: best[k] for k in sorted(best)})


def every(path):
    """for a list of places of build_six2.py lines: visible block, massless Q and Qbar, swallowed, free"""
    import pickle
    L, n = Y.L, C(); O = L.classes()
    for o in pickle.load(open(path, "rb")):
        why, x = L.look(o, O); sm, g = x["sm"], x["g"]; b = [b for b in L.blocks(g) if (abs(b @ sm[:3].T) > 1e-6).any()]; r = np.vstack(b); own = abs(r - r @ np.linalg.pinv(sm[:3]) @ sm[:3]).max(1) < 1e-6
        q = lambda X, s: int(((np.round(s * X @ sm[:2].T) == (1, 0)).all(1) & (np.round(s * X @ sm[2]) == 1)).sum())    # noqa: B023
        a = sorted((q(x["X"], 1), q(x["X"], -1))); l = q(r[~own], 1); n[why, "+".join(L.name(v)[0] for v in b), "Q, Qbar", (a[1], a[0]), "swallowed", l, "free", (a[1] - l, a[0] - l)] += 1
    print("string", Y.Z.M0, dict(n))


if __name__ == "__main__": {"every": every, "unit": unit, "seek": seek, "one": one}[sys.argv[1]](*sys.argv[2:])
