# ruff: noqa: E501, E741, E731
r"""CORE-31: gravity, forces and matter from one structure  (report core-source.md, R11300 to R11319)

String: exp(2 pi i Y) in both E8, right turn (1,1,2)/6 on E6, 692 fields.  Everything is written as a lattice with shifts (engine of core_check.py).

  parent    every massless state of the parent string with its left and right phase: what survives and what it is in 4D
  fields    the 692 fields by class; the floor of each class and the broken currents that lead from it to each field
  same      the three writings (1,1,2)/6, (1,2,3)/6, (1,4,5)/12 and the exchanges of factors: isometries of the whole lattice of states, checked on generators
  pieces    for each field: in which parents it is an untwisted piece of the force; the same for each three-field term
  quarks    a reading with six families: class and parent of Q, u, d, L, e and the Higgs, and of the terms Q u H
  second    the second step in the same words: SO(16) x SO(16) out of E8 x E8 and out of SO(32)
  weyl      the turn (1,1,2)/6 is one conjugacy class of the Weyl group of E6 (used for the supercurrent)
  others    the three charges of any three-field term, here and in M30

Double precision; phases and norms are multiples of 1/72, tested to 1e-6.  No search.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_source.py parent | ... | all
"""
import functools
import itertools
import sys
from collections import Counter

import numpy as np
from core_check import (
    CHAIN,
    E6V,
    E8N,
    E8V,
    S6,
    S8,
    V8,
    e6_star_shell,
    shell,
    spinors,
    turn_shift,
)

EPS = 1e-6
ROOT = E8V[abs(E8N - 2) < 1e-9]
FLOW = np.array([-.5, .5, .5, .5])
TURNS = {(1, 1, 2): 6, (1, 2, 3): 6, (1, 4, 5): 12}
whole = lambda x: abs(x - np.round(x)) < EPS
key = lambda x: tuple((np.round(72 * np.asarray(x)) + 0.).astype(int).tolist())
A5, A2, A1 = CHAIN, S8[[0, 2]], S8[[1]]                                  # SU(6), SU(3), SU(2) of one block


# ---------------------------------------------------------------- the string
class Writing:
    def __init__(self, turn):
        self.turn, self.N = turn, TURNS[turn]
        self.u = turn_shift(turn, self.N)[0][0][0]
        self.v = np.array([0, turn[0], turn[1], -turn[2]]) / self.N
        self.V = np.r_[V8, V8, np.zeros(8)]
        self.G2 = self.V @ self.V - self.u @ self.u - self.v @ self.v
        assert whole(self.N * self.G2 / 2)

    def fields(self):
        """left-handed fields: (class, p, y, h), h = r - FLOW the spin charges of the scalar partner, sum of h = -1"""
        out = []
        for k in range(self.N):
            y, yn, yc = e6_star_shell(k * self.u, 1.)
            A = shell(E8V, k * V8)
            C = e6_star_shell(np.zeros(8), 2.)
            na = np.round(A[1], 6)
            for r in spinors(k * self.v):
                for j in np.flatnonzero(abs(yn + r @ r - 1) < EPS):
                    if r[0] > 0 or (abs(y[j]).max() < EPS and abs(r[1:] - r[1]).max() < EPS):
                        continue
                    for z, zn in zip(C[0][C[2] == yc[j]], C[1][C[2] == yc[j]], strict=True):
                        m, n = np.nonzero(abs(na[:, None] + na[None] + zn - 2) < 1e-5)
                        q = A[0][m] @ V8 + A[0][n] @ V8 - y[j] @ self.u - r @ self.v - k * self.G2 / 2
                        for t in np.flatnonzero(whole(q)):
                            out.append((k, np.r_[A[0][m[t]], A[0][n[t]], z], y[j], (r - FLOW)[1:]))
        return out

    # the lattice of all states with whole spin: x = (p | y, r), E8 + E8 + (E6* + E6*, same class) + Z^4 + k G, phase G.x - k G^2/2 whole
    def dot(self, a, b):
        return a[:24] @ b[:24] - a[24:] @ b[24:]

    def generators(self):
        G = np.r_[self.V, self.u, self.v]
        B = [np.r_[np.zeros(8 * b), s, np.zeros(28 - 8 * b)] for b in (0, 1) for s in S8]
        B += [np.r_[np.zeros(16), s, np.zeros(12)] for s in S6] + [np.r_[np.zeros(24), s, np.zeros(4)] for s in S6] + [np.r_[np.zeros(32), e] for e in np.eye(4)]
        w = next(x for x in E6V if abs(x @ x - 4 / 3) < 1e-6)
        B.append(np.r_[np.zeros(16), w, w, np.zeros(4)])
        f = [int(round(self.N * self.dot(G, b))) for b in B]
        assert all(abs(self.N * self.dot(G, b) - x) < EPS for b, x in zip(B, f, strict=True))
        for i, j, a, b in itertools.product(range(len(B)), range(len(B)), range(-3, 4), range(-3, 4)):
            if (a * f[i] + b * f[j]) % self.N == 1:
                c = a * B[i] + b * B[j]
                break
        fc = int(round(self.N * self.dot(G, c)))
        assert fc % self.N == 1
        s = int(round(-self.N * self.G2 / 2))                              # G.(s c + G) - G^2/2 = s/N + G^2/2
        out = [b - (x * pow(fc, -1, self.N)) * c for b, x in zip(B, f, strict=True)] + [self.N * c, s * c + G]
        assert all(self.has(x) for x in out)
        return out

    def has(self, x):
        for k in range(self.N):
            z = x - k * np.r_[self.V, self.u, self.v]
            c = [S6 @ z[16:24], S6 @ z[24:32]]
            if (all(whole(t).all() for t in (S8 @ z[:8], S8 @ z[8:16], z[32:], *c)) and whole(np.linalg.solve(S6 @ S6.T, c[0] - c[1])).all()
                    and whole(self.dot(np.r_[self.V, self.u, self.v], x) - k * self.G2 / 2)):
                return True
        return False


@functools.lru_cache(None)
def writing(t):
    W = Writing(t)
    return W, W.fields()


def label(p):
    """class under SU(6), SU(3), SU(2) of each block, by norms: names of the representations up to orientation"""
    out = []
    for b in (0, 1):
        for S in (A5, A2, A1):
            q = np.linalg.pinv(S) @ S @ p[8 * b:8 * b + 8]
            c = np.linalg.solve(S @ S.T, S @ q)                            # coordinates in simple roots, the class is modulo 1
            n = len(S) + 1
            j = int(round(n * c[0])) % n
            out.append({6: ("1", "6", "15", "20", "15b", "6b"), 3: ("1", "3", "3b"), 2: ("1", "2")}[n][j if n != 6 else j])
    return f"({','.join(out[:3])}; {','.join(out[3:])})"


# ---------------------------------------------------------------- 1. parent
def parent():
    ph = Counter((np.round(6 * ROOT @ V8).astype(int) % 6).tolist())
    left = {"space (2)": Counter({0: 2}), "torus and E6 (6 + 72)": Counter({0: 78}), "E8 x E8 (16 + 480)": Counter({k: 2 * n + 16 * (k == 0) for k, n in ph.items()})}
    right = {"still plane": Counter({0: 2}), "turned planes": Counter({1: 2, 2: 1, 4: 1, 5: 2})}
    print("   left states by phase in sixths:", {a: dict(sorted(c.items())) for a, c in left.items()})
    print("   right bosons by phase:", {a: dict(c) for a, c in right.items()}, "; the right fermions have the same phases (3 planes and the still charge)")
    tot = 0
    for (a, l), (b, r) in itertools.product(left.items(), right.items()):
        n, m = sum(l.values()) * sum(r.values()), sum(l[k] * r[-k % 6] for k in l)
        tot += m
        print(f"      {a:22s} x {b:14s}: {n:5d} bosonic states, {m:4d} survive")
    l3 = sum(c[3] for c in left.values())
    print(f"   bosonic states 576 x 8 = {576 * 8}, survive {tot}; left phase 3 has no right partner: {l3} directions of the force give nothing in the class of no turn")


# ---------------------------------------------------------------- 2. fields
def fields():
    for t in ((1, 1, 2), (1, 2, 3)):
        print("  writing", t, "/ 6")
        costs(t)


def costs(t):
    W, F = writing(t)
    r = np.vstack([np.c_[ROOT, 0 * ROOT], np.c_[0 * ROOT, ROOT]])
    f = np.round(6 * r @ W.V[:16]).astype(int) % 6
    tot = Counter(key(p) for _, p, _, _ in F)
    net = {k: max(0, n - tot[tuple(-x for x in k)]) for k, n in tot.items()}
    print("  ", len(F), "fields, net", sum(net.values()), "; by class", dict(sorted(Counter(a for a, *_ in F).items())))
    print("   largest E6 charge of a field:", max(abs(p[16:]).max() for _, p, _, _ in F))
    for k in sorted({a for a, *_ in F}):
        P = np.array([p for a, p, _, _ in F if a == k])
        kk = k if k < 4 else k - 6
        A, n = shell(E8V, kk * V8)
        low = 2 * n.min()
        Z = A[n < n.min() + EPS]
        floor = {key(np.r_[a, b]) for a in Z for b in Z}
        how, steps = Counter(), Counter()
        for p in P:
            got = {int(f[i]) for i, x in enumerate(r) if key(p[:16] - x) in floor}
            how[tuple(sorted(got))] += 1
            steps[sum(key(p[:16] - x) in floor for x in r)] += 1
        a = Counter(label(p) for p in P)
        print(f"   class {k}: floor {low / 2 - 1:+.4f} with {len(floor)} states; fields {len(P)}; phases (sixths) of the single broken currents that reach them from the floor: {dict(how)}; number of such currents {dict(steps)}")
        print("      ", dict(sorted(a.items())))


# ---------------------------------------------------------------- 3. the same string in several writings
def left_maps():
    """linear maps of the 16 charges that permute the factors SU(6), SU(3), SU(2) of the two blocks, with or without conjugation"""
    emb = lambda S, b: np.c_[S, 0 * S] if b == 0 else np.c_[0 * S, S]
    pro = [[emb(S, b) for b in (0, 1)] for S in (A5, A2, A1)]
    for perm in itertools.product((0, 1), repeat=3):
        for s in itertools.product((1, -1), repeat=4):
            M = np.zeros((16, 16))
            sg = [s[:2], s[2:], (1, 1)]
            for i, two in enumerate(pro):
                for b in (0, 1):
                    M += sg[i][b] * (two[b ^ perm[i]].T @ np.linalg.pinv(two[b]).T)           # simple roots of factor b go to those of b or of the other
            yield perm, s, M


def neutral(W, norm=3):
    """states (0 | y; 0, h) without left charge, spin charge h1 + h2 + h3 = 1 and this norm on the right: what a supercurrent is made of"""
    out = []
    for k in range(W.N):
        if whole(k * S8 @ V8).all():
            y, yn, yc = e6_star_shell(k * W.u, float(norm))
            for n in itertools.product(range(-4, 5), repeat=3):
                h = np.array(n) + k * W.v[1:]
                if abs(h.sum() - 1) < EPS and h @ h < norm + EPS:
                    out += [np.r_[y[i], h] for i in np.flatnonzero((yc == 0) & (abs(yn + h @ h - norm) < EPS)) if W.has(np.r_[np.zeros(24), y[i], 0, h])]
    return out


def right_map(W, src, dst, L):
    """orthogonal maps O of the nine right charges (y, h) with (L p; O (y, h)) in dst for every field of src, h1 + h2 + h3 kept"""
    at = {}
    for _, p, y, h in dst:
        at.setdefault(key(p[:16]), []).append(np.r_[y, h])
    S = [(key(L @ p[:16]), np.r_[y, h]) for _, p, y, h in src]
    j = np.r_[np.zeros(8), 1, 1, 1]
    basis, img = [j], [[j]]
    extra = neutral(writing((1, 1, 2))[0])
    for x, c in [(x, at[k]) for k, x in S] + [(x, extra) for x in neutral(W)]:
        if np.linalg.matrix_rank(np.array([*basis, x]), tol=1e-3) > len(basis):
            basis.append(x)
            img.append(c)
    assert len(basis) == 9
    B = np.array(basis)
    g = B @ B.T
    full = {(k, key(x)) for k, xs in at.items() for x in xs}

    def rec(i, got):
        if i == 9:
            O = np.linalg.solve(g, B).T @ np.array(got)                    # row vectors: x -> x O
            if all((k, key(x @ O)) in full for k, x in S):
                yield O
            return
        for c in img[i]:
            if all(abs(c @ got[t] - g[i, t]) < EPS for t in range(i)) and abs(c @ c - g[i, i]) < EPS:
                yield from rec(i + 1, [*got, c])
    yield from rec(1, [j])


@functools.lru_cache(None)
def maps(tell=False):
    """[(turn, perm, signs, L, O, sign on the left E6)]: isometries of the full lattices of states onto that of (1,1,2)/6"""
    W1, F1 = writing((1, 1, 2))
    goal, out = Counter(key(p[:16]) for _, p, _, _ in F1), []
    for t in TURNS:
        W, F = writing(t)
        gen = W.generators()
        for perm, s, L in left_maps():
            if Counter(key(L @ p[:16]) for _, p, _, _ in F) != goal:
                continue
            ok, tried = 0, 0
            for O in right_map(W, F, F1, L):
                if ok:
                    break
                tried += 1
                for e in (1, -1):
                    img = [np.r_[L @ x[:16], e * x[16:24], np.r_[x[24:32], x[33:]] @ O[:, :8], x[32], np.r_[x[24:32], x[33:]] @ O[:, 8:]] for x in gen]
                    if all(W1.has(x) for x in img) and not ok:
                        ok += 1
                        out.append((t, perm, s, L, O, e))
            if tell:
                print("     ", t, "factors exchanged (SU6, SU3, SU2)", perm, "signs (SU6, SU6, SU3, SU3)", s, "| 692 left charges agree; right maps tried", tried, "; whole lattice of states onto that of (1,1,2)/6:", bool(ok), flush=True)
    return out


def same():
    for t in TURNS:
        W, F = writing(t)
        g = np.array(W.generators())
        q = np.c_[g[:, :24], -g[:, 24:]] @ g.T
        assert abs(q - np.round(q)).max() < 1e-5
        print("  ", t, "/", W.N, "fields", len(F), "class 0:", sum(a == 0 for a, *_ in F), "; states a supercurrent can use (no left charge, norm 3, spin charge 1):", len(neutral(W)), "of the form (root of E6, one h):", sum(abs(abs(x[8:]).sum() - 1) < EPS and abs(x[8:]).max() > 1 - EPS for x in neutral(W)))
    maps(True)


# ---------------------------------------------------------------- 4. pieces of a force
def cubics(F):
    at = {}
    for i, (_, p, y, h) in enumerate(F):
        at.setdefault(key(np.r_[p, y, h]), []).append(i)
    X = np.array([np.r_[p, y, h] for _, p, y, h in F])
    goal, out = np.r_[np.zeros(32), -1, -1, -1], []
    for i in range(len(X)):
        for j in np.flatnonzero(abs(X[i:, :24] @ X[i, :24] + 1) < EPS) + i:
            out += [(i, int(j), l) for l in at.get(key(goal - X[i] - X[j]), []) if l >= j]
    return out


@functools.lru_cache(None)
def parents():
    """{name: set of the fields of (1,1,2)/6 that are untwisted in that writing}"""
    _, F1 = writing((1, 1, 2))
    at = {key(np.r_[p[:16], y, h]): i for i, (_, p, y, h) in enumerate(F1)}
    out = {}
    for t, _, _, L, O, _ in maps():
        s = frozenset(at[key(np.r_[L @ p[:16], np.r_[y, h] @ O])] for a, p, y, h in writing(t)[1] if a == 0)
        out.setdefault(s, set()).add(t)
    return out


def pieces():
    W, F = writing((1, 1, 2))
    P = np.array([p for _, p, _, _ in F])
    print("   norms of the 692 left charges:", dict(Counter(np.round((P * P).sum(1), 5).tolist())), "; products not whole between fields:", int((~whole(P @ P.T)).sum() / 2), "pairs, so no single parent holds all as untwisted")
    # all E8 x E8 lattices that contain the forces
    X, lat = ROOT, {}
    base = np.vstack([np.c_[X, 0 * X], np.c_[0 * X, X]])
    for _, _, L in left_maps():
        R = base @ L.T
        lat.setdefault(frozenset(map(key, R)), len(lat))
    cnt = sorted((sum(key(p[:16]) in R for p in P) for R in lat), reverse=True)
    tot = Counter(sum(key(p[:16]) in R for R in lat) for p in P)
    print("   E8 x E8 lattices with the same forces inside:", len(lat), "; fields whose charge is a root of each:", cnt, "; number of these lattices that hold a given field:", dict(tot))
    par = parents()
    cu = cubics(F)
    print("   three-field terms:", len(cu), dict(Counter("".join(str(F[i][0]) for i in t) for t in cu)))
    once, used = Counter(), Counter()
    for s, t in par.items():
        c = Counter(F[i][0] for i in s)
        k = [x for x in cu if all(i in s for i in x)]
        print("   parent seen from", sorted(t), ": untwisted fields", len(s), "by class of (1,1,2)/6", dict(sorted(c.items())), "; terms among them", len(k), dict(Counter("".join(str(F[i][0]) for i in x) for x in k)))
        once.update(s)
        used.update(k)
    print("   distinct parents", len(par), "; fields that are untwisted in some parent:", len(once), "of", len(F), "; terms whose three fields are untwisted in one same parent:", len(used), "of", len(cu))
    g = P[[t[0] for t in cu]]
    print("   products of the left charges inside a term:", dict(Counter(np.round((g * P[[t[1] for t in cu]]).sum(1), 4).tolist())))


# ---------------------------------------------------------------- 5. quarks
def reading():
    """the reading with six net families and fewest fields, whole charges, one copy of each force: (W, colour 1, colour 2, weak, Y) and its content"""
    from core_check import content, string, survey
    st = string((1, 1, 2), 6, writing((1, 1, 2))[0].u)
    _, _, sample = survey(st, None, ((1, 1),))
    best = [(sum(v[0] + v[1] for f, v in c.items() if f not in ("Q", "other")), str(c), d) for _, d in sample[1, 1, "17/3", 6] for c in [content(st, d, 1, 1)]]
    n, c, d = min(best, key=lambda x: x[:2])
    return d, c


def quarks():
    d, c = reading()
    _, t1, t2, b, Y = d
    _, F = writing((1, 1, 2))
    P = np.array([p for _, p, _, _ in F])
    col, wk, y6 = np.round(np.stack([P @ t1, P @ t2], 1)).astype(int), np.round(P @ b).astype(int), np.round(6 * P @ Y).astype(int)
    c3 = {(0, 1): "3", (1, -1): "3", (-1, 0): "3", (1, 0): "3b", (-1, 1): "3b", (0, -1): "3b", (0, 0): "1"}
    kind = [(c3[tuple(x.tolist())], 2 if abs(w) else 1, int(y)) for x, w, y in zip(col, wk, y6, strict=True)]
    size = lambda r: (1 if r[0] == "1" else 3) * r[1]
    sg = 1 if sum(k == ("3", 2, 1) for k in kind) > sum(k == ("3b", 2, -1) for k in kind) else -1
    bar = {"3": "3b", "3b": "3", "1": "1"}
    if sg < 0:
        kind = [(bar[a], w, -y) for a, w, y in kind]
    names = {("3", 2, 1): "Q", ("3b", 1, -4): "u", ("3b", 1, 2): "d", ("1", 2, -3): "L or Hd", ("1", 1, 6): "e", ("3b", 2, -1): "anti Q", ("3", 1, 4): "anti u", ("3", 1, -2): "anti d", ("1", 2, 3): "Hu", ("1", 1, -6): "anti e", ("1", 1, 0): "neutral"}
    print("   content by the stored program (fields, mirrors; Q by class):", c, "; k_Y =", round(2 * float(Y @ Y), 4))
    par = sorted(((s, t) for s, t in parents().items() if len(s) > 100), key=lambda x: min(F[i][0] for i in x[0]) * 10 + len({F[i][0] for i in x[0]}))
    own = [s for s, _ in par]
    tab = {}
    for i, k in enumerate(kind):
        tab.setdefault(names.get(k, str(k)), Counter())[F[i][0], "".join("ABCD"[j] for j, s in enumerate(own) if i in s)] += 1 / size(k)
    print("   parents A, B, C, D: classes of (1,1,2)/6 in each:", [sorted({F[i][0] for i in s}) for s in own])
    for n, x in tab.items():
        print(f"      {n:9s} (class, parents where it is a piece of the force): number", {k: round(v, 3) for k, v in sorted(x.items())})
    cu = cubics(F)
    out = {}
    for t in cu:
        n = tuple(sorted(names.get(kind[i], str(kind[i])) for i in t))
        if n in (("Hu", "Q", "u"), ("L or Hd", "Q", "d"), ("L or Hd", "L or Hd", "e")):
            q = "".join("ABCD"[j] for j, s in enumerate(own) if all(i in s for i in t))
            out.setdefault(n, Counter())["".join(str(F[i][0]) for i in t), q] += 1
            if "Q" in n:
                out.setdefault((*n, "distinct Q"), {}).setdefault(q, set()).add(next((key(F[i][1]), key(np.r_[F[i][2], F[i][3]])) for i in t if names.get(kind[i]) == "Q"))
    for n, x in sorted(out.items(), key=str):
        if len(n) == 4:
            print("      quark doublets with a term", n[:3], {q: round(len(v) / 6, 3) for q, v in x.items()})
        else:
            print("      terms", n, "(classes, parent): components", dict(x))
    alls = set().union(*(v for n, x in out.items() if len(n) == 4 for v in x.values()))
    print("   quark doublets with some first-order mass term:", round(len(alls) / 6, 3), "of", sum(k == ("3", 2, 1) for k in kind) / 6)
    f = np.vstack([np.c_[ROOT, 0 * ROOT], np.c_[0 * ROOT, ROOT]])
    print("   colour and weak roots lie in one block each:", [bool(abs(x[:8]).max() < EPS or abs(x[8:16]).max() < EPS) for x in (t1, t2, b)], "; charged forces of the parent that stay:", int(whole(f @ writing((1, 1, 2))[0].V[:16]).sum()) + 72)


# ---------------------------------------------------------------- 6. the second step in the same words
def second():
    e = np.eye(16)
    d8 = [a * e[i] + b * e[j] for i, j in itertools.combinations(range(16), 2) for a in (1, -1) for b in (1, -1)]
    adj = [x for x in d8 if (abs(x[:8]) > 0).sum() in (0, 2)]
    vec = [x for x in d8 if (abs(x[:8]) > 0).sum() == 1]
    spi = [np.r_[s, np.zeros(8)] for s in itertools.product((.5, -.5), repeat=8) if s.count(-.5) % 2 == 0]
    spi += [np.r_[np.zeros(8), x[:8]] for x in spi]
    for name, broken, other in (("E8 x E8", spi, vec), ("SO(32)", vec, spi)):
        R = np.array(adj + broken)
        k = {tuple(x) for x in R}
        ok = {int(round(x)) for x in (R @ R.T).ravel()} == {-2, -1, 0, 1, 2}
        refl = all(tuple(y - (y @ x) * x) in k for x in R[::37] for y in R)
        print(f"   parent {name}: charged forces {len(R)}, a root system: {ok and refl}; kept 224 + 16 = SO(16) x SO(16) force; broken pieces {len(broken)} = matter without turn; the other {len(other)} are born in the turned class; matter in all {len(broken) + len(other)}")
    print("   products between the two kinds of matter:", sorted({float(x @ y) for x in spi for y in vec}), "(not whole: no single parent has both)")


# ---------------------------------------------------------------- 7. conjugacy used in the supercurrent argument
def weyl():
    S, C = S6, S6 @ S6.T
    gen = [np.round(np.eye(6) - np.outer(C[:, i], np.eye(6)[i])).astype(int) for i in range(6)]
    seen = {np.eye(6, dtype=int).tobytes()}
    new = [np.eye(6, dtype=int)]
    while new:
        nxt = []
        for m in new:
            for g in gen:
                x = m @ g
                if x.tobytes() not in seen:
                    seen.add(x.tobytes())
                    nxt.append(x)
        new = nxt
    M = np.array([np.frombuffer(b, dtype=int).reshape(6, 6) for b in seen])
    tr = np.stack([np.trace(np.linalg.matrix_power(M, k), axis1=1, axis2=2) for k in range(1, 7)], 1)
    want = [sum(2 * round(6 * np.cos(np.pi * k * t / 3)) / 6 for t in (1, 1, 2)) for k in range(1, 7)]
    hit = M[(abs(tr - np.array(want)) < 1e-6).all(1)]
    x = hit[0]
    inv = np.round(np.linalg.inv(M)).astype(int)
    cl = {(m @ x @ n).tobytes() for m, n in zip(M, inv, strict=True)}
    print("   Weyl group of E6:", len(M), "; elements with the angles (1,1,2)/6:", len(hit), "; conjugates of one of them:", len(cl))
    assert len(S) == 6 and len(cl) == len(hit)


def others():
    print("   general rule for a term of three fields, right charges x = (y, h), x^2 = 1, h1 + h2 + h3 = -1 each, sum fixed: the three x are orthonormal")
    for t in TURNS:
        _, F = writing(t)
        X = np.array([np.r_[y, h] for _, _, y, h in F])
        print("     ", t, "largest |x_i.x_j| in the terms:", round(max(float(abs(X[i] @ X[j])) for a in cubics(F) for i, j in itertools.combinations(a, 2)), 9))
    from sixth_susy_engine import chirals, left
    from sixth_susy_engine import cubics as cub
    ch = chirals(left("E6E6E6A2A2"), (0, 23, 37, 3, 15))
    cu = cub(ch)
    print("   M30:", len(ch), "fields; left norms", dict(Counter(round(float(c[1] @ c[1]), 4) for c in ch)), "; terms", len(cu), "; products inside a term: left", dict(Counter(round(float(ch[i][1] @ ch[j][1]), 4) for t in cu for i, j in itertools.combinations(t, 2))),
          "right", dict(Counter(round(abs(float(ch[i][2] @ ch[j][2] + ch[i][3] @ ch[j][3])), 4) for t in cu for i, j in itertools.combinations(t, 2))))


if __name__ == "__main__":
    ARGS = sys.argv[1:]
    for name in ("parent", "fields", "same", "pieces", "quarks", "second", "weyl", "others") if ARGS in ([], ["all"]) else ARGS:
        print(f"== {name}", flush=True)
        globals()[name]()
