# ruff: noqa: E501, E731, E741, N803, N806
"""build-oneturn: strings with ONE generator h of order six, turn (7,1,2)/6 on the right and shift V on the left of E8 + E8 + E6 (report build-oneturn.md)

Sector a = 0..5: p in I* + aV; right states of build_ten.rights in the sector (a, a mod 2) of (turn, (-1)^F); one phase, whole: p.V + g + h - a V^2/2.
count SECONDS FIRST : all V of order six by Kac labels; the conditions one after another
"""
import collections
import itertools
import pickle
import sys
import time

import build_noexo as N
import build_nolock as B
import numpy as np
from build_nolock import C, whole
from nosusy_z3_class import algebra

E, L, OFF, RT, R, TYPES = N.E, B.L, B.OFF, B.RT, B.B.R, B.TYPES
BLOCK, SIG = {}, {}
ROOT = [R[np.abs(np.delete(R, slice(OFF[i], OFF[i + 1]), 1)).max(1) < 1e-6] for i in range(3)]
RIGHT = {a: C((x[0], x[1], round((x[2] + x[3]) % 1, 5) % 1, x[4]) for x in RT[0][a, a % 2]) for a in range(6)}
TACH = {a: {(x[0], round((x[1] + x[2]) % 1, 5) % 1, x[3]) for x in RT[1].get((a, a % 2), ())} for a in range(6)}


def other(name):
    """change of left lattice, "E6E6E6A2A2" = N(E6^4) minus A2"""
    global L, OFF, R, TYPES, ROOT
    L = E.Left(name)
    TYPES, OFF = L.types, L.off
    r = []
    for i, ty in enumerate(TYPES):
        x = E.comp(ty)[0]
        r.append(np.pad(x, ((0, 0), (OFF[i], OFF[-1] - OFF[i + 1]))))
    ROOT, R = r, np.vstack(r)
    BLOCK.clear()


def where(r):
    on = [np.abs(r[:, OFF[i]:OFF[i + 1]]).max() > 1e-6 for i in range(len(TYPES))]
    return on.index(True) + 1 if sum(on) == 1 else 0


class Turn:
    """the string of V = three labels"""
    def __init__(self, lab=None, vb=None):
        self.lab = lab if vb is None else [tuple(np.round(216 * x).astype(int).tolist()) for x in vb]
        self.vb = [E.comp(t)[4][i][1] for t, i in zip(TYPES, lab, strict=True)] if vb is None else vb
        self.v = np.concatenate(self.vb)
        self.V2 = self.v @ self.v
        g = whole(R @ self.v)
        self.roots = R[g]
        self.G = [(n, x, where(x)) for n, x in algebra(R[g])]

    def left(self, a, top):
        """{class: vectors of norm top in I* + aV}"""
        out = {}
        for w, j in L.star:
            A, n = np.zeros((1, 0)), np.zeros(1)
            bl = []
            for i, (t, g) in enumerate(zip(TYPES, w, strict=True)):
                k = t, g, self.lab[i], a
                if k not in BLOCK:
                    x = B.short(t, g, a * self.vb[i])
                    BLOCK[k] = x, (x * x).sum(1)
                bl.append(BLOCK[k])
            if any(not len(m) for _, m in bl):
                continue
            rest = np.cumsum([0] + [m.min() for _, m in bl[::-1]])[::-1][1:]
            if rest[0] + bl[0][1].min() > top + 1e-5:
                continue
            for (x, m), q in zip(bl, rest, strict=True):
                I, J = np.nonzero(n[:, None] + m[None] < top - q + 1e-5)
                A, n = np.c_[A[I], x[J]], n[I] + m[J]
            A = A[np.abs(n - top) < 1e-5]
            if len(A):
                out.setdefault(j, []).append(A)
        return {j: np.vstack(x) for j, x in out.items()}

    def ok(self, a, X, g):
        return whole(X @ self.v + g - a * self.V2 / 2)

    def tachyon(self):
        for a in range(6):
            aa, memo = a if a < 4 else a - 6, {}
            for cl, g, top in TACH[a]:
                if top not in memo:
                    memo[top] = self.left(aa, top)
                X = memo[top].get(cl)
                if X is not None and self.ok(aa, X, g).any():
                    return a
        return None

    def gravitini(self):
        n = 0
        for a in range(6):
            aa = a if a < 4 else a - 6
            X = self.left(aa, 0.).get(0)
            if X is not None:
                n += sum(m * int(self.ok(aa, X, x[2]).sum()) for x, m in RIGHT[a].items() if x[0] == "f" and x[1] == 0)
        return n

    def fermions(self, sectors=range(6)):
        """left vectors of the left-handed fermions with their sector"""
        P, S = [], []
        for a in sectors:
            aa = a if a < 4 else a - 6
            X = self.left(aa, 2.)
            for (kind, cl, g, _), m in RIGHT[a].items():
                if kind == "f" and cl in X:
                    x = X[cl][self.ok(aa, X[cl], g)]
                    P += [x] * m
                    S += [a] * (len(x) * m)
        return (-np.vstack(P) if P else np.zeros((0, 33))), np.array(S)

    def places(self):
        """(a, b, x, c): colour and weak force in two whole factors of one block at level one, x the lost root that joins them, one of each kind (k = 6 V.x up to sign, products with the kept forces)"""
        out = {}
        for i in range(len(TYPES)):
            lost = ROOT[i][~whole(ROOT[i] @ self.v)]
            for (n1, r1, w1), (n2, r2, w2) in itertools.permutations(self.G, 2):
                if w1 != i + 1 or w2 != i + 1:
                    continue
                pr = next(((p, q) for p in r1[:1] for q in r1 if abs(p @ q + 1) < 1e-6), None)
                if pr is None:
                    continue
                (a, b), c = pr, r2[0]
                for x in lost[(np.abs(lost @ a) < 1e-6) & (np.abs(lost @ b + 1) < 1e-6) & (np.abs(lost @ c + 1) < 1e-6)]:
                    k = round(float(6 * x @ self.v)) % 6
                    out.setdefault((i, n1, n2, tuple(np.round(a, 3)), tuple(np.round(c, 3)), k, tuple(np.round(self.Z @ x, 3))), np.array([a, b, x, c]))
        return out

    def centre(self):
        """directions left free by the kept forces (to tell places apart)"""
        S = np.vstack([r for _, r, _ in self.G]) if self.G else np.zeros((1, 33))
        u, s, vt = np.linalg.svd(S)
        self.Z = vt[(s > 1e-6).sum():]
        return self

    def lock(self, x):
        """forces of the other blocks (sets of simple factors) with a lost root y in their span and V.(x + y) whole"""
        i = next(q for q in range(len(TYPES)) if np.abs(x[OFF[q]:OFF[q + 1]]).max() > 1e-6)
        out = set()
        for q in range(len(TYPES)):
            if q == i:
                continue
            F = [(n, r) for n, r, w in self.G if w == q + 1]
            Y = ROOT[q][whole((ROOT[q] + x) @ self.v)]
            for m in range(1, len(F) + 1):
                for s in itertools.combinations(F, m):
                    r = np.vstack([z[1] for z in s])
                    if len(Y) and (np.abs(Y - Y @ np.linalg.pinv(r) @ r).max(1) < 1e-6).any():
                        out.add((q + 1, "+".join(sorted(z[0] for z in s))))
                if out:
                    break
        return sorted(out)


def labels():
    """every V of order six up to the Weyl groups and the exchange of the two E8, with 6V in the lattice and V^2 in thirds"""
    lab = [E.comp(t)[4] for t in B.TYPES]
    n, out = C(), []
    for i, j, k in itertools.product(*(range(len(x)) for x in lab)):
        n["all"] += 1
        if i > j or lab[2][k][2] != 0:
            continue
        n["6V in the lattice, one of each exchange"] += 1
        if whole(3 * sum(lab[m][z][1] @ lab[m][z][1] for m, z in enumerate((i, j, k)))):
            out.append((i, j, k))
    n["close"] = len(out)
    return out, n


def nets(P, S):
    l = np.round(36 * P @ S.T).astype(int)
    return tuple(int((l == 36 * k).all(1).sum() - (l == -36 * k).all(1).sum()) for k in B.KIND.values())


def count(seconds, first="0"):
    V, n0 = labels()
    print("labels", dict(n0), flush=True)
    t0, n, by, good = time.time(), C(), C(), []
    for q in range(int(first), len(V)):
        if time.time() - t0 > float(seconds):
            print("CLOCK at", q)
            break
        s = Turn(V[q]).centre()
        pl = s.places()
        n["0 strings"] += 1
        t = s.tachyon()
        n["tachyon in", t] += 1
        if t is None:
            n["1 no tachyon"] += 1
        g = s.gravitini() if t is None else -1
        n["gravitini", g] += t is None
        if not pl:
            n["no place for our forces"] += 1
            continue
        n["2 a place for our forces"] += 1
        if t is None and not g:
            n["3 place, no tachyon, no gravitino"] += 1
        P, _ = s.fermions()
        seen = collections.defaultdict(list)
        for key, S in pl.items():
            f = nets(P, S)
            f = tuple(z * int(np.sign(f[0]) or 1) for z in f)
            seen[key[5] if key[5] <= 3 else 6 - key[5], f].append((key[:3], S))
        clean = t is None and not g
        for (k, f), v in seen.items():
            by["k", k, "families" if len(set(f)) == 1 else "unequal", f if len(set(f)) == 1 else abs(f[0]), "clean" if clean else "tachyon or gravitino"] += 1
            if len(set(f)) == 1 and f[0]:
                lk = s.lock(v[0][1][2])
                good.append((V[q], k, f[0], v[0][0], lk, clean, v[0][1]))
                if f[0] == 3:
                    print("THREE", V[q], "k", k, v[0][0], "lock", lk, "clean" if clean else ("tachyon", t, "gravitini", g), "| group", "+".join(sorted(f"{a}@{c}" for a, _, c in s.G)), flush=True)
    print(round(time.time() - t0), "s")
    for a, b in sorted(n.items(), key=str):
        print("   ", b, a)
    for a, b in sorted(by.items(), key=str):
        print("   ", b, a)
    pickle.dump(good, open(f"local/oneturn_{first}.pkl", "wb"))


def square():
    """k = 3: net number N of tens of SU(5) in the string of h^2 (the even sectors with both signs of h^3) against Q and u of the string of h: Q + u = N"""
    V, _ = labels()
    c, o = C(), C()
    for v in V:
        s = Turn(v).centre()
        pl = {k: S for k, S in s.places().items() if k[5] == 3}
        if not pl:
            continue
        P = {0: [], 1: []}
        for a in (0, 2, 4):
            aa = a if a < 4 else a - 6
            X = s.left(aa, 2.)
            for (kind, cl, g, _), m in RIGHT[a].items():
                if kind == "f" and cl in X:
                    for h in (0, 1):
                        P[h] += [X[cl][s.ok(aa, X[cl], g + h / 2)]] * m
        P = {h: -np.vstack(x) for h, x in P.items()}
        for S in pl.values():
            f = [nets(P[h], S) for h in (0, 1)]
            o["Q + u = N", f[0][0] + f[0][1] == f[0][0] + f[1][0]] += 1
            N10 = f[0][0] + f[1][0]
            c[abs(N10), len(set(f[0])) == 1] += 1
    print("check", dict(o))
    print("(net tens of h^2, equal families in h): places", sorted(c.items()))


def chain(r, n=4):
    """n roots of an A_n inside the root system R, in order"""
    r = r[np.lexsort(np.round(r, 4).T)]
    def go(c):
        if len(c) == n:
            return c
        for y in r:
            if abs(y @ c[-1] + 1) < 1e-6 and all(abs(y @ z) < 1e-6 for z in c[:-1]):
                z = go([*c, y])
                if z:
                    return z
        return None
    return go([r[0]])


def squares(name, seconds, first="0"):
    """every shift U of order three (h^2) of the lattice: net tens of the SU(5) of every block"""
    if name != "E8E8E6":
        other(name)
    tl = {}
    for ty in set(TYPES):
        tl[ty] = [(v, E.klass(ty, 3 * v)) for lb, v, _ in E.comp(ty)[4] if all(z % 2 == 0 for z in lb)]
    print({a: len(b) for a, b in tl.items()}, flush=True)
    t0, c, hit, n = time.time(), C(), [], C()
    even = {a: [(cl, 2 * g, m) for (kind, cl, g, _), m in RIGHT[a].items() if kind == "f"] for a in (0, 2, 4)}
    sweep = list(itertools.product(*(range(len(tl[ty])) for ty in TYPES)))
    for q in range(int(first), len(sweep)):
        i = sweep[q]
        if any(TYPES[a] == TYPES[a + 1] and i[a] > i[a + 1] and name == "E8E8E6" for a in range(len(i) - 1)):
            continue
        cl = tuple(tl[ty][z][1] for ty, z in zip(TYPES, i, strict=True))
        if cl not in L.words or not whole(1.5 * sum(tl[ty][z][0] @ tl[ty][z][0] for ty, z in zip(TYPES, i, strict=True))):
            continue
        n["close"] += 1
        if time.time() - t0 > float(seconds):
            print("CLOCK at", q, "of", len(sweep))
            break
        s = Turn(vb=[tl[ty][z][0] for ty, z in zip(TYPES, i, strict=True)])
        A = [(w, chain(full(x, s.roots))) for m, x, w in s.G if len(x) >= 4 and w]
        A = [(w, np.array(x)) for w, x in A if x]
        if not A:
            n["no SU(5)"] += 1
            continue
        P = []
        for a in (0, 2, 4):
            b = a // 2 if a < 4 else -1
            X = s.left(b, 2.)
            for cc, g, m in even[a]:
                if cc in X:
                    P += [X[cc][whole(X[cc] @ s.v + g - b * s.V2 / 2)]] * m
        P = -np.vstack(P)
        for w, (a, b, x, d) in A:
            N10 = nets(P, np.array([a, b, x, d]))
            n["N equal for Q, u, e", N10[0] == N10[1] == N10[4]] += 1
            c[TYPES[w - 1], abs(N10[0])] += 1
            if len({N10[0], N10[1], N10[4]}) > 1 and n["shown"] < 4:
                n["shown"] += 1
                print("unequal", i, w, N10, "group", [(y[0], y[2], len(y[1])) for y in s.G], "roots", len(s.roots), "fermions", len(P), "anomaly", B.anomaly(Box(P)))
            if abs(N10[0]) == 6:
                hit.append((i, w, N10))
    print(round(time.time() - t0), "s", dict(n))
    print("net tens of SU(5) in the string of h^2:", sorted(c.items()))
    print("with six:", len(hit), hit[:40])
    pickle.dump((tl, hit), open(f"local/squares_{name}_{first}.pkl", "wb"))


def full(s, kept):
    """all kept roots of the simple factor with simple roots s"""
    return kept[np.abs(kept - kept @ np.linalg.pinv(s) @ s).max(1) < 1e-6]


def halves(ty, u):
    """H with 2H in the roots of the block, up to the counts of root phases under (U, H)"""
    r, s = E.comp(ty)[:2]
    X = np.array(list(itertools.product((0, 1), repeat=len(s)))) @ s / 2
    a, b = np.round(3 * (r @ u)).astype(int) % 3, np.round(2 * (X @ r.T)).astype(int) % 2
    key = np.sort(a[None] * 2 + b, 1)
    _, i = np.unique(key, axis=0, return_index=True)
    return X[np.sort(i)]


def six(name, seconds, first="0", parts="1"):
    """every h with h^2 in the list of six tens: V = H - U with V^2 in thirds; conditions one after another"""
    if name != "E8E8E6":
        other(name)
    tl, hit = pickle.load(open(f"local/squares_{name}_0.pkl", "rb"))
    # one of each set of U equal up to the phases of the roots and the order of equal blocks
    seen, U = set(), []
    for i, w, N10 in hit:
        u = [tl[ty][z][0] for ty, z in zip(TYPES, i, strict=True)]
        k = [(ty, w - 1 == m, tuple(np.bincount(np.round(3 * (E.comp(ty)[0] @ x)).astype(int) % 3, minlength=3).tolist()), round(float(9 * x @ x)) % 18) for m, (ty, x) in enumerate(zip(TYPES, u, strict=True))]
        k = tuple(sorted(k))
        if k not in seen:
            seen.add(k)
            U.append((u, w, N10))
    print("U with six tens", len(hit), "| different by counts", len(U), flush=True)
    t0, n, by, good = time.time(), C(), C(), []
    for q in range(int(first), len(U), int(parts)):
        u, w, _ = U[q]
        Hs = [halves(ty, x) for ty, x in zip(TYPES, u, strict=True)]
        for h in itertools.product(*Hs):
            vb = [a - b for a, b in zip(h, u, strict=True)]
            v2 = sum(x @ x for x in vb)
            n["V"] += 1
            if not whole(3 * v2):
                continue
            n["close"] += 1
            if time.time() - t0 > float(seconds):
                print("CLOCK at U", q)
                break
            s = Turn(vb=vb).centre()
            pl = {k: S for k, S in s.places().items() if k[5] == 3 and k[0] == w - 1}
            if not pl:
                continue
            n["a place with k = 3"] += 1
            f = [(k, S, nets(s.fermions((0, 2, 4))[0], S)) for k, S in pl.items()]
            f = [(k, S) for k, S, x in f if len(set(x)) == 1 and abs(x[0]) == 3]
            if not f:
                continue
            n["three families"] += 1
            t = s.tachyon()
            n["tachyon in", t] += 1
            if t is not None:
                continue
            g = s.gravitini()
            n["no tachyon, gravitini", g] += 1
            lk = s.lock(f[0][1][2])
            n["no tachyon, gravitini", g, "lock", bool(lk)] += 1
            good.append((vb, f[0][0][:3], lk, g, f[0][1]))
            by[f[0][0][1:3], tuple(lk), "+".join(sorted(f"{a}@{c}" for a, _, c in s.G)), g] += 1
        else:
            n["U done"] += 1
            continue
        break
    print(round(time.time() - t0), "s")
    for a, b in sorted(n.items(), key=str):
        print("   ", b, a)
    for a, b in by.most_common(60):
        print("   ", b, a)
    pickle.dump(good, open(f"local/six_{name}_{first}_{parts}.pkl", "wb"))


class Box:
    """what anomaly() of build_nolock reads"""
    def __init__(self, P):
        self.out = {"f": (P,)}


def control(n="60"):
    """anomalies (largest violation against one axion) on N strings at even distance; labels with every rounding of the closing rule"""
    V, _ = labels()
    bad, c = 0, C()
    for q in range(int(n)):
        s = Turn(V[q * len(V) // int(n)])
        P, S = s.fermions()
        a = B.anomaly(Box(P))
        bad += a[0] > 1e-4
        c[round(a[2], 4)] += 1
        if s.gravitini() == 0 and s.tachyon() is None and q % 7 == 0:
            print(V[q * len(V) // int(n)], len(P), a, dict(C(S.tolist())))
    print("strings", n, "with an anomaly left", bad, "| coefficient of the axion", dict(c))


if __name__ == "__main__":
    {"count": count, "control": control, "square": square, "squares": squares, "six": six}[sys.argv[1]](*sys.argv[2:])
