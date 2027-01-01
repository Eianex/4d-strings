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

E, L, OFF, RT, R = N.E, B.L, B.OFF, B.RT, B.B.R
BLOCK, SIG = {}, {}
ROOT = [R[np.abs(np.delete(R, slice(OFF[i], OFF[i + 1]), 1)).max(1) < 1e-6] for i in range(3)]
RIGHT = {a: C((x[0], x[1], round((x[2] + x[3]) % 1, 5) % 1, x[4]) for x in RT[0][a, a % 2]) for a in range(6)}
TACH = {a: {(x[0], round((x[1] + x[2]) % 1, 5) % 1, x[3]) for x in RT[1].get((a, a % 2), ())} for a in range(6)}


class Turn:
    """the string of V = three labels"""
    def __init__(self, lab):
        self.lab = lab
        self.vb = [E.comp(t)[4][i][1] for t, i in zip(B.TYPES, lab, strict=True)]
        self.v = np.concatenate(self.vb)
        self.V2 = self.v @ self.v
        g = whole(R @ self.v)
        self.roots = R[g]
        self.G = [(n, x, B.B.where(x)) for n, x in algebra(R[g])]

    def left(self, a, top):
        """{class: vectors of norm top in I* + aV}"""
        out = {}
        for w, j in L.star:
            bl = []
            for i, (t, g) in enumerate(zip(B.TYPES, w, strict=True)):
                k = t, g, self.lab[i], a
                if k not in BLOCK:
                    x = B.short(t, g, a * self.vb[i])
                    BLOCK[k] = x, (x * x).sum(1)
                bl.append(BLOCK[k])
            n = [y[1] for y in bl]
            if any(not len(m) for m in n) or sum(m.min() for m in n) > top + 1e-5:
                continue
            I, J = np.nonzero(n[0][:, None] + n[1][None] < top - n[2].min() + 1e-5)
            s = n[0][I] + n[1][J]
            X = [np.c_[bl[0][0][I[q]], bl[1][0][J[q]], np.repeat(bl[2][0][k][None], len(q), 0)] for k in range(len(n[2])) if len(q := np.flatnonzero(np.abs(s + n[2][k] - top) < 1e-5))]
            if X:
                out.setdefault(j, []).append(np.vstack(X))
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
        for i in range(3):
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
        i = next(q for q in range(3) if np.abs(x[OFF[q]:OFF[q + 1]]).max() > 1e-6)
        out = set()
        for q in range(3):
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
    {"count": count, "control": control, "square": square}[sys.argv[1]](*sys.argv[2:])
