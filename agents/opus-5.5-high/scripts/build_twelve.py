# ruff: noqa: E501, E731, E741, N803, N806
"""build-threeplanes: strings of ONE generator t of order twelve, right turn (1,7,4)/12 (Coxeter element of E6) with a whole turn more, left shift V of E8 + E8 + E6 (report build-threeplanes.md)

test                     : the general engine against the order-six one; gravitino of t^2; states at the light level
squares SECONDS FIRST    : shifts U = 2V of order six (superpartners) with an SU(5) of six net tens: the list for V
twelve SECONDS FIRST STEP: every V with 2V = U: conditions one after another
"""
import collections
import itertools
import pickle
import sys
import time

import build_oneturn as T
import build_ten as T10
import numpy as np
from build_nolock import whole

C = collections.Counter
_mem = {}


def rights(n, angles, sign):
    """(massless, tachyons) by sector of one generator of order n: right shift rho/n of E6 and ANGLES of the planes (sum zero), SIGN = whole turn more; state = (kind, class, phase, labels): p.V + phase - a V^2/2 whole"""
    _, _, e6, c6, r6 = T10.lat()
    S = T10.simple(r6, np.random.default_rng(3).normal(size=6))
    x = np.linalg.solve(S, np.ones(6)) / n
    v = np.r_[float(sign), np.array(angles) / n]
    N = np.array(list(itertools.product(range(-3, 4), repeat=4)), float)
    bos, N = N[N.sum(1) % 2 == 1], N + .5
    fer = N[N.sum(1) % 2 == 0]
    out, tach = {}, {}
    for a in range(n):
        aa = a if a <= n // 2 else a - n
        y = aa * x
        for _ in range(12):
            y = y + e6[c6 == 0][((e6[c6 == 0] + y)**2).sum(1).argmin()]
        K = e6 + y
        k2, M, H = (K**2).sum(1), [], []
        # one representative of the SO(8) shift with the same conjugacy class
        D4 = np.array([z for z in itertools.product(range(-2, 3), repeat=4) if sum(z) % 2 == 0 and sum(q * q for q in z) <= 4], float)
        s = aa * v
        for _ in range(12):
            s = s + D4[((D4 + s)**2).sum(1).argmin()]
        for kind, R in (("b", bos), ("f", fer)):
            r = R + s
            r2 = (r**2).sum(1)
            for i in np.flatnonzero(r2 < 1.001):
                for j in np.flatnonzero(k2 + r2[i] < 1.001):
                    e, h = k2[j] + r2[i], r[i, 0]
                    g = -K[j] @ x - r[i] @ v + aa * (x @ x + v @ v) / 2
                    lab = tuple(np.round(n * np.r_[S @ K[j], r[i, 1:]]).astype(int).tolist())
                    if e < .999:
                        H.append((int(c6[j]), g, round(1 + e, 6)))
                    elif kind == "b" and abs(h) < .01:
                        M.append(("s", int(c6[j]), g, lab))
                    elif kind == "b" and h > 0:
                        M.append(("v", int(c6[j]), g, lab))
                    elif kind == "f" and h < 0:
                        M.append(("f", int(c6[j]), g, lab))
        out[a], tach[a] = M, H
    return out, tach, x @ x + v @ v


class Gen(T.Turn):
    """string of one generator: order n, rights R = rights(...), V by blocks"""
    def __init__(self, vb, n, R):
        super().__init__(vb=vb)
        self.n, (self.M, self.H, self.rr) = n, R

    def level(self):
        return bool(whole(self.n * (self.V2 - self.rr) / 2))

    def sec(self, a):
        return a if a <= self.n // 2 else a - self.n

    def tachyon(self):
        for a in range(self.n):
            aa, memo = self.sec(a), {}
            for cl, g, top in {(c, round(g % 1, 5) % 1, t) for c, g, t in self.H[a]}:
                if top not in memo:
                    memo[top] = self.left(aa, top)
                X = memo[top].get(cl)
                if X is not None and self.ok(aa, X, g).any():
                    return a
        return None

    def gravitini(self):
        m = 0
        for a in range(self.n):
            X = self.left(self.sec(a), 0.).get(0)
            if X is not None:
                m += sum(int(self.ok(self.sec(a), X, g).sum()) for k, c, g, _ in self.M[a] if k == "f" and c == 0)
        return m

    def fermions(self, sectors=None):
        P, S = [], []
        for a in sectors if sectors is not None else range(self.n):
            X = self.left(self.sec(a), 2.)
            for (c, g), m in C((c, round(g % 1, 5) % 1) for k, c, g, _ in self.M[a] if k == "f").items():
                if c in X:
                    x = X[c][self.ok(self.sec(a), X[c], g)]
                    P += [x] * m
                    S += [a] * (len(x) * m)
        return (-np.vstack(P) if P else np.zeros((0, 33))), np.array(S)

    def spectrum(self):
        out = {"f": [], "s": [], "v": []}
        for a in range(self.n):
            X = self.left(self.sec(a), 2.)
            for kind, c, g, lab in self.M[a]:
                if c in X:
                    out[kind] += [(x, lab, (a, 0, a % 2)) for x in X[c][self.ok(self.sec(a), X[c], g)]]
        self.out = {k: (np.array([x[0] for x in v]).reshape(-1, 33), np.array([x[1] for x in v]).reshape(-1, 9), np.array([x[2] for x in v]).reshape(-1, 3)) for k, v in out.items()}
        self.extra = len(self.out["v"][0]) - len(self.roots)
        return self


def engine(name):
    if name not in _mem:
        _mem[name] = {"six": lambda: rights(6, (1, 1, -2), 0), "six1": lambda: rights(6, (1, 1, -2), 1), "twelve": lambda: rights(12, (1, 7, -8), 1), "twelve0": lambda: rights(12, (1, 7, -8), 0)}[name]()
    return _mem[name]


def test():
    V, _ = T.labels()
    for i in (5, 700, 1500, 2600, 3000):
        vb = [T.E.comp(t)[4][j][1] for t, j in zip(T.TYPES, V[i], strict=True)]
        a, b = T.Turn(vb=vb), Gen(vb, 6, engine("six1"))
        fa, fb = a.fermions(), b.fermions()
        k = lambda P: C(tuple(x) for x in np.round(36 * P).astype(int).tolist())
        s = Gen(vb, 6, engine("six")).spectrum()
        print("level", b.level(), "tachyon", a.tachyon(), b.tachyon(), "gravitini", a.gravitini(), b.gravitini(), "same fermions", k(fa[0]) == k(fb[0]), len(fa[0]), "| with superpartners: gravitini", s.gravitini(), "fermions", len(s.out["f"][0]), "scalars", len(s.out["s"][0]), "vectors", len(s.out["v"][0]))
    for nm in ("twelve", "twelve0"):
        M, H, rr = engine(nm)
        print(nm, "x^2 + v^2 =", rr, {a: dict(C(z[0] for z in m)) for a, m in M.items()}, "tachyon levels", {a: sorted({z[2] for z in h}) for a, h in H.items()})
        print("   box 0 fermions: phase in twelfths", sorted((round(12 * (g % 1), 3) % 12, lab[6:]) for k, _, g, lab in M[0] if k == "f"))


def squares(seconds="55", first="0"):
    V, _ = T.labels()
    t0, hit, c = time.time(), [], C()
    for q in range(int(first), len(V)):
        if time.time() - t0 > float(seconds):
            print("CLOCK at", q)
            break
        s = Gen([T.E.comp(t)[4][j][1] for t, j in zip(T.TYPES, V[q], strict=True)], 6, engine("six"))
        A = [(w, T.chain(T.full(x, s.roots))) for _, x, w in s.G if len(x) >= 4 and w]
        A = [(w, np.array(x)) for w, x in A if x]
        c["close"] += 1
        if not A:
            continue
        P = s.fermions()[0]
        for w, (a, b, x, d) in A:
            m = T.nets(P, np.array([a, b, x, d]))
            c["equal in the five", len(set(m)) == 1] += 1
            c["N", abs(m[0])] += 1
            if abs(m[0]) == 6:
                hit.append((V[q], w, m))
    print(round(time.time() - t0), "s", sorted(c.items(), key=str))
    print("six tens:", len(hit), C(w for _, w, _ in hit))
    pickle.dump(hit, open(f"local/twelve_squares_{first}.pkl", "wb"))


def roots(ty):
    return T.E.comp(ty)[0]


def halves(ty, u):
    """v = u/2 + H, 2H in the roots of the block: one per count of root phases"""
    r, s = T.E.comp(ty)[:2]
    X = np.array(list(itertools.product((0, 1), repeat=len(s)))) @ s / 2 + u / 2
    key = np.sort(np.round(12 * (X @ r.T)).astype(int) % 12, 1)
    _, i = np.unique(key, axis=0, return_index=True)
    return X[np.sort(i)]


def half(r, v):
    """kept roots, roots with phase 1/2"""
    p = (r @ v) % 1
    return r[np.minimum(p, 1 - p) < 1e-4], r[np.abs(p - .5) < 1e-4]


def spots(ty, v):
    """(a, b, x, c) in one block: colour and weak force in two whole factors, x with V.x = 1/2, one of each kind"""
    k, h = half(roots(ty), v)
    if not len(h):
        return []
    G, out, seen = T.algebra(k), [], set()
    for (n1, r1), (n2, r2) in itertools.permutations([(g[0], g[1]) for g in G], 2):
        pr = next(((p, q) for p in r1[:1] for q in r1 if abs(p @ q + 1) < 1e-6), None)
        if pr is None:
            continue
        a, b = pr
        for c in r2:
            for x in h[(np.abs(h @ a) < 1e-6) & (np.abs(h @ b + 1) < 1e-6) & (np.abs(h @ c + 1) < 1e-6)]:
                key = n1, n2, tuple(np.round(c, 3)), tuple(np.sort(np.round(12 * (k @ x)).astype(int)).tolist()), tuple(np.round(np.sort(np.abs(k @ x)), 3).tolist())
                if key not in seen:
                    seen.add(key)
                    out.append((n1, n2, np.array([a, b, x, c])))
    return out


def locks(ty, v):
    """hidden factors of a block whose span holds a root of phase 1/2, least sets"""
    k, h = half(roots(ty), v)
    if not len(h) or not len(k):
        return []
    F = [(g[0], g[1]) for g in T.algebra(k)]
    for m in range(1, len(F) + 1):
        out = set()
        for s in itertools.combinations(F, m):
            r = np.vstack([z[1] for z in s])
            if (np.abs(h - h @ np.linalg.pinv(r) @ r).max(1) < 1e-6).any():
                out.add("+".join(sorted(z[0] for z in s)))
        if out:
            return sorted(out)
    return []


def twelve(seconds="55", first="0", step="1"):
    hit = pickle.load(open("local/twelve_squares_0.pkl", "rb"))
    R, t0, n, good, by, memo = engine("twelve"), time.time(), C(), [], C(), {}
    lab = [T.E.comp(t)[4] for t in T.TYPES]
    for q in range(int(first), len(hit), int(step)):
        W, w, _ = hit[q]
        bl = []
        for i, (ty, j) in enumerate(zip(T.TYPES, W, strict=True)):
            if (ty, j) not in memo:
                memo[ty, j] = [(v, v @ v, spots(ty, v), locks(ty, v)) for v in halves(ty, lab[i][j][1])]
            bl.append(memo[ty, j])
        n["U"] += 1
        for z in itertools.product(*bl):
            n["V"] += 1
            if not whole(6 * sum(x[1] for x in z)):
                continue
            n["close"] += 1
            if not z[w - 1][2]:
                continue
            n["place, V.x = 1/2"] += 1
            lk = [(i + 1, x[3]) for i, x in enumerate(z) if i != w - 1 and x[3]]
            if time.time() - t0 > float(seconds):
                print("CLOCK at U", q)
                break
            s = Gen([x[0] for x in z], 12, R)
            f = s.fermions(range(0, 12, 2))[0]
            pad = (T.OFF[w - 1], T.OFF[-1] - T.OFF[w])
            three = []
            for n1, n2, S in z[w - 1][2]:
                S = np.pad(S, ((0, 0), pad))
                m = T.nets(f, S)
                n["Q + u = six", abs(m[0] + m[1]) == 6] += 1
                if len(set(m)) == 1 and abs(m[0]) == 3:
                    three.append((n1, n2, S))
            if not three:
                continue
            n["three families"] += 1
            if lk:
                n["three families, lock"] += 1
            t = s.tachyon()
            if t is not None:
                n["tachyon in", t] += 1
                continue
            g = s.gravitini()
            n["clean", "gravitini", g, "lock", bool(lk)] += 1
            if g:
                continue
            gr = "+".join(sorted(f"{a}@{c}" for a, _, c in s.G))
            by[three[0][:2], str(lk), gr] += 1
            good.append((s.vb, w, three, lk, gr, q))
        else:
            continue
        break
    print(round(time.time() - t0), "s")
    for a, b in sorted(n.items(), key=str):
        print("   ", b, a)
    for a, b in by.most_common(40):
        print("   ", b, a)
    pickle.dump(good, open(f"local/twelve_{first}_{step}.pkl", "wb"))


if __name__ == "__main__":
    {"test": test, "squares": squares, "twelve": twelve}[sys.argv[1]](*sys.argv[2:])
