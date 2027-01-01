# ruff: noqa: E501, E731, E741, N803, N806
"""build-onelaw, point 3 (on the branch build-excess this file is build_six.py; renamed in integration 120 because that name is the script of R18172 and others): strings designed from the element g: one step S of order six with S.x = 1/6 on the lost root x of the first E8 and S.y = -1/6 on a lost root y of the second, S = (w/6, -w/6, 0), w the coweight of the node of mark 6.

S = W + T with W = 3 S (order two) and T = -2 S (order three).  The turn V keeps x and y whole, so charge + colour/3 = - p.y mod 1 in every sector: every fraction is locked.
parts          : the step, its lengths and products
make SECONDS   : turns V (visible part orthogonal to SU(5), hidden part orthogonal to SU(7), third part from the stored list), families of every string that closes
check I J K E Z: one of them in full
"""
import itertools
import sys
import time

import build_nolock as B
import build_onesix as O
import numpy as np
from build_nolock import OFF, C, D, whole

R, MEMO = B.B.R, {}


def simple(r):
    """simple roots of a root system given by all its roots"""
    f = np.random.default_rng(3).normal(size=r.shape[1])
    p = r[r @ f > 0]
    s = {tuple(np.round(6 * (a + b)).astype(int)) for a in p for b in p}
    return p[[tuple(np.round(6 * a).astype(int)) not in s for a in p]]


class Block:
    """one E8: simple roots, node x of mark 6, its coweight w, arms; the affine root closes the longest arm to SU(6)"""
    def __init__(self, i):
        on = np.abs(np.delete(R, slice(OFF[i], OFF[i + 1]), 1)).max(1) < 1e-6
        self.r = R[on][:, OFF[i]:OFF[i + 1]]
        s = simple(self.r)
        co = np.linalg.pinv(s.T)
        m = np.round(self.r @ co.T).astype(int)
        top = np.argmax(m.sum(1))
        j = int(np.flatnonzero(m[top] == 6)[0])
        self.x, self.w, self.s = s[j], co[j], s
        rest = [k for k in range(8) if k != j]
        arms = []
        while rest:
            a = [rest.pop()]
            while True:
                n = [k for k in rest if any(s[k] @ s[l] < -.5 for l in a)]
                if not n:
                    break
                a += n
                rest = [k for k in rest if k not in n]
            arms.append(sorted(a))
        arms.sort(key=len)
        self.a1, self.a2, a4 = (s[a] for a in arms)
        self.a5 = np.vstack([a4, -self.r[top]])
        b = next(v for v in self.a2 if v @ self.x < -.5)
        self.place = np.array([next(v for v in self.a2 if v is not b and abs(v @ self.x) < .5), b, self.x, self.a1[0]])

    def away(self, keep):
        """basis of the lattice vectors orthogonal to KEEP"""
        r = self.r[np.abs(self.r @ keep.T).max(1) < 1e-6]
        k = np.linalg.matrix_rank(self.s) - np.linalg.matrix_rank(keep)
        G = self.s
        co = np.array(list(itertools.product(range(-3, 4), repeat=2)))
        if len(r) and np.linalg.matrix_rank(r) == k:
            return simple(r)
        N = np.round(G @ keep.T).astype(int)                                 # n N = 0, n whole
        import sympy
        K = np.array(sympy.Matrix(N.T.tolist()).nullspace(), dtype=float).reshape(k, 8)
        K = np.array([v * np.lcm.reduce([sympy.Rational(z).limit_denominator(60).q for z in v]) for v in K])
        del co
        # saturate: short whole vectors orthogonal to keep
        X = []
        for n in itertools.product(range(-12, 13), repeat=k):
            v = np.array(n) @ K / 12
            if whole(v).all() and np.abs(v).max() > 0:
                X.append(v @ G)
        X = np.array(sorted(X, key=lambda v: v @ v))
        out = [X[0]]
        for v in X:
            if len(out) < k and np.linalg.matrix_rank(np.array([*out, v])) > len(out):
                out.append(v)
        return np.array(out)


def mother(v, w, z):
    M = B.Mother.__new__(B.Mother)
    M.row, M.V, M.W, M.z, M.v = None, None, w, z, v
    M.vb, M.wb = ([x[OFF[i]:OFF[i + 1]] for i in range(3)] for x in (v, w))
    M.V2, M.W2, M.VW, M.memo = v @ v, w @ w, v @ w, {}
    return M


def classes(basis, r, known=()):
    """vectors n.basis / 6 up to the reflections seen by the phases of the roots (with the marked products)"""
    out = {}
    for n in itertools.product(range(6), repeat=len(basis)):
        v = np.array(n) @ basis / 6
        key = tuple(np.sort(np.round(6 * (r @ v)).astype(int) % 6 * 36 + np.round(6 * np.array([r @ k for k in known]).T @ [1] * 1).astype(int).reshape(-1) % 36 if len(known) else np.round(6 * (r @ v)).astype(int) % 6).tolist())
        out.setdefault(key, v)
    return list(out.values())


def blocks():
    a, b = Block(0), Block(1)
    w = np.concatenate([a.w / 6, -b.w / 6, np.zeros(9)])
    return a, b, w


def turns(a, b):
    V1 = classes(a.away(np.vstack([a.a1, a.a2, a.x[None]])), a.r, [a.w / 6])
    V2 = classes(b.away(np.vstack([b.a5, b.x[None]])), b.r, [b.w / 6])
    V3, r3 = {}, R[np.abs(R[:, :24]).max(1) < 1e-6][:, 24:]
    for _, _, V, _ in B.B.rows(D + "l64.txt"):
        v = B.B.vec(B.L, V)[24:]
        V3.setdefault(tuple(np.sort(np.round(6 * (r3 @ v)).astype(int) % 6).tolist()), v)
    return V1, V2, list(V3.values())


def parts():
    a, b, s = blocks()
    print("step S: S^2", round(s @ s, 4), "| S.x, S.y", round(a.x @ a.w / 6, 4), round(-b.x @ b.w / 6, 4), "| 6 S^2 / 2", round(3 * s @ s, 4), "| roots kept in each E8", [int(whole(y.r @ y.w / 6).sum()) for y in (a, b)], "| 3S, 2S keep", [[int(whole(k * y.r @ y.w / 6).sum()) for y in (a, b)] for k in (3, 2)])
    V = turns(a, b)
    print("turns: visible, hidden, third parts", [len(v) for v in V], "| lengths", [sorted({round(float(x @ x) * 18) for x in v})[:12] for v in V])


def nets(x, S, sign=1):
    lab = np.round(36 * sign * -x.out["f"][0] @ S.T).astype(int)              # 36, not 2: a sixth must not be read as zero
    return {q: int(sum(w * (lab == w * 36 * np.array(B.KIND[q])).all(1).sum() for w in (1, -1))) for q in "QudLe"}


def build(v, s, z, e, susy=False):
    """V, the step S as W + T, torsions; superpartners removed by the sign of W under (-1)^F"""
    A = B.NoSusy(mother(v, 3 * s, z), [np.zeros(12), np.zeros(12), np.zeros(9)], 0, 0 if susy else 1)
    x = O.Six(A, -2 * s, e, 0)
    x.memo = MEMO
    return x if A.closes and x.closes else None


def triples(V, s):
    L = []
    for i, j, k in itertools.product(*(range(len(v)) for v in V)):
        v = np.concatenate([V[0][i], V[1][j], V[2][k]])
        if whole(3 * v @ v) and whole(18 * v @ s) and whole(12 * v @ s):
            L.append((i, j, k))
    return L


def quick(x, S):
    """net Q, u, d, L, e: by the law they live only in the sectors b = t = 0"""
    P = []
    for (a, c), Rt in B.RT[0].items():
        aa = a if a < 4 else a - 6
        for (kind, cl, g, h), m in C((y[0], y[1], round(y[2], 6), round(y[3], 6)) for y in Rt).items():
            if kind != "f":
                continue
            X = x.join(aa, 0, c, 0, cl, 2.)
            if len(X):
                P += [X[whole(x.phases(aa, 0, c, 0, X, g, h)).all(1)]] * m
    P = -np.vstack(P)
    lab = np.round(2 * P @ S.T).astype(int)
    return tuple(int(sum(w * (lab == w * 2 * np.array(B.KIND[q])).all(1).sum() for w in (1, -1))) for q in "QudLe")


def make(seconds, first="0", step="1", signs="01,02,00,10,11,12"):
    """every triple that closes, with the torsions SIGNS = z e (z of V with W, e of V with T): net families"""
    a, b, s = blocks()
    V = turns(a, b)
    L = triples(V, s)
    print("triples", np.prod([len(v) for v in V]), "| close", len(L), flush=True)
    S, t0, n = np.c_[a.place, np.zeros((4, 21))], time.time(), C()
    for q in range(int(first), len(L), int(step)):
        if time.time() - t0 > float(seconds):
            print("CLOCK at", q)
            break
        i, j, k = L[q]
        v = np.concatenate([V[0][i], V[1][j], V[2][k]])
        for z, e in ((int(y[0]), int(y[1])) for y in signs.split(",")):
            x = build(v, s, z, e)
            if x is None:
                n["does not close"] += 1
                continue
            f = quick(x, S)
            n[f] += 1
            if f[0] and f[1] and f[4]:
                print("HIT", i, j, k, z, e, f, flush=True)
    print("strings", sum(n.values()), "| by net Q", sorted(C(y[0] if y != "does not close" else y for y in n.elements()).items(), key=str))
    print("   by |Q|, |u|, |e|", sorted(C(tuple(abs(y[z]) for z in (0, 1, 4)) for y in n.elements() if y != "does not close").items()), flush=True)


def hidden(i, j, k, e, z):
    """net left-handed multiplets of SU(3) x SU(2) x hidden SU(6) with 6 x (charge + colour/3) of the highest weight"""
    a, b, s = blocks()
    V = turns(a, b)
    v = np.concatenate([V[0][int(i)], V[1][int(j)], V[2][int(k)]])
    x = build(v, s, int(z), int(e)).spectrum()
    F = -x.out["f"][0]
    c = np.array(a.place[:2])
    A5 = np.vstack([r for n, r, w in x.G if n == "A5" and w == 2])[:, 12:24]          # simple roots
    o = [next(q for q in range(6) if sum(abs(A5[q] @ y) > .5 for y in A5) == 2)]
    while len(o) < 6 and (n := [q for q in range(len(A5)) if q not in o and abs(A5[q] @ A5[o[-1]]) > .5]):
        o.append(n[0])
    A5 = A5[o]
    l = np.c_[np.round(F[:, :12] @ np.c_[c.T, a.place[3]]), np.round(F[:, 12:24] @ A5.T)].astype(int)
    q = np.round(6 * F[:, :12] @ a.x).astype(int) % 6
    n = C()
    for w, y in zip(l[(l >= 0).all(1)].tolist(), q[(l >= 0).all(1)].tolist(), strict=True):
        n[tuple(w[:2]), w[2], tuple(w[3:]), y] += 1
        n[tuple(w[:2][::-1]), w[2], tuple(w[3:][::-1]), -y % 6] -= 1
    for w, m in sorted(n.items()):
        if m > 0:
            print("   ", m, "colour", w[0], "weak", w[1], "SU(6)", w[2], "| 6 (Q + colour/3) mod 6:", w[3])


def lock(i, j, k, e, z):
    """massless states with a fraction of charge that feel no hidden force of the second E8 (SU(6) alone, and the three that the step leaves)"""
    a, b, s = blocks()
    V = turns(a, b)
    v = np.concatenate([V[0][int(i)], V[1][int(j)], V[2][int(k)]])
    x = build(v, s, int(z), int(e)).spectrum()
    A5 = np.vstack([r for n, r, w in x.G if n == "A5" and w == 2])
    al = np.pad(np.vstack([b.a5, b.a2, b.a1]), ((0, 0), (12, 9)))             # SU(6) x SU(3) x SU(2) of the step, whole or not in this string
    print("string", (i, j, k, e, z), "| V keeps the hidden E8", bool(whole(b.r @ V[1][int(j)]).all()), "| forces of the second E8", [n for n, r, w in x.G if w == 2], "| forces across two blocks", [n for n, r, w in x.G if w == 0], "| net", tuple(nets(x, np.c_[a.place, np.zeros((4, 21))]).values()), "| tachyon", x.bad()[0])
    for kd in "fs":
        p = -x.out[kd][0]
        q = np.round(6 * p[:, :12] @ a.x).astype(int) % 6
        print("   ", kd, "with a fraction", int((q != 0).sum()), "| blind to SU(6)", int(((q != 0) & (np.abs(p @ A5.T).max(1) < 1e-6)).sum()), "| blind to SU(6) x SU(3) x SU(2) of the second E8", int(((q != 0) & (np.abs(p @ al.T).max(1) < 1e-6)).sum()), flush=True)


def test(n):
    """quick count against the whole spectrum on N strings taken at even distance"""
    a, b, s = blocks()
    V = turns(a, b)
    L, S, bad = triples(V, s), np.c_[a.place, np.zeros((4, 21))], 0
    for q in range(int(n)):
        i, j, k = L[q * len(L) // int(n)]
        v = np.concatenate([V[0][i], V[1][j], V[2][k]])
        x = build(v, s, q % 2, q // 2 % 3)
        bad += quick(x, S) != tuple(nets(x.spectrum(), S).values())
    print("strings", n, "| quick and whole count differ in", bad)


def check(i, j, k, e, z=0):
    """one string: quick count against the whole spectrum, content, tachyon, gravitini, anomaly, charges by sector, with and without superpartners"""
    a, b, s = blocks()
    V = turns(a, b)
    v = np.concatenate([V[0][int(i)], V[1][int(j)], V[2][int(k)]])
    S = np.c_[a.place, np.zeros((4, 21))]
    for susy in (False, True):
        x = build(v, s, int(z), int(e), susy)
        f = quick(x, S)
        x.spectrum()
        print("supersymmetric sister" if susy else "string", (i, j, k), "torsions z, e", z, e, "| quick", f, "whole", tuple(nets(x, S).values()), "| group", "+".join(sorted(f"{y[0]}@{y[2]}" for y in x.G)), "| f, s, v", [len(x.out[y][0]) for y in "fsv"], "| tachyon, gravitini", x.bad(), "| anomaly", [round(float(y), 5) for y in B.anomaly(x)], flush=True)
        X, Y = np.r_[a.x, np.zeros(21)], np.r_[np.zeros(12), b.x, np.zeros(9)]
        for kd in "fsv":
            p, sec = -x.out[kd][0], x.out[kd][2]
            q = np.round(6 * (p @ X)).astype(int) % 6
            w = np.round(6 * (p @ Y)).astype(int) % 6
            print("    ", kd, "(6 (Q + colour/3), 6 p.y) mod 6", dict(sorted(C(zip(q.tolist(), w.tolist(), strict=True)).items())), "| sectors (b, t)", dict(sorted(C((int(y[1]), int(y[3])) for y in sec).items())))


if __name__ == "__main__":
    {"parts": parts, "make": make, "check": check, "test": test, "hidden": hidden, "lock": lock}[sys.argv[1]](*sys.argv[2:])
