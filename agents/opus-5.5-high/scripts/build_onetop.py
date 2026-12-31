# ruff: noqa: E501, E741
r"""build-onetop: the lock plane i = family i with TWO copies of our forces (report build-onetop.md)

Same strings as build_planefam.py: left E8 x E8 x E6, right-only turns t = (1,1,1)/3 and w = (0,1,2)/3.
Copy 1 of colour, weak force and Y sits in the first E8 with the lock.  Copy 2 sits in the second E8 (reading A) or in the E6 (reading B), with the usual Y inside an SU(5).
Our forces are the sums of the two copies: levels 2, 2 and 10/3.  Whole charges ask that t is blind to both SU(5) and that w separates colour and weak with opposite senses.

rule          : how many masses one Higgs gives, by counting
two OUT.pkl   : the whole list: net content of the sum, and the massless fields that can join the copies (half a minute)
show OUT.pkl  : the three-family strings with both joins, one per content: levels, whole charges, cubic sums, what the mirrors of Q and u can marry
point OUT.pkl N SECONDS [FILE.json] : string N of show: D = 0 for the whole group, F = 0 up to three fields, and the first-order masses
"""
import collections
import itertools
import pickle
import sys
import time

import numpy as np
from build_planefam import (
    CT,
    KIND,
    R6,
    ROOTS,
    SM,
    V1A,
    WW,
    String,
    four,
    lattice,
    locks,
    orbits,
    orth,
    pairs,
    sep,
    shorten,
    vecs,
)

C = collections.Counter
K5 = 54 * np.array(list(KIND.values()))


def second(six, sense):
    """pairs (v1, v2) for the block of copy 2: colour and weak roots kept, W.v1 = 0, W.v2 = sense/3; one per orbit of the Weyl group that leaves copy 2 alone"""
    V = np.array([v for v in lattice(six) if (SM[:3] @ v % 18 == 0).all()])
    R = R6 if six else ROOTS
    A, B = V[(V @ WW) % 18 == 0], V[(V @ WW) % 18 == 6 * sense]
    G = R[(R @ SM.T == 0).all(1)]                                        # reflections that do not touch copy 2
    S = R if not six else R
    W27 = vecs(np.zeros(8, int), True, 4 / 3)
    W27 = W27[0][W27[1] == 1]

    def name(X):
        k = (X @ S.T) // 12 % 3
        return np.c_[k, (X @ W27.T) // 324 % 3] if six else k

    def coder(X):
        key = {tuple(k): i for i, k in enumerate(name(X).tolist())}
        assert len(key) == len(X)
        return lambda Y: np.array([key[tuple(k)] for k in name(Y).tolist()])
    ca, cb = coder(A), coder(B)
    return [(shorten(A[i], six), shorten(B[x], six)) for i in orbits(A, ca, G, six) for x in orbits(B, cb, G[(G @ A[i]) // 12 % 3 == 0], six)], (len(A), len(B), len(G))


def rows(g, h, six):
    """distinct (n/9, phase, class, weights) with their number"""
    P, c = vecs(g, six)
    d = (P - 3 * g) @ h
    assert (d % 324 == 0).all()
    X = np.c_[9 * (P**2).sum(1) // 54**2, d // 324 % 3, c if six else 0 * d, P @ SM.T]
    return np.unique(X, axis=0, return_counts=True)


def frows(v1, v2, six):
    return [rows(v1, v2, six)] + [rows(v2 + a * v1, v1, six) for a in range(3)]


def join(a, b):
    """table [n, phase, class, column]: five signed kinds of the sum; number of fields that can join colour, the weak force, both at once"""
    (X, m), (Y, k) = a, b
    out = np.zeros((19, 3, 3, 8), int)
    i, j = np.nonzero(X[:, 0][:, None] + Y[:, 0][None] <= 18)
    n, q, c, w, mm = X[i, 0] + Y[j, 0], (X[i, 1] + Y[j, 1]) % 3, Y[j, 2], X[i, 3:] + Y[j, 3:], m[i] * k[j]
    for s, sg in ((1, 1), (-1, -1)):
        for z in range(5):
            o = (w == s * K5[z]).all(1)
            np.add.at(out, (n[o], q[o], c[o], z), sg * mm[o])
    o = (w == 0).all(1)
    col, weak = o & X[i, 3:5].any(1), o & (X[i, 5] != 0)
    for z, u in ((5, col), (6, weak), (7, col & weak)):
        np.add.at(out, (n[u], q[u], c[u], z), mm[u])
    return out


def unturned(v1, six):
    R = R6 if six else ROOTS
    w = R[(R @ v1) // 12 % 3 == 1] @ SM.T * 27
    return np.array([sum((w == s * k).all(1).sum() * s for s in (1, -1)) for k in K5])


def two(path):
    t0, LL, out = time.time(), [v for v in locks() if sep(v)], []
    P8, P6 = pairs(False), pairs(True)
    for six in (False, True):
        hid = P8 if six else P6
        H = [four(*p, 0 if six else 1, 0) for p in hid]
        sh = np.array([[a @ a, b @ b, a @ b] for a, b in hid])
        for sense in (1, 2):
            L1 = [v for v in LL if sep(v) == sense]
            S2, info = second(six, 3 - sense)
            print("reading", "AB"[six], "sense", sense, ": locks", len(L1) // 2, "; pairs for copy 2", len(S2), info, "; hidden pairs", len(hid), flush=True)
            r1, r2 = [frows(V1A, v, 0) for v in L1], [frows(*p, six) for p in S2]
            cnt, link, n = C(), C(), 0
            for (k, v), (j, p) in itertools.product(enumerate(L1), enumerate(S2)):
                z0 = np.array([V1A @ V1A + p[0] @ p[0], v @ v + p[1] @ p[1], V1A @ v + p[0] @ p[1]])
                use = np.nonzero(~((z0 + sh) % 216).any(1))[0]
                if not len(use):
                    continue
                T = [join(r1[k][s], r2[j][s]) for s in range(4)]
                U = unturned(V1A, 0) + unturned(p[0], six)
                for i in use:
                    d11, _, x12 = z0 + sh[i]
                    d11, x12, M = d11 // 108, x12 // 216, []
                    for s in range(4):
                        h = H[i][s][..., 0]                              # n, phase, class
                        m = np.zeros((3, 3, 8), int)
                        for q1, q2 in itertools.product(range(3), repeat=2):
                            x = np.einsum("ncw,nd->cdw", T[s][:, q1], h[::-1, q2])      # n + n' = 18; only one block has classes
                            m[(q1 + q2) % 3] += x[:, 0] if six else x[0]
                        M.append(m)
                    for t in range(3):
                        N = M[0][:, 1].sum(0) + M[0][:, 2].sum(0) + 3 * M[0][(-x12 - t) % 3, 0]
                        lk = N[5:].copy()
                        N = N[:5].copy()
                        for a in range(3):
                            m, half = M[1 + a].sum(1), (2 * x12 + a * d11) // 2
                            x, y = m[(1 + t - half) % 3], m[(2 + t - half) % 3]
                            N += x[:5] - y[:5]
                            lk += x[5:] + y[5:]
                        net, n = tuple((-U - N).tolist()), n + 1
                        cnt[net] += 1
                        if abs(net[0]) == 3 and len(set(net)) == 1:
                            link[net[0], *(bool(x) for x in lk)] += 1
                        out.append((six, sense, k, j, int(i), t, net, tuple(lk.tolist())))
            print("   strings that close (with repetitions)", n, "; net (Q,u,d,L,e)", cnt.most_common(6))
            print("   three families: (net, joins colour, joins weak, both at once):", dict(link), "; seconds", round(time.time() - t0), flush=True)
    pickle.dump(out, open(path, "wb"))


# ---------------------------------------------------------------- the rule by itself
def rule():
    """family a carries a label a and a plane a + x.  A coupling asks three different labels and three different planes.  One Higgs component leaves three pairs (Q, u) with the sums right; each 'all different' removes the pair where the three coincide"""
    for xq, xu, xh in itertools.product(range(3), repeat=3):
        if (xq + xu + xh) % 3 == 0:
            n = []
            for h in range(3):
                P = [(a, (-a - h) % 3) for a in range(3)]
                bad = [{p for p in P if p[0] == p[1] == h}, {p for p in P if (p[0] + xq) % 3 == (p[1] + xu) % 3 == (h + xh) % 3}]
                n.append((3 - len(bad[0]), 3 - len(bad[1]), len([p for p in P if p not in bad[0] | bad[1]])))
            assert len(set(n)) == 1
            print("offsets of Q, u, H:", (xq, xu, xh), "; masses with the label rule alone, the plane rule alone, both:", n[0])


# ---------------------------------------------------------------- strings
GEN1 = np.zeros((4, 22))
GEN1[:, :8] = SM


def gen2(six):
    """colour, weak force and 6Y of copy 2 in the 22 orthonormal charges"""
    G = np.zeros((4, 22))
    if six:
        G[:, 16:] = SM @ np.array(CT[2])[16:].T
        return orth(G)
    G[:, 8:16] = SM
    return G


class Two:
    """a string of the list with its two copies"""

    def __init__(self, r, LL, P8, P6, S2):
        six, sense, k, j, i, t = r[:6]
        v = [v for v in LL if sep(v) == sense][k]
        p, h = S2[six][j], (P8 if six else P6)[i]
        b = [(V1A, v), p, h] if not six else [(V1A, v), h, p]
        self.V1, self.V2, self.t, self.lab, self.six = [x[0] for x in b], [x[1] for x in b], t, r[:6], six
        s = self.s = String(self.V1, self.V2, t)
        self.G2 = gen2(six)
        self.D = GEN1 + self.G2
        self.w, self.w1 = np.round(s.X @ self.D.T).astype(int), np.round(s.X @ GEN1.T).astype(int)
        self.U = np.array([x == "U" for x in s.nm])
        self.key = collections.defaultdict(list)
        for a, x in enumerate(s.raw.tolist()):
            self.key[tuple(x)].append(a)
        self.links = [a for a in range(len(self.w)) if not self.w[a].any() and self.w1[a, :3].any()]

    def content(self):
        c = C()
        for a, m in zip(map(tuple, self.w.tolist()), self.s.m.tolist(), strict=True):
            c[a] += m
        return c

    def third(self, a, b):
        """fields that close a three-field term with a and b (selection rules of build_planefam)"""
        s, U, out = self.s, self.U, []
        for c in self.key.get(tuple((-s.raw[a] - s.raw[b]).tolist()), []):
            u = [x for x in (a, b, c) if U[x]]
            if ((s.sec[a] + s.sec[b] + s.sec[c]) % 3).any() or len(u) == 3 and len({s.ph[x, 1] for x in u}) < 3:
                continue
            if len(u) == 1 and s.sec[next(x for x in (a, b, c) if not U[x])] @ s.ph[u[0]] % 3:
                continue
            out.append(c)
        return out

    def sel(self, z):
        return np.nonzero((self.w == np.array(z)).all(1))[0].tolist()

    def tag(self, a):
        w, w1 = self.w[a], self.w1[a]
        return self.s.nm[a] + (f"(plane {self.s.ph[a, 1]})" if self.U[a] else "") + ("/1" if (w == w1).all() else "/2" if not w1.any() else "/1+2")


def distinct(path):
    """three families, both joins possible, one sense: one string per content"""
    out, LL = pickle.load(open(path, "rb")), [v for v in locks() if sep(v)]
    P8, P6 = pairs(False), pairs(True)
    S2, seen = {six: second(six, 2)[0] for six in (False, True)}, {}
    for r in out:
        if r[1] == 1 and abs(r[6][0]) == 3 and len(set(r[6])) == 1 and r[7][0] and r[7][1]:
            s = Two(r, LL, P8, P6, S2)
            k = (r[0], s.s.name(), tuple(sorted(C(zip(map(tuple, s.w.tolist()), map(tuple, s.w1.tolist()), s.s.nm, s.s.m.tolist(), strict=True)).items())))
            seen.setdefault(k, [s, 0])[1] += 1
    return [tuple(x) for x in seen.values()]


def show(path):
    from build_planefam import NAME, anomalies
    inv, L = {v: k for k, v in NAME.items()}, distinct(path)
    pickle.dump(L, open(path + ".list", "wb"))
    for i, (s, n) in enumerate(L):
        c = s.content()
        net = {inv.get(a, a): m - c[a[1], a[0], a[2], -a[3]] for a, m in c.items() if min(a[:3]) >= 0 and m > c[a[1], a[0], a[2], -a[3]]}
        loose = sum(m for a, m in c.items() if (a[3] + 2 * (a[0] + 2 * a[1]) + 3 * a[2]) % 6)
        print(i, "x", n, "reading", "AB"[s.six], s.lab, s.s.name(), "| net", net, "; loose", loose, "; levels", [round(float(s.D[j] @ s.D[j]) / x, 3) for j, x in ((0, 2), (2, 2), (3, 18))],
              "; cubic sums", f"{anomalies(s.V1, s.V2, s.t)[0]:.0e}", "; joins", dict(C((s.s.nm[a], "colour" if s.w1[a, :2].any() else "weak") for a in s.links)))
        print("    ", {inv.get(a, a): m for a, m in sorted(c.items()) if min(a[:3]) >= 0})
        for k in "Qu":
            print("     mirror of", k, ":", [(s.tag(b), {s.tag(a): sorted({"join" if s.w1[c, :3].any() else "neutral" for c in s.third(a, b)}) for a in s.sel(KIND[k]) if s.third(a, b)}) for b in s.sel([-x for x in KIND[k]])])


def solve(s, want, wish, ban, tl, cap=1.):
    """D = 0 for the whole group, no three-field term with two of the fields on, whole joins (all components of a joining field equal), only our forces left; every list of want on, as many of wish as possible"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import lil_matrix
    X, m = s.s.X, s.s.m
    N = np.array([a for a in np.nonzero((s.w == 0).all(1))[0] if a not in ban and not s.third(a, a)])
    P, k = X[N], len(N)
    whole, drop = [], set()
    for lo, hi in ((0, 2), (2, 3)):
        g = collections.defaultdict(list)
        for x, a in enumerate(N):
            if s.w1[a, lo:hi].any():
                q = np.linalg.qr(np.vstack([GEN1[lo:hi], s.G2[lo:hi]]).T)[0]
                g[s.s.nm[a], tuple((np.round(X[a] - X[a] @ q @ q.T, 3) + 0.).tolist())].append(x)
        for v in g.values():
            if len(v) == (2, 3)[lo == 0]:
                whole.append(v)
            else:
                drop |= set(v)
    rk = {tuple(r) for r in np.round(s.s.roots, 4).tolist()}
    E2 = [(x, y) for x in range(k) for y in range(x + 1, k) if s.third(N[x], N[y]) or (s.s.nm[N[x]] == s.s.nm[N[y]] and min(m[N[x]], m[N[y]]) < 2 and tuple(np.round(P[x] - P[y], 4).tolist()) in rk)]
    pos = {a: x for x, a in enumerate(N)}
    W, Z = [[pos[a] for a in q if a in pos] for q in want], [[pos[a] for a in q if a in pos] for q in wish]
    if not all(W):
        return None, "a wanted mass has no field"
    tr, nz, cons = m @ X, len(Z), []
    an, n = np.linalg.norm(tr) > 1e-6, 2 * k + 1 + nz

    def lc(rows, lo, hi):
        if rows:
            A = lil_matrix((len(rows), n))
            for i, r in enumerate(rows):
                for j, c in r:
                    A[i, j] = c
            cons.append(LinearConstraint(A.tocsr(), lo, hi))
    lc([[(k + x, 1), (k + y, 1)] for x, y in E2], -np.inf, 1)
    lc([[(x, 1), (k + x, -1)] for x in range(k)], -np.inf, 0)
    lc([[(x, 1), (k + x, -.03)] for x in range(k)], 0, np.inf)
    lc([[(o + g[0], 1), (o + y, -1)] for g in whole for y in g[1:] for o in (0, k)] + [[(k + x, 1)] for x in drop], 0, 0)
    lc([[(x, P[x, i]) for x in range(k) if abs(P[x, i]) > 1e-9] + [(2 * k, tr[i])] for i in range(22)], 0, 0)
    lc([[(k + x, 1) for x in q] for q in W] + [[(k + x, 1) for x in range(k) if abs(P[x] @ r) > 1e-7] for r in s.s.roots], 1, np.inf)
    lc([[(2 * k + 1 + j, 1)] + [(k + x, -1) for x in q] for j, q in enumerate(Z)], -np.inf, 0)
    t0, rng = time.time(), np.random.default_rng(7)
    while time.time() - t0 < tl:
        r = milp(np.r_[np.zeros(k), .001 * np.ones(k) if nz else rng.random(k) - .35, 0, -np.ones(nz)], integrality=np.r_[np.zeros(k), np.ones(k), 0, np.ones(nz)], constraints=cons, options={"time_limit": tl, "mip_rel_gap": .02 if nz else .9},
                 bounds=Bounds(np.r_[np.zeros(2 * k), 1e-3 * an, np.zeros(nz)], np.r_[np.ones(2 * k), 1. * an, np.ones(nz)]))
        if r.x is None:
            return None, r.message[:60]
        on = np.nonzero(r.x[k:2 * k] > .5)[0]
        null = np.linalg.svd(P[on])[2][np.linalg.matrix_rank(P[on], tol=1e-7):]
        if len(null) == 4:
            v = r.x[on]
            return (N[on], v, float(abs(v @ P[on] + r.x[2 * k] * tr).max()), float(r.x[2 * k])), f"wishes {round(float(r.x[2 * k + 1:].sum()))} of {nz}, bound {-r.mip_dual_bound:.1f}"
        q = np.linalg.qr(s.D.T)[0]                                       # a further force is left: ask for a field that feels it
        extra = np.linalg.svd(null - null @ q @ q.T)[2][0]
        lc([[(k + x, 1) for x in range(k) if abs(P[x] @ extra) > 1e-7]], 1, np.inf)
    return None, "time"


def light(s, z, on, rng):
    """fields with weights z and those combinations that get no mass from a three-field term with one value on"""
    ons, A, B = set(on.tolist()), [a for a in s.sel(z) for _ in range(s.s.m[a])], [a for a in s.sel([-x for x in z]) for _ in range(s.s.m[a])]
    M = np.array([[rng.uniform(.5, 1.5) if ons & set(s.third(a, b)) else 0. for b in B] for a in A]).reshape(len(A), len(B))
    u, sv, _ = np.linalg.svd(M)
    r = int((sv > 1e-9).sum())
    return A, len(B), r, u[:, r:]


TERMS = (("up     Q u Hu", (1, 0, 1, 1), (-1, 0, 0, -4), (0, 0, -1, 3)), ("down   Q d Hd", (1, 0, -1, 1), (-1, 0, 0, 2), (0, 0, 1, -3)), ("lepton e L Hd", (0, 0, 0, 6), (0, 0, -1, -3), (0, 0, 1, -3)))


def point(path, i, tl, save=None):
    """a point where every pair of Q and of u is heavy at first order; with tl > 0 also as many d, L, e pairs as possible, the plane Higgs of the top kept light"""
    s, _ = pickle.load(open(path + ".list", "rb"))[i]
    t0, best = time.time(), None
    def neutral(z, b, ban):
        return sorted({c for a in s.sel(z) for c in s.third(a, b)} - ban)
    for h in [a for a in s.sel((0, 0, 1, 3)) if s.U[a] and (s.w[a] == s.w1[a]).all()]:
        ban = {c for b in s.sel((0, 0, -1, -3)) for c in s.third(h, b)}
        want = [neutral(KIND[k], b, ban) for k in "Qu" for b in s.sel([-x for x in KIND[k]])]
        wish = [q for k in "deL" for b in s.sel([-x for x in KIND[k]]) for q in [neutral(KIND[k], b, ban)] * int(s.s.m[b]) if q]
        r, msg = solve(s, want, wish if tl else [], ban, tl or 8)
        print("== string", i, "reading", "AB"[s.six], s.s.name(), "; Higgs kept light:", s.tag(h), ";", msg, flush=True)
        if r is None:
            continue
        on, v, err, xi = r
        rng = np.random.default_rng(3)
        n = {k: light(s, KIND[k], on, rng) for k in KIND}
        top = [1 for a in s.sel((1, 0, 1, 1)) for b in s.sel((-1, 0, 0, -4)) for g in s.third(a, b) if g in s.sel((0, 0, -1, 3)) and s.tag(g) == s.tag(h)]
        assert len(top) == 1
        print("   fields on", len(on), "; D for 22 charges", f"{err:.0e}", "; rank left", 22 - np.linalg.matrix_rank(s.s.X[on]), "; terms with two of them", sum(len(s.third(a, b)) for a in on for b in on if a <= b),
              "; joins", dict(C((s.s.nm[a], "colour" if s.w1[a, :2].any() else "weak") for a in on if s.w1[a, :3].any())))
        print("   light and mirrors left at first order:", {k: (x[3].shape[1], x[1] - x[2]) for k, x in n.items()})
        for k in "Qu":
            p = C()
            for a, x in zip(n[k][0], (n[k][3]**2).sum(1), strict=True):
                p[s.tag(a)] += float(x)
            print("     light", k, ":", {a: round(x, 2) for a, x in p.items() if x > .005})
        got = {}
        for name, x, y, g in TERMS:
            (A, _, _, NA), (B, _, _, NB), (G, _, _, NG) = (light(s, z, on, np.random.default_rng(3)) for z in (x, y, g))
            for j, c in enumerate(G):
                T = np.array([[float(c in s.third(a, b)) for b in B] for a in A])
                f = float((NG[j]**2).sum())
                q = np.linalg.svd(NA.T @ T @ NB)[1] if T.any() else np.zeros(1)
                if f > .005 and (q > .005).any():
                    got.setdefault(name, []).append((s.tag(c), "light part", round(f, 2), "masses", np.round(q[q > .005], 2).tolist(), "from", [(s.tag(A[a]), s.tag(B[b])) for a, b in zip(*np.nonzero(T), strict=True)]))
            print("    ", name, ":", NG.shape[1], "light doublets of this kind; those that give a mass:")
            for q in got.get(name, []):
                print("        ", *q)
        mine = [q for q in got.get(TERMS[0][0], []) if q[0] == s.tag(h)]
        print("   ==> the Higgs kept light gives a mass to", len(mine[0][4]) if mine else 0, "up quark; plane Higgs of copy 1 that do:", sum(q[0].startswith("U") and q[0].endswith("/1") for q in got.get(TERMS[0][0], [])))
        best = {"string": i, "label": [int(x) for x in s.lab], "forces": s.s.name(), "V1_18": [x.tolist() for x in s.V1], "V2_18": [x.tolist() for x in s.s.V2], "phase": s.t,
                "on": [[s.s.nm[a], s.s.raw[a].tolist(), round(float(x), 6)] for a, x in zip(on, v, strict=True)], "D": err}
        if mine:
            break
    print("   seconds", round(time.time() - t0))
    if save and best:
        import json
        json.dump(best, open(save, "w"), indent=0)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "point":
        point(a[1], int(a[2]), float(a[3]), *a[4:])
    else:
        {"two": two, "rule": rule, "show": show}[a[0]](*a[1:])
