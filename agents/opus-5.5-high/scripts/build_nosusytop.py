# ruff: noqa: E501, E741
r"""build-nosusytop: one heavy top without superpartners (report build-nosusytop.md)

A string of build_planefam (left E8 x E8 x E6, right-only turns t and w of order three) divided also by  s = (-1)^F x exp(2 pi i d.P),  d = half a lattice vector.
s = 0 sectors: the supersymmetric fields, of which s keeps the FERMION if the lattice parity is odd and the SCALAR if it is even.
s = 1 sectors: left vectors of L* + V_g + d; the right movers change class, so only fermions of the opposite hand are massless; the only possible tachyons are listed in `tachyons`.
Units: shifts 1/18, d in 1/4, vectors 1/108.

parity            : by hand, checked: which members of the 27 of E6 are odd when Q and u are odd
m50               : control, M50 at the E6 point of its torus (896 Weyl fermions, 630 + 135 + 135 scalars counted with their conjugates)
level1 LIST.pkl   : the 27 strings of build_planefam, all d of the class
two STR.json      : string 17 of build_onetop, all d of the class
"""
import collections
import functools
import itertools
import json
import pickle
import sys
import time

import numpy as np
from build_planefam import BASE, CT, G2, KIND, NAME, R6, ROOTS, SEC, SM, V1A, WW, E, F, Y0, forces, orbits, orth

C = collections.Counter
NAMES = {v: k for k, v in NAME.items()}


@functools.lru_cache(maxsize=4000)
def _near(v, norm36):
    """E8 + v/36 up to norm36/36, units 1/36"""
    cap, out = 36 * norm36, []
    for half in (0, 18):
        P, n, s = np.zeros((1, 0), int), np.zeros(1, int), np.zeros(1, int)
        for i in range(8):
            c = round((half + v[i]) / 36)
            k = np.arange(-3, 4) - c
            y = 36 * k + half + v[i]
            k, y = k[y * y <= cap], y[y * y <= cap]
            a, b = np.nonzero(n[:, None] + (y * y)[None] <= cap)
            P, s, n = np.c_[P[a], y[b]], s[a] + k[b], n[a] + y[b] ** 2
        out.append(P[s % 2 == 0])
    return np.vstack(out)


@functools.lru_cache(maxsize=4000)
def block(v, six, norm36=72):
    """block lattice* + v/36: vectors in 1/108, class in E6*/E6"""
    if not six:
        P = 3 * _near(v, norm36)
        return P, np.zeros(len(P), int)
    P = _near(v, norm36 + 25)                                            # + 2/3 and a little
    a = P @ F.T // 36
    P = 3 * P - 36 * (a @ G2 @ F)
    P, i = np.unique(P, axis=0, return_index=True)
    ok = 36 * (P**2).sum(1) <= norm36 * 108**2
    return P[ok], (a[i] @ [1, 2] % 3)[ok]


def sector(g, d, V1, V2, norm36=72):
    """all left vectors of L* + g + d with this norm: (P [n, 3, 8], class)"""
    B = [block(tuple((2 * g[b] + 9 * d[b]).tolist()), b == 2, norm36) for b in range(3)]
    n = [36 * (p**2).sum(1) for p, _ in B]
    cap = norm36 * 108**2
    P, c, m = B[0][0][:, None], B[0][1], n[0]
    for b in (1, 2):
        o = np.argsort(n[b], kind="stable")
        Q, q, k = B[b][0][o], B[b][1][o], n[b][o]
        if b == 1:
            low = n[2].min() if len(n[2]) else cap + 1
            i, j = np.nonzero(m[:, None] + k[None] + low <= cap)
        else:
            i, j = np.nonzero(m[:, None] + k[None] == cap)
        P, c, m = np.concatenate([P[i], Q[j][:, None]], 1), c[i] + q[j], m[i] + k[j]
    return P, c


def dot(a, b):
    return sum(int(x @ y) for x, y in zip(a, b, strict=True))


class NoSusy:
    """fields: name, multiplicity, X (22 orthonormal charges, left-handed or scalar), raw, sector, s"""

    def __init__(self, V1, V2, tor, d):
        self.V1, self.V2, self.t, self.d = V1, V2, tor, d
        fer, sca, tach = [], [], []

        def idx(P, g, h):
            """3 [4 P.V_h - V_g.V_h / 2] modulo 3"""
            S = sum(P[:, b] @ h[b] for b in range(3)) - 3 * dot(g, h)
            assert (S % 162 == 0).all()
            return S // 162 % 3

        def parity(P):
            x = sum(P[:, b] @ d[b] for b in range(3))
            assert (x % 72 == 0).all()
            return x // 72 % 2 == 1
        O = [0 * v for v in V1]
        for s in (0, 1):
            dd = d if s else O
            sg = -1 if s else 1

            def put(nm, P, hand, m, s=s):
                """hand +1: as in the supersymmetric code (field charges -P, sector -SEC)"""
                odd = np.ones(len(P), bool) if s else parity(P)
                for p, h, k, o in zip(P, hand, m, odd, strict=True):
                    if k:
                        z = SEC.get(nm, (0, 0))
                        f = (nm, int(k), (-h * p).astype(int), tuple((-h * x) % 3 for x in z), s)
                        (fer if o else sca).append(f)
            # untwisted
            if s:
                P, c = sector(O, dd, V1, V2)
                P = P[c == 0]
            else:
                R = [108 // 2 * (ROOTS if b < 2 else R6) for b in range(3)]
                P = np.concatenate([np.stack([R[b] if x == b else np.zeros_like(R[b]) for x in range(3)], 1) for b in range(3)])
            a, b_ = idx(P, O, V1), idx(P, O, V2)
            on = a == 1
            put("U", P[on], np.full(on.sum(), sg), np.ones(on.sum(), int))
            z = (a == 0) & (b_ == 0)
            if s:
                fer += [("G", 1, p, (0, 0), 1) for p in P[z]]
            else:
                o = parity(P[z])
                fer += [("G", 1, p, (0, 0), 0) for p in P[z][o]]
                self.gauge = P[z][~o]
            # one third of a turn in the three planes
            P, c = sector(V1, dd, V1, V2)
            m = np.where(c % 3 > 0, 1, 3 * ((idx(P, V1, V2) + tor) % 3 == 0))
            put("t", P, np.full(len(P), sg), m)
            # one plane still
            for a in range(3):
                g = [V2[b] + a * V1[b] for b in range(3)]
                P, c = sector(g, dd, V1, V2)
                q = (idx(P, g, V1) - tor) % 3
                put("w" + "t" * a, P, np.where(q == 1, sg, -sg), (q > 0).astype(int))
                if s:
                    P, c = sector(g, dd, V1, V2, 60)                     # norm 5/3 against the right state of energy -1/6
                    tach += [("w" + "t" * a, p) for p in P[(idx(P, g, V1) - tor) % 3 == 0]]
            if s:
                P, c = sector(O, dd, V1, V2, 36)
                tach += [("U", p) for p in P[(c == 0) & (idx(P, O, V1) == 0) & (idx(P, O, V2) == 0)]]
        self.tachyons = tach
        self.f, self.b = self.pack(fer), self.pack(sca)
        self.roots = self.charges(self.gauge)

    @staticmethod
    def charges(P):
        return orth(sum(P[:, b] @ CT[b].T for b in range(3)) / 108) if len(P) else np.zeros((0, 22))

    def pack(self, L):
        L = [(k, v) for k, v in C((n, tuple(p.ravel().tolist()), z, s) for n, m, p, z, s in L for _ in range(m)).items()]
        o = type("Fields", (), {})()
        o.nm, o.m, o.s = [k[0] for k, _ in L], np.array([v for _, v in L]), np.array([k[3] for k, _ in L])
        o.raw, o.sec = np.array([k[1] for k, _ in L]).reshape(len(L), 3, 8), np.array([k[2] for k, _ in L]).reshape(-1, 2)
        o.X = self.charges(o.raw)
        w = [sum(o.raw[:, b] @ V[b] for b in range(3)) for V in (self.V1, self.V2)]
        o.ph = np.stack([x // 162 % 3 if len(x) else x for x in w], 1)   # only used for unturned fields (thirds, times 4)
        return o

    def anomaly(self):
        X, m = self.f.X, self.f.m.astype(float)
        Q3, tr, d = np.einsum("a,ai,aj,ak->ijk", m, X, X, X, optimize=True), m @ X, np.eye(22)
        S = np.einsum("i,jk->ijk", tr, d) + np.einsum("j,ik->ijk", tr, d) + np.einsum("k,ij->ijk", tr, d)
        c = (Q3 * S).sum() / (S * S).sum() if abs(S).max() > 1e-9 else 0
        return float(abs(Q3 - c * S).max()), float(np.linalg.norm(tr))

    def name(self):
        out = []
        for b in range(3):
            R = self.gauge[:, b][self.gauge[:, b].any(1)] // 54
            out.append(forces(R))
        return " | ".join(out)


def content(o, D, mask=None):
    c = C()
    for i, (a, m) in enumerate(zip(np.round(o.X @ D.T).astype(int).tolist(), o.m.tolist(), strict=True)):
        if mask is None or mask[i]:
            c[tuple(a)] += m
    return c


def short(c):
    return {NAMES.get(a, a): n for a, n in sorted(c.items()) if min(a[:3]) >= 0}


def net(c):
    n = {a: m - c[a[1], a[0], a[2], -a[3]] for a, m in c.items() if min(a[:3]) >= 0}
    return {NAMES.get(a, a): m for a, m in n.items() if m > 0}


FAM = {k: 3 for k in KIND}


def loose(c):
    return sum(m for a, m in c.items() if (a[3] + 2 * (a[0] + 2 * a[1]) + 3 * a[2]) % 6)


def halves(six=False):
    """representatives of lattice / 2 lattice, units 1/2 (d = this / 2, so units 1/4 for d), shortest in their class"""
    R = R6 if six else ROOTS
    pos = {tuple(p) for p in R if tuple(p) > (0,) * 8}
    B = np.array([p for p in pos if not any(tuple(np.array(p) - q) in pos for q in map(np.array, pos))])
    out = []
    for k in itertools.product(range(2), repeat=len(B)):
        v = np.array(k) @ B
        while True:
            U = v + 2 * R
            n = (U * U).sum(1)
            i = n.argmin()
            if n[i] >= v @ v:
                break
            v = U[i]
        out.append(v)
    return out                                                           # norm of d = v.v / 16


def classes(v1, v2, six, fixed=None):
    """d of one block up to the reflections that keep V1 and V2 (and the rows of `fixed`): (d, norm)"""
    R, H = R6 if six else ROOTS, halves(six)
    if fixed is not None:
        H = [h for h in H if (h @ (np.array(fixed) * 2).T % 8 == 0).all()]
    G = R[((R @ v1) % 36 == 0) & ((R @ v2) % 36 == 0)]
    if fixed is not None:
        G = G[(G @ np.array(fixed).T == 0).all(1)]

    def key(x):
        return tuple((R @ x // 4 % 2).tolist())
    left, out = {key(h): h for h in H}, []
    while left:
        todo = [left.pop(next(iter(left)))]
        out.append(todo[0])
        while todo:
            x = todo.pop()
            for r in G:
                y = x - (x @ r) // 4 * r
                k = key(y)
                if k in left:
                    todo.append(y)
                    del left[k]
    return [(x, int(x @ x) / 16) for x in out]


def parity_():
    """the 248 of E8 in (colour, weak, 6Y, family): parity of each member for every d that keeps colour, weak and family SU(3) and has Q and u odd"""
    fix = [*SM[:3], *F]
    for d in halves():
        if any(d @ (2 * f) % 8 for f in fix):
            continue
        odd = {}
        for r in ROOTS:
            w, f = tuple((r @ SM.T // 2).tolist()), int(r[5:].sum())
            lab = tuple((F @ r // 2).tolist())
            if lab in ((0, 1), (1, -1), (-1, 0)) and min(w[:3]) >= 0:
                odd.setdefault((NAMES.get(w, w), f), set()).add(int(r @ d) // 4 % 2)
        o = {k: v.copy().pop() for k, v in odd.items()}
        assert all(len(v) == 1 for v in odd.values())
        if o:
            print("d norm", d @ d / 16, "; roots left", int(((ROOTS @ d) % 8 == 0).sum()), "; odd (fermions):", sorted(k[0] for k, v in o.items() if v), "; even (scalars):", sorted(k[0] for k, v in o.items() if not v))


def m50():
    v = np.array([6, 6, 6, 6, 6, 6, 0, 0])
    d = np.array([0, 0, 0, 0, 0, 0, 0, 4])
    z = next(x for x in (np.array(k) @ np.array([E[i] - E[i + 1] for i in range(4)] + [np.ones(8, int)]) * 6 for k in itertools.product(range(3), repeat=5)) if len(R6[(R6 @ x) % 36 == 0]) == 18)
    for sgn in (1, -1):
        V, O, D = [v, sgn * v, z], [0 * v] * 3, [d, d, 0 * d]
        f, b = C(), C()
        for s in (0, 1):
            dd = D if s else O
            if s:
                P, c = sector(O, dd, V, O)
                P = P[c == 0]
            else:
                R = [54 * (ROOTS if x < 2 else R6) for x in range(3)]
                P = np.concatenate([np.stack([R[x] if x == y else 0 * R[x] for y in range(3)], 1) for x in range(3)])
            q = sum(P[:, x] @ V[x] for x in range(3)) // 162 % 3
            odd = sum(P[:, x] @ D[x] for x in range(3)) // 72 % 2 == 1 if not s else np.ones(len(P), bool)
            f["U", s] += 3 * int((odd & (q == 1)).sum())
            f["G", s] += int((odd & (q == 0)).sum())
            b["U"] += 3 * int((~odd & (q == 1)).sum())
            if dot(V, V) % 216:
                break
            P, _ = sector(V, dd, V, O)
            odd = sum(P[:, x] @ D[x] for x in range(3)) // 72 % 2 == 1 if not s else np.ones(len(P), bool)
            f["t", s] += 3 * int(odd.sum())
            b["t"] += 3 * int((~odd).sum())
        else:
            print("M50 at the E6 point: Weyl fermions", sum(f.values()), dict(f), "; complex scalars", dict(b))


def flat(st, Y, base=BASE):
    """D = 0 for the 22 charges with the massless neutral SCALARS that are left: (rank left, roots left) or None"""
    from scipy.optimize import linprog
    tr = st.f.m @ st.f.X
    P = st.b.X[(abs(st.b.X @ np.vstack([base, Y]).T) < 1e-7).all(1)]
    k, an = len(P), np.linalg.norm(tr) > 1e-6
    r = linprog(np.r_[np.zeros(k + 1), -np.ones(k)], A_ub=np.hstack([-np.eye(k), np.zeros((k, 1)), np.eye(k)]), b_ub=np.zeros(k),
                A_eq=np.hstack([P.T, tr[:, None], np.zeros((22, k))]), b_eq=np.zeros(22), bounds=[(0, None)] * k + [(None, None) if an else (0, 0)] + [(0, 1)] * k, method="highs")
    if r.status:
        return None
    Q = P[r.x[k + 1:] > .5]
    return 22 - int(np.linalg.matrix_rank(Q, tol=1e-6)), int((abs(st.roots @ Q.T) < 1e-7).all(1).sum()), len(Q)


def tops(st, D, first=8):
    """first-order up masses: for each unturned Higgs component of copy 1, the pairs (Q, u) of unturned fermions it joins"""
    f, b = st.f, st.b
    W, B = np.round(f.X @ D.T).astype(int), np.round(b.X @ D.T).astype(int)
    key = collections.defaultdict(list)
    for i, r in enumerate(f.raw.reshape(len(f.nm), -1).tolist()):
        if f.s[i] == 0 and f.nm[i] == "U":
            key[tuple(r)].append(i)
    out = C()
    for x, y, g, nm in (((1, 0, 1, 1), (-1, 0, 0, -4), (0, 0, -1, 3), "up"), ((1, 0, -1, 1), (-1, 0, 0, 2), (0, 0, 1, -3), "down"), ((0, 0, 0, 6), (0, 0, -1, -3), (0, 0, 1, -3), "lepton")):
        for h in np.nonzero((B == g).all(1))[0]:
            if b.nm[h] == "U" and np.abs(b.X[h, first:]).max() < 1e-9:
                n = 0
                for a in np.nonzero((W == x).all(1))[0]:
                    if f.s[a] == 0 and f.nm[a] == "U":
                        for c in key[tuple((-b.raw[h] - f.raw[a]).ravel().tolist())]:
                            n += tuple(W[c]) == y and len({int(b.ph[h, 1]), int(f.ph[a, 1]), int(f.ph[c, 1])}) == 3
                out[nm, n] += 1
    return dict(out)


def ds(V1, V2, copy2=None):
    """the class: first block, R-parity with Q and u odd; other blocks any d that keeps copy 2; total norm 2 or 3 (whole: levels match; 1: tachyon of the unturned sector)"""
    qu = np.array([r for r in ROOTS for k in "Qu" if (r @ SM.T == 2 * np.array(KIND[k])).all() and (F @ r).any()])      # three families of each
    assert len(qu) == 6
    c = [classes(V1[b], V2[b], b == 2, SM[:3] if b == 0 or b == copy2 else None) for b in range(3)]
    A = [(d, n) for d, n in c[0] if (qu @ d % 8 == 4).all()]
    return [(a[0], b[0], g[0]) for a in A for b in c[1] for g in c[2] if a[1] + b[1] + g[1] in (2, 3)], [len(A), len(c[1]), len(c[2])]


def study(V1, V2, t, Y, D, copy2=None, verbose=False):
    L, n = ds(V1, V2, copy2)
    seen = {}
    for d in L:
        st = NoSusy(V1, V2, t, d)
        cf, cb = content(st.f, D), content(st.b, D)
        k = (st.name(), tuple(sorted(cf.items())), tuple(sorted(cb.items())), len(st.tachyons))
        if k in seen:
            seen[k][1] += 1
        else:
            seen[k] = [st, 1]
    return L, n, seen


def level1(path):
    t0, tot = time.time(), C()
    for i, (lab, V1, V2, t, h, nm, _) in enumerate(pickle.load(open(path, "rb"))):
        Y = Y0 + h
        D = np.vstack([BASE, 6 * Y])
        L, n, seen = study(V1, V2, t, Y, D)
        row = C()
        for st, _ in seen.values():
            cf = content(st.f, D)
            assert st.anomaly()[0] < 1e-9
            k = (net(cf) == FAM and all(net(cf).values()), loose(cf) + loose(content(st.b, D)) == 0, not st.tachyons)
            row[k] += 1
        tot += row
        print(i, nm, "; choices", n, len(L), "; spectra", len(seen), "; (three clean families, whole charges, no tachyon):", dict(row), "; s", round(time.time() - t0), flush=True)
    print("total", dict(tot))


def two(path):
    import build_onetop as O
    q = json.load(open(path))
    V1, V2 = [np.array(x) for x in q["V1_18"]], [np.array(x) for x in q["V2_18"]]
    D = O.GEN1 + O.gen2(True)
    L, n, seen = study(V1, V2, q["phase"], D[3] / 6, D, 2)
    print("string 17:", q["forces"], "; choices per block", n, "; d tried", len(L), "; different spectra", len(seen))
    for j, (st, m) in enumerate(sorted(seen.values(), key=lambda z: (len(z[0].tachyons), z[0].name()))):
        cf, cb = content(st.f, D), content(st.b, D)
        print(j, "x", m, "norms", [int(x @ x) / 16 for x in st.d], st.name(), "| cubic sums %.0e trace %.2f" % st.anomaly(), "| tachyons", len(st.tachyons), "| net", net(cf), "loose", loose(cf), loose(cb), "| D = 0", flat(st, D[3] / 6, D[:3]), "| tops", tops(st, D))


if __name__ == "__main__":
    a = sys.argv[1:]
    {"parity": parity_, "m50": m50, "level1": level1, "two": two}[a[0]](*a[1:])
