# ruff: noqa: E501, E741
r"""build-nosusytop: one heavy top without superpartners (report build-nosusytop.md)

A string of build_planefam (left E8 x E8 x E6, right-only turns t and w of order three) divided also by  s = (-1)^F x exp(2 pi i d.P),  d = half a lattice vector.
s = 0 sectors: the supersymmetric fields, of which s keeps the FERMION if the lattice parity is odd and the SCALAR if it is even.
s = 1 sectors: left vectors of L* + V_g + d; the right movers change class, so only fermions of the opposite hand are massless; the only possible tachyons are listed in `tachyons`.
Units: shifts 1/18, d in 1/4, vectors 1/108.

right             : right-moving states and their phases
best LIST A B ..  : the survivors kept by survey
point LIST N SECONDS F|- A .. : survivor N (- : cubic terms not asked): D = 0 for the whole group with the scalars that are left, masses at first order
parity            : by hand, checked: which members of the 27 of E6 are odd when Q and u are odd
m50               : control, M50 at the E6 point of its torus (896 Weyl fermions, 630 + 135 + 135 scalars counted with their conjugates)
survey LIST A B   : groups A to B - 1 of the stored strings of build_planefam (27 with one copy) or build_onetop (25 with two copies), all d of the class
"""
import collections
import functools
import itertools
import pickle
import sys
import time

import numpy as np
from build_planefam import BASE, CT, G2, KIND, NAME, R6, ROOTS, SEC, SM, W27, Y0, E, F, forces, orth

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
    return _sector(tuple(tuple((2 * g[b] + 9 * d[b]).tolist()) for b in range(3)), norm36)


@functools.lru_cache(maxsize=60)
def _sector(gd, norm36):
    B = [block(gd[b], b == 2, norm36) for b in range(3)]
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

            def put(nm, P, hand, m, s=s, fer=fer, sca=sca):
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


def strings(path):
    """strings of a stored list (build_planefam simple: one copy; build_onetop show: two copies), those that differ only in Y together"""
    import __main__
    try:
        import build_onetop as O
        __main__.Two = O.Two                                             # the list was stored by build_onetop as a main program
    except ImportError:
        pass                                                             # only needed for the list with two copies
    out = {}
    for i, x in enumerate(pickle.load(open(path, "rb"))):
        if isinstance(x[0], tuple):
            _, V1, V2, t, h, nm, _ = x
            copy2, D = None, np.vstack([BASE, 6 * (Y0 + h)])
        else:
            s = x[0]
            V1, V2, t, nm, copy2, D = s.V1, s.s.V2, s.t, s.s.name(), 2 if s.six else 1, s.D
        out.setdefault(str((V1, V2, t)), (V1, V2, t, nm, copy2, []))[-1].append((i, D))
    return list(out.values())


def survey(path, first, last):
    """groups first..last-1 of the list, all d of the class; keeps the spectra with three clean families or without tachyon"""
    t0, keep = time.time(), []
    for V1, V2, t, nm, copy2, read in strings(path)[int(first):int(last)]:
        L, n = ds(V1, V2, copy2)
        seen, rows, worst = set(), {i: C() for i, _ in read}, 0
        for d in L:
            st = NoSusy(V1, V2, t, d)
            worst = max(worst, st.anomaly()[0])
            for i, D in read:
                cf, cb = content(st.f, D), content(st.b, D)
                k = (i, st.name(), tuple(sorted(cf.items())), tuple(sorted(cb.items())), len(st.tachyons))
                if k in seen:
                    continue
                seen.add(k)
                nf, whole = net(cf), loose(cf) + loose(cb) == 0
                fam = nf == FAM
                rows[i]["three" if fam else "complete" if set(nf) == set(KIND) and len(set(nf.values())) == 1 else "none" if not nf else "other", "whole" if whole else "loose", "tachyon" if st.tachyons else "no tachyon"] += 1
                up = {k[1] for k in tops(st, D) if k[0] == "up"}
                rows[i]["one up mass for each plane Higgs", up == {1}] += 1
                if fam or not st.tachyons:
                    keep.append((i, d, t, V1, V2, D, fam, whole, len(st.tachyons), nf))
        print(nm, "; choices per block", n, "; d", len(L), f"; worst cubic sum {worst:.0e}", "; s", round(time.time() - t0))
        for i, r in rows.items():
            print("  ", i, "spectra", sum(v for k, v in r.items() if len(k) == 3), dict(r), flush=True)
    pickle.dump(keep, open(f"{path}.keep{first}", "wb"))


def right():
    """the right-moving states by hand made explicit: class, helicity, energy and 4 (r.phi_t - phi_g.phi_t / 2) in thirds, in the sectors 1, t, w, wt, wtt"""
    from fractions import Fraction as Q
    ft, fw = (Q(0), Q(1, 3), Q(1, 3), Q(-2, 3)), (Q(0), Q(0), Q(1, 3), Q(-1, 3))
    for nm, a, b in (("1", 0, 0), ("t", 1, 0), ("w", 0, 1), ("wt", 1, 1), ("wtt", 2, 1)):
        ph = [a * x + b * y for x, y in zip(ft, fw, strict=True)]
        c = sum((x % 1) * (1 - x % 1) for x in ph) / 2
        for cl in "VSOC":
            out = C()
            for r in itertools.product(*[[Q(k) + (Q(1, 2) if cl in "SC" else 0) - round(x) for k in range(-2, 3)] for x in ph]):
                m = sum(1 for x in r if x == int(x)) and sum(r) % 2 if cl in "VO" else (sum(r) + 2) % 2     # S: sum even (contains the gravitino 1/2, 1/2, 1/2, 1/2)
                if m != {"V": 1, "O": 0, "S": 0, "C": 1}[cl]:
                    continue
                v = [x + y for x, y in zip(r, ph, strict=True)]
                en = sum(x * x for x in v) / 2 - Q(1, 2) + c
                if en <= 0:
                    k = [4 * (sum(x * y for x, y in zip(v, h, strict=True)) - sum(x * y for x, y in zip(ph, h, strict=True)) / 2) * 3 % 3 for h in (ft, fw)]
                    out[str(en), {Q(1, 2): "+", Q(-1, 2): "-"}.get(v[0], "scalar" if v[0] == 0 else "vector"), str(k[0]), str(k[1])] += 1
            print("sector", nm, "class", cl, "; (energy, helicity, phase of t, phase of w, in thirds): number", dict(out))


def best(path, *files):
    """the three-family tachyon-free ones: forces, fields, D = 0; one line per spectrum"""
    n = 0
    for f in files:
        for i, d, t, V1, V2, D, fam, whole, tach, _ in pickle.load(open(path + ".keep" + f, "rb")):
            if fam and not tach and whole:
                st = NoSusy(V1, V2, t, d)
                same = [len(NoSusy(V1, [x + y for x, y in zip(V1, V2, strict=True)], u, d).tachyons) for u in range(3)]
                base = D[:3]
                print(n, "string", i, "norms", [int(x @ x) / 16 for x in d], st.name(), "; k_Y", round(float(D[3] @ D[3]) / 18, 3), "; tachyons with t w for w, three phases", same, "; D = 0 (rank, roots left, fields on)", flat(st, D[3] / 6, base),
                      "\n    fermions", short(content(st.f, D)), "\n    of them from s = 1", short(content(st.f, D, st.f.s == 1)), "\n    scalars", short(content(st.b, D)), "\n    first-order masses", tops(st, D), "; Weyl", int(st.f.m.sum()), "complex scalars", int(st.b.m.sum()), "vectors", len(st.roots) + 22)
                n += 1


class Terms:
    """three-field terms at tree level.  s = 0 fields keep the couplings of the supersymmetric string; two s = 1 fermions take the conjugate scalar.
    Copies (build-phase3, 31 Dec 2026): three turned fields of class t couple only through three different copies.  A field of E6* class 1 or 2 is one copy, told apart by the phase of w (`turn`);
    a field of class 0 has the three together and couples with eps_abc (`block`).  COPIES = False gives back the rule used before"""
    COPIES = True

    def __init__(self, st):
        self.st, self.key = st, collections.defaultdict(list)
        self.rb, self.rf = [o.raw.reshape(len(o.nm), -1) for o in (st.b, st.f)]
        for c, x in enumerate(self.rb.tolist()):
            self.key[tuple(x)].append(c)
        self.turn = {id(o): self.copy(o) for o in (st.f, st.b)}

    def copy(self, o):
        """for the fields of class t: (E6* class, phase of w in thirds); compare only fields with the same label s"""
        V1, V2, d, out = self.st.V1, self.st.V2, self.st.d, {}
        for i in (i for i, x in enumerate(o.nm) if x == "t"):
            p = (1 if o.s[i] else -1) * o.raw[i] / 108
            c = 3 * (p[2] - V1[2] / 18 - o.s[i] * d[2] / 4) @ (W27[0] / 54)
            assert abs(c - round(c)) < 1e-6
            out[i] = round(c) % 3, round(3 * (sum(p[b] @ V2[b] for b in range(3)) / 18 - dot(V1, V2) / 648), 3) % 3
        return out

    def eps(self, a, b, c):
        """fermions a, b and scalar c of class t with three copies each"""
        return all(o.nm[i] == "t" and self.turn[id(o)][i][0] == 0 for o, i in ((self.st.f, a), (self.st.f, b), (self.st.b, c)))

    def block(self, a, b, on, rng, val):
        """mass matrix of the copies of a and b at first order with free sizes; val keeps the values of the three copies of each scalar; None if there is no term"""
        L = [c for c in self.mass(a, b) if c in on]
        if not L:
            return None
        M = np.zeros((self.st.f.m[a], self.st.f.m[b]))
        for c in L:
            if self.COPIES and self.eps(a, b, c):
                x, y, z = val.setdefault(c, rng.normal(size=3))
                M += rng.normal() * np.array([[0, z, -y], [-z, 0, x], [y, -x, 0]])
            else:
                M += rng.normal(size=M.shape)
        return M

    def ok(self, L):
        """L: (fields, index, sign of the sector)"""
        if (sum(z * o.sec[i] for o, i, z in L) % 3).any():
            return False
        u = [(o, i) for o, i, _ in L if o.nm[i] == "U"]
        if len(u) == 3:
            return len({int(o.ph[i, 1]) * z % 3 for (o, i), (_, _, z) in zip(u, L, strict=True)}) == 3
        if len(u) == 1:
            o, i, _ = next(x for x in L if x[0].nm[x[1]] != "U")
            return o.sec[i] @ u[0][0].ph[u[0][1]] % 3 == 0
        if self.COPIES and all(o.nm[i] == "t" for o, i, _ in L):
            (k, x), (_, y) = (self.turn[id(o)][i] for o, i, _ in L[:2])   # the first two have the same label s
            return k == 0 or abs(x - y) > .1
        return True

    def scalars(self, a, b):
        B = self.st.b
        return [c for c in self.key.get(tuple((-self.rb[a] - self.rb[b]).tolist()), []) if self.ok([(B, a, 1), (B, b, 1), (B, c, 1)])]

    def mass(self, a, b):
        """scalars whose value joins the fermions a and b"""
        f, B = self.st.f, self.st.b
        g = (f.nm[a] == "G") + (f.nm[b] == "G")
        if f.s[a] != f.s[b] or g == 2:
            return []
        z = 1 if (f.s[a] == 0) == (g == 0) else -1                       # +1: the scalar itself, -1: its conjugate
        out = self.key.get(tuple((-z * (self.rf[a] + self.rf[b])).tolist()), [])
        if g:
            i = b if f.nm[a] == "G" else a
            return [c for c in out if f.nm[i] == B.nm[c] and ((f.sec[i] + z * B.sec[c]) % 3 == 0).all()]
        return [c for c in out if self.ok([(f, a, 1), (f, b, 1), (B, c, z)])]


def solve(st, D, tl=20, cubic=True):
    """as `vacuum` of build_planefam, with the scalars that are left: D = 0 for the whole group and no cubic term with two or three of the values"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_matrix
    T, b, X = Terms(st), st.b, st.b.X
    N = [a for a in np.nonzero((np.abs(X @ D.T) < 1e-7).all(1))[0] if not (cubic and T.scalars(a, a))]
    P, K, rk = X[N], len(N), {tuple(r) for r in np.round(st.roots, 3).tolist()}
    q3 = np.linalg.qr(D[:3].T)[0]
    out = [r for r in st.roots if np.abs(r - q3 @ (q3.T @ r)).max() > 1e-7]
    assert len(st.roots) - len(out) == 8
    E2 = [(x, y) for x in range(K) for y in range(x + 1, K) if (cubic and T.scalars(N[x], N[y])) or (b.nm[N[x]] == b.nm[N[y]] and min(b.m[N[x]], b.m[N[y]]) < 2 and tuple(np.round(P[x] - P[y], 3).tolist()) in rk)]
    cov, tr, rng = [(abs(P @ r) > 1e-7).astype(float) for r in out], st.f.m @ st.f.X, np.random.default_rng(7)
    A = csr_matrix((np.ones(2 * len(E2)), (np.repeat(np.arange(len(E2)), 2), K + np.array(E2, int).ravel())), shape=(len(E2), 2 * K + 1))
    I, O, an, t0, msg = np.eye(K), np.zeros((K, 1)), np.linalg.norm(tr) > 1e-6, time.time(), "time"
    for sg in (1, -1):                                                   # the sign of the one-loop term of the anomalous force is not fixed by supersymmetry: both
        cv = list(cov)
        while time.time() - t0 < tl * (1 if sg == 1 else 2):
            r = milp(np.r_[np.zeros(K), rng.random(K) - .35, 0], integrality=np.r_[np.zeros(K), np.ones(K), 0], options={"time_limit": tl / 2, "mip_rel_gap": .9},
                     bounds=Bounds(np.r_[np.zeros(2 * K), 1e-3 * an], np.r_[np.ones(2 * K), 1. * an]),
                     constraints=[LinearConstraint(A, -np.inf, 1), LinearConstraint(np.hstack([P.T, np.zeros((22, K)), sg * tr[:, None]]), 0, 0), LinearConstraint(np.hstack([I, -I, O]), -np.inf, 0),
                                  LinearConstraint(np.hstack([I, -.03 * I, O]), 0, np.inf), LinearConstraint(np.hstack([np.zeros((len(cv), K)), np.array(cv), np.zeros((len(cv), 1))]), 1, np.inf)])
            if r.x is None:
                msg = r.message[:50]
                break
            on = np.nonzero(r.x[K:2 * K] > .5)[0]
            null = np.linalg.svd(P[on])[2][np.linalg.matrix_rank(P[on], tol=1e-7):]
            if len(null) == 4:
                return np.array(N)[on], r.x[on], sg, float(abs(r.x[on] @ P[on] + sg * r.x[2 * K] * tr).max()), T
            q = np.linalg.qr(D.T)[0]
            cv.append((abs(P @ np.linalg.svd(null - null @ q @ q.T)[2][0]) > 1e-7).astype(float))
    return None, msg, K, len(E2), T


def point(path, n, tl, cubic, *files):
    """the n-th survivor of `best`"""
    L = [x for f in files for x in pickle.load(open(path + ".keep" + f, "rb")) if x[6] and x[7] and not x[8]]
    i, d, t, V1, V2, D = L[int(n)][:6]
    st = NoSusy(V1, V2, t, d)
    t0, r = time.time(), solve(st, D, float(tl), cubic == "F")
    print("==", n, "string", i, st.name(), end=" ")
    if r[0] is None:
        print("no point:", r[1:4], "s", round(time.time() - t0))
        return
    on, v, sg, err, T = r
    print("; scalars on", len(on), dict(C(st.b.nm[a] for a in on)), "; sign", sg, f"; D {err:.0e}", "; rank left", 22 - np.linalg.matrix_rank(st.b.X[on]), "; roots left", int((abs(st.roots @ st.b.X[on].T) < 1e-7).all(1).sum()),
          "; cubic terms with two on", sum(len(T.scalars(a, b)) for a in on for b in on), "; s", round(time.time() - t0))
    ons, f, W, rng = set(on.tolist()), st.f, np.round(st.f.X @ D.T).astype(int), np.random.default_rng(3)
    light = {}
    for k, w in {**KIND, "nu": (0, 0, 0, 0)}.items():
        A1 = [a for a in range(len(W)) if tuple(W[a]) == w for _ in range(f.m[a])]
        B1 = [a for a in range(len(W)) if tuple(W[a]) == (tuple(-x for x in w)) for _ in range(f.m[a])]
        if k == "nu":
            continue
        M = np.array([[rng.normal() if ons & set(T.mass(a, b)) else 0. for b in B1] for a in A1]).reshape(len(A1), len(B1))
        u, s, _ = np.linalg.svd(M) if M.size else (np.eye(len(A1)), np.zeros(0), 0)
        rank = int((s > 1e-9).sum())
        light[k] = (len(A1), len(B1), rank)
        light[k, "v"] = A1, u[:, rank:]
    print("    fields, mirrors, pairs heavy at first order at most:", {k: v for k, v in light.items() if isinstance(k, str)})
    B = np.round(st.b.X @ D.T).astype(int)
    for nm, x, y, g in (("up", "Q", "u", (0, 0, -1, 3)), ("down", "Q", "d", (0, 0, 1, -3)), ("lepton", "e", "L", (0, 0, 1, -3))):
        res = C()
        for h in np.nonzero((B == g).all(1))[0]:
            (A1, u1), (B1, u2) = light[x, "v"], light[y, "v"]
            low = [tuple(W[a]) for a in A1]
            assert len(set(low)) == 1
            # move the second field and the first to the weights that add to zero with this Higgs
            sh = {a: [c for c in range(len(W)) if f.nm[c] == f.nm[a] and tuple(W[c]) == ((1, 0, -g[2], 1) if x == "Q" else tuple(W[a])) and _same(st, a, c, D)] for a in set(A1)}
            yy = (-1, 0, 0, KIND[y][3]) if y in "ud" else (0, 0, -g[2], -3)
            sy = {b: [c for c in range(len(W)) if f.nm[c] == f.nm[b] and tuple(W[c]) == yy and _same(st, b, c, D)] for b in set(B1)}
            M = np.array([[float(any(h in T.mass(p, q) for p in sh[a] for q in sy[b])) for b in B1] for a in A1])
            s = np.linalg.svd(u1.T @ M @ u2)[1] if M.any() else np.zeros(1)
            res[st.b.nm[h], int((s > 1e-6).sum())] += int(st.b.m[h])
        print("   ", nm, "masses from one Higgs component (class, how many): number of such components", dict(res))


def _same(st, a, c, D):
    """fields that differ only by colour and weak weights of ours"""
    q = np.linalg.qr(D[:3].T)[0]
    z = st.f.X[a] - st.f.X[c]
    return np.abs(z - q @ (q.T @ z)).max() < 1e-7 and st.f.s[a] == st.f.s[c] and (st.f.sec[a] == st.f.sec[c]).all()


if __name__ == "__main__":
    a = sys.argv[1:]
    {"parity": parity_, "m50": m50, "survey": survey, "right": right, "best": best, "point": point}[a[0]](*a[1:])
