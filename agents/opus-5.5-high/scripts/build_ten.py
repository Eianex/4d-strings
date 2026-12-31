# ruff: noqa: B023, E501, E731, E741, I001
"""build-ten: one division that opens every SO(10) ten the same way (report build-ten.md).
In E8 write SO(16) = SO(10) x SO(6): shifts V = (0^5; a), division d = (1/2, 1/2, 0, 0, 0; d6, d7, d8).  A ten is (+-e_i; h) with h outside SO(10).
s = (-1)^F exp 2 pi i d.P = 1: the (6) has phase d.h, the (2,2) d.h + 1/2.  Fermion (6) with scalar (2,2) (kind A) if d.h = 1/2; fermion (2,2) with scalar (6) (kind B) if d.h = 0.
Commands
z6, z33          : visible blocks with no ten of kind B unturned, for the order-six turn and for the two order-three turns; phases of every ten
turn6            : hidden parts for the block of z6 (writes local/ten);  strings6, three, look, left, forces, sister : their spectra, D = 0, spares without mass, forces
room             : hidden parts for the blocks of z33 (first run `NOSUSY13=<repo>/local/ten build_deep.py blocks`, half a minute);  strings3 BLOCK FIRST LAST : spectra;  gate3 : forces of the aligned three-family strings
look19, orders19, exact19, forces19, higgs19 : string D19 (writes data/build_ten.json)
Run with NOSUSY13=<repo>/local/ten PYTHONPATH=src:agents/opus-5.5-high/scripts.
"""
import itertools as it
import pathlib
import pickle
import sys
from collections import Counter as C
from fractions import Fraction as Fr

import numpy as np
from nosusy_z3_class import e6_roots, kac, simple

H = Fr(1, 2)
ROOT = pathlib.Path(__file__).resolve().parents[3] / "local/ten"
ROOT.mkdir(parents=True, exist_ok=True)
FILE = ROOT / "parts.pkl"
DS = [(0, 0, 0), (H, H, 0), (H, 0, H), (0, H, H)]


def near(c, odd, top):
    """vectors of c + Z^3 with sum of the integer part odd (or even) and norm <= top"""
    r = [[n for n in range(-6, 7) if (x + n)**2 <= top] for x in c]
    hs = (tuple(x + m for x, m in zip(c, n, strict=True)) for n in it.product(*r) if sum(n) % 2 == odd)
    return [h for h in hs if sum(z * z for z in h) <= top]


def low(c5, c3):
    """least norm of a class of E8 with first five entries c5 (all 0, or two halves) and the rest c3"""
    best = 9
    for sp in (0, 1):
        x = [y + sp * H for y in (*c5, *c3)]
        # nearest point of Z^8 and the cheapest change of parity
        n = [round(y) for y in x]
        r = [y - m for y, m in zip(x, n, strict=True)]
        q = sum(y * y for y in r)
        best = min(best, q if sum(n) % 2 == 0 else q + min(1 - 2 * abs(y) for y in r))
    return best


def even(a, N):
    """a / N with even sum of a: representatives of the three charges modulo N, two classes when N is even"""
    if N % 2:
        return [a if sum(a) % 2 == 0 else (a[0], a[1], a[2] + N)]
    return [a, (a[0], a[1], a[2] + N)] if sum(a) % 2 == 0 else []


def spin(a):
    """charges x N of the four 16 of the adjoint"""
    x, y, z = a
    return [Fr(t, 2) for t in (x + y + z, x - y - z, -x + y - z, -x - y + z)]


def z6():
    """the turn acts on the right only, so a massless field has p^2 = 72 / 36 on the left in every class.  Turn (1, 1, -2) / 6: every (a, d) with no ten of kind B among the unturned fields"""
    seen, n = set(), 0
    for a0 in it.product(range(6), repeat=3):
        for a in even(a0, 6):
            for d in DS:
                key = min((tuple(sorted(((min(x % 6, -x % 6)), y) for x, y in zip(a, d, strict=True))), tuple(sorted(min(s % 6, -s % 6) for s in spin(a)))) for _ in (0,))
                if key in seen:
                    continue
                seen.add(key)
                n += 1
                if any(x % 6 == 0 for x in a) or any(s % 6 == 0 for s in spin(a)):      # SO(10) would grow to SO(12) or E6
                    continue
                U = [({1: 2, 5: 2, 2: 1, 4: 1}.get(x % 6, 0), y) for x, y in zip(a, d, strict=True)]
                A, B = sum(m for m, y in U if y), sum(m for m, y in U if not y)
                if B:
                    continue
                V = [Fr(x, 6) for x in a]
                door = 36 * low((H, H, 0, 0, 0), [x + y for x, y in zip(V, d, strict=True)])
                print(f"a {a} d {[str(y) for y in d]} | 16 charges {[int(s) for s in spin(a)]} | unturned tens A {A} | depth of the door {door}")
                for k, top in ((1, 72), (2, 72), (3, 72)):
                    hs = near([k * x for x in V], 1, Fr(top - 36, 36))
                    print("     class", k, "hidden norm x 36 left: phase d.h of the visible part", sorted({(int(top - 36 - 36 * sum(z * z for z in h)), str(sum(p * q for p, q in zip(d, h, strict=True)) % 1)) for h in hs}))
    print("classes of (a, d) looked at", n)


def z33():
    """turns t = (1, 1, 1) / 3 and w = (0, 1, 2) / 3: an unturned ten needs charge under t"""
    seen = {}
    for a in it.product(range(3), repeat=3):
        for b in it.product(range(3), repeat=3):
            for d in DS:
                c = [tuple(sorted(((x % 3, y % 3), (-x % 3, -y % 3)))[0]) for x, y in zip(a, b, strict=True)]
                key = tuple(sorted(zip(c, d, strict=True)))
                if key in seen or (0, 0) in c:
                    continue
                seen[key] = 1
                A, B = (sum(1 for x, y in zip(c, d, strict=True) if x[0] and bool(y) == z) for z in (True, False))
                if B:
                    continue
                a1, b1 = (even(z, 3)[0] for z in (a, b))
                sp = [(x % 3, y % 3) for x, y in zip(spin(a1), spin(b1), strict=True)]
                doors = []
                for k, m in ((0, 1), (1, 1), (2, 1)):
                    V = [Fr(k * x + m * y, 3) for x, y in zip(a1, b1, strict=True)]
                    doors.append(int(36 * low((H, H, 0, 0, 0), [x + y for x, y in zip(V, d, strict=True)])))
                print(f"t {a1} w {b1} d {[str(y) for y in d]} | grows to E6: {(0, 0) in sp} | unturned tens A {A} | doors {doors}")
                for nm, k, m, top in (("t", 1, 0, 72), ("w", 0, 1, 72), ("wt", 1, 1, 72), ("wtt", 2, 1, 72)):
                    V = [Fr(k * x + m * y, 3) for x, y in zip(a1, b1, strict=True)]
                    hs = near(V, 1, Fr(top - 36, 36))
                    print("     class", nm, sorted({(int(top - 36 - 36 * sum(z * z for z in h)), str(sum(p * q for p, q in zip(d, h, strict=True)) % 1)) for h in hs}))
    print("classes", len(seen))


# ---------------------------------------------------------------- order six: hidden parts
def lattices():
    """E8 (norm <= 6) and E6* (norm <= 6, class 0, 1, 2), roots"""
    z = np.array([x for x in it.product(range(-2, 3), repeat=8) if sum(x) % 2 == 0 and sum(y * y for y in x) <= 6], float)
    h = np.array([x for x in it.product((-2.5, -1.5, -.5, .5, 1.5, 2.5), repeat=8) if sum(y * y for y in x) <= 6 and sum(x) % 2 == 0])
    e8 = np.vstack([z, h])
    r6 = e6_roots()
    r6 = r6 @ np.linalg.svd(r6)[2][:6].T                                 # six orthonormal coordinates
    # weights: solve w . r in Z from the simple roots
    S = simple(r6, np.random.default_rng(3).normal(size=r6.shape[1]))
    W = np.linalg.pinv(S).T
    m27 = next(w for w in W if abs(w @ w - 4 / 3) < 1e-9)
    gen = [(r, 0) for r in r6]
    orb = [m27]
    for x in orb:
        for r in r6:
            y = x - (x @ r) * r
            if not any(np.abs(y - u).max() < 1e-6 for u in orb):
                orb.append(y)
    assert len(orb) == 27
    gen += [(x, 1) for x in orb] + [(-x, 2) for x in orb]
    key = lambda x: tuple(np.round(x @ S.T).astype(int))
    pts, todo = {key(0 * m27): (0 * m27, 0)}, [(0 * m27, 0)]
    while todo:
        x, c = todo.pop()
        for g, k in gen:
            y = x + g
            if y @ y < 6.01 and key(y) not in pts:
                pts[key(y)] = y, (c + k) % 3
                todo.append(pts[key(y)])
    return e8, e8[np.abs((e8**2).sum(1) - 2) < 1e-6], np.array([x for x, _ in pts.values()]), np.array([c for _, c in pts.values()]), r6


def halves(roots):
    """classes of lattice / 2 modulo the lattice, shortest member"""
    out = [np.zeros(roots.shape[1])]
    seen = {tuple(np.zeros(len(roots), int))}
    pool = [r / 2 for r in roots] + [(a + b) / 2 for a in roots[:len(roots)] for b in roots if abs(a @ b) < 1e-9]
    for d in pool:
        k = tuple(np.round(2 * (roots @ d)).astype(int) % 2)
        if k not in seen:
            seen.add(k)
            out.append(d)
    return out


def hidden(six, L, roots):
    """(V, d) with 6 V in the root lattice, up to reflections: norms"""
    H, out = halves(roots), []
    for V, s in kac(roots, 6):
        V = V - L[0] * 0
        n = ((L + V)**2).sum(1)
        V = V + L[n.argmin()] if not six else V
        G = roots[np.abs(roots @ V - np.round(roots @ V)) < 1e-6]
        key = lambda d: tuple(np.round(2 * (roots @ d)).astype(int) % 2)
        left = {key(d): d for d in H}
        while left:
            d0 = left.pop(next(iter(left)))
            out.append((V, d0, s))
            todo = [d0]
            while todo:
                x = todo.pop()
                for r in G:
                    y = x - (x @ r) * r
                    # V is kept modulo the lattice by the affine reflection; d moves by the linear part
                    if key(y) in left:
                        left.pop(key(y))
                        todo.append(y)
    return out


def parts():
    """hidden (V, d) of E8 and E6, kept on disk: 20 seconds to make"""
    if not FILE.exists():
        e8, r8, e6, _, r6 = lat()
        FILE.write_bytes(pickle.dumps((hidden(False, e8, r8), hidden(True, e6, r6))))
    return pickle.loads(FILE.read_bytes())


def norms(v, L, top=2.0):
    n = ((L + v)**2).sum(1)
    return n.min(), n


def turn6():
    """hidden parts for the only visible block of z6: V^2 = 2/36 modulo 1/3, no hidden vector at 2 or 14, door 44 or more"""
    e8, r8, e6, c6, r6 = lat()
    print("E8 vectors", len(e8), "E6* vectors", len(e6), C(c6.tolist()))
    A, B = parts()
    print("(V, d) of E8", len(A), "of E6", len(B), "| classes of V", len({s for *_, s in A}), len({s for *_, s in B}))

    def row(V, d, L):
        return [round(36 * norms(x, L)[0], 2) for x in (V, V + d, 2 * V, 3 * V, d, -V + d)]
    a, b = [np.array([row(V, d, L) for V, d, _ in S]) for S, L in ((A, e8), (B, e6))]
    print("deepest door of a block: E8", a[:, 1].max(), "E6*", b[:, 1].max())
    # further conditions, all by blocks: V^2 = 2/36 mod 12/36 with least norm 26 (a 16 in class 1 and no ten there), d^2 whole, unturned door (class 0 of E6) 2 or more, 12 V.d odd
    b[:, 4] = [36 * ((e6[c6 == 0] + d)**2).sum(1).min() for _, d, _ in B]
    tot = a[:, None] + b[None]
    va, vb = (np.array([36 * V @ V for V, *_ in S]) for S in (A, B))
    da, db = (np.array([12 * V @ d for V, d, _ in S]) for S in (A, B))
    near_ = lambda x, m: np.abs(x / m - np.round(x / m)) < 1e-4
    door = tot[..., 1] > 43.9
    lev = near_(va[:, None] + vb[None] - 2, 12)
    d2 = near_(tot[..., 4], 36) & (tot[..., 4] > 35)                      # d^2 = 1 in the visible block
    vd = near_(da[:, None] + db[None] + 5, 2)                            # then a lattice vector added to d makes V.d whole
    print("door", int(door.sum()), "+ level", int((door & lev).sum()), "+ d^2", int((door & lev & d2).sum()), "+ V.d", int((door & lev & d2 & vd).sum()))
    ok = door & lev & d2
    print("least norm of V", sorted(C(np.round(tot[..., 0][ok]).tolist()).items()), "| of 2V", sorted(C(np.round(tot[..., 2][ok & (np.abs(tot[..., 0] - 26) < .1)]).tolist()).items()))
    good = np.argwhere(ok & vd & (np.abs(tot[..., 0] - 26) < .1))
    print("left", len(good))
    np.save(ROOT / "good.npy", good)
    rest = np.argwhere(ok & vd & (tot[..., 0] > 26.1))
    np.save(ROOT / "rest.npy", rest)
    print("with least norm 38 or 50 (no 16 and no ten in class 1)", len(rest))


VV, DV = np.array([0, 0, 0, 0, 0, 2, 3, 3]) / 6, np.array([.5, .5, 0, 0, 0, .5, .5, 0])
LAT = {}


def lat():
    if not LAT:
        LAT["x"] = lattices()
    return LAT["x"]


def rights():
    """right movers of E6 x SO(8) with the turn as the shift rho / 6 of E6: {(a, alpha): [(class, scalar or left-handed, phase of g, phase of s, energy)]}, massless, and the tachyons"""
    _, _, e6, c6, r6 = lat()
    S = simple(r6, np.random.default_rng(3).normal(size=6))
    x = np.linalg.solve(S, np.ones(6)) / 6
    assert abs(x @ x - 78 / 36) < 1e-9
    v, f = np.array([0, 1, 1, -2]) / 6, np.array([1., 0, 0, 0])
    N = np.array(list(it.product(range(-3, 4), repeat=4)), float)
    bos = N[N.sum(1) % 2 == 1]
    N = N + .5
    fer = N[N.sum(1) % 2 == 0]
    out, tach = {}, {}
    for a in range(6):
        aa = a if a < 4 else a - 6
        for al in (0, 1):
            L, T = [], []
            y = aa * x
            for _ in range(8):                                           # shortest representative, so that the stored vectors are enough
                y = y + e6[c6 == 0][((e6[c6 == 0] + y)**2).sum(1).argmin()]
            K = e6 + y
            k2 = (K**2).sum(1)
            for kind, R in (("b", bos), ("f", fer)):
                r = R + aa * v + al * f
                r2 = (r**2).sum(1)
                for i in np.flatnonzero(r2 < 1.001):
                    for j in np.flatnonzero(k2 + r2[i] < 1.001):
                        e = k2[j] + r2[i]
                        h = r[i, 0]
                        g = -K[j] @ x - r[i] @ v
                        y = (int(c6[j]), g + aa / 2 * (x @ x + v @ v), -r[i] @ f + al / 2)
                        lab = tuple(np.round(6 * np.r_[S @ K[j], r[i, 1:]]).astype(int).tolist())       # six labels of E6 and the three planes, in sixths
                        if e < .999:
                            T.append((*y, round(1 + e, 6)))
                        elif kind == "b" and abs(h) < .01:
                            L.append(("s", *y, lab))
                        elif kind == "b":
                            if h > 0:
                                L.append(("v", *y, lab))
                        elif h < 0:
                            L.append(("f", *y, lab))
            out[a, al], tach[a, al] = L, T
    return out, tach


class Six:
    """spectrum for the hidden parts (V2, d2) of E8 and (V3, d3) of E6; eps = 0, 1 the free sign between turn and division"""

    def __init__(self, V2, d2, V3, d3, eps, RT):
        e8, r8, e6, c6, r6 = lat()
        V, d = [VV, V2, V3], [DV, d2, d3]
        vd = sum(x @ y for x, y in zip(V, d, strict=True))
        x = r8 @ V[0] + vd                                               # d + lattice so that V.d is whole
        if abs(vd - round(vd)) > 1e-6:
            u = r8[np.abs(x - np.round(x)) < 1e-6][0]
            d[0] = d[0] + u
            vd += V[0] @ u
        assert abs(vd - round(vd)) < 1e-6
        self.V, self.d = V, d
        V_2, d_2 = (sum(x @ x for x in y) for y in (V, d))
        assert abs(3 * V_2 - round(3 * V_2)) < 1e-6 and abs(d_2 - round(d_2)) < 1e-6
        self.f, self.b, self.tach, self.g = [], [], 0, []
        for (a, al), R in RT[0].items():
            aa = a if a < 4 else a - 6
            blocks = []
            for i, L in enumerate((e8, e8, e6)):
                # shortest representative first, so that the stored lattice vectors are enough
                y = aa * V[i] + al * d[i]
                for _ in range(4):
                    n = ((L + y)**2).sum(1)
                    if n.min() > y @ y - 1e-9 or i == 2:
                        break
                    y = y + L[n.argmin()]
                if i == 2:
                    for _ in range(4):
                        M = L[c6 == 0]
                        n = ((M + y)**2).sum(1)
                        if n.min() > y @ y - 1e-9:
                            break
                        y = y + M[n.argmin()]
                P = L + y
                n = (P**2).sum(1)
                ok = n < 2.001
                blocks.append((P[ok], n[ok], c6[ok] if i == 2 else None, P[ok] @ V[i], P[ok] @ d[i]))
            for lst, st in ((R, 0), (RT[1][a, al], 1)):
                for top in sorted({2.} if not st else {x[3] for x in lst}):
                    J = self.join(blocks, top)
                    if not len(J):
                        continue
                    p, c, pv, pd = J[:, :22], J[:, 22].astype(int), J[:, 23], J[:, 24]
                    cnt = C((k, cl, round(g, 6), round(h, 6), q) for k, cl, g, h, q in ((z if not st else ("t", *z[:3], ())) for z in lst if st == 0 or z[3] == top))
                    for (k, cl, g, h, q), m in cnt.items():
                        pg = pv + g - aa * V_2 / 2 - al * vd / 2 + eps * al / 2
                        ps = pd + h - aa * vd / 2 - al * d_2 / 2 + eps * aa / 2
                        ok = (c == cl) & (np.abs(pg - np.round(pg)) < 1e-4) & (np.abs(ps - np.round(ps)) < 1e-4)
                        assert (np.abs(6 * pg[c == cl] - np.round(6 * pg[c == cl])) < 1e-3).all() and (np.abs(2 * ps[c == cl] - np.round(2 * ps[c == cl])) < 1e-3).all(), (a, al)
                        if k == "t":
                            self.tach += int(ok.sum()) * m
                        else:
                            {"f": self.f, "s": self.b, "v": self.g}[k].extend((a, al, m, (*(np.round(y, 9) + 0.), *q)) for y in p[ok])
        self.F, self.S, self.G = (self.pack(x) for x in (self.f, self.b, self.g))

    @staticmethod
    def join(B, top):
        (P, n, _, a, b), (Q, m, _, c, d), (R, k, cl, e, f) = B
        out = []
        for u in np.unique(np.round(n, 5)):
            I = np.flatnonzero(np.abs(n - u) < 1e-4)
            for w in np.unique(np.round(m[m < top - u + 1e-4], 5)):
                J, K = np.flatnonzero(np.abs(m - w) < 1e-4), np.flatnonzero(np.abs(k - (top - u - w)) < 1e-4)
                if len(K):
                    i, j, q = (x.ravel() for x in np.meshgrid(I, J, K, indexing="ij"))
                    out.append(np.c_[P[i], Q[j], R[q], cl[q], a[i] + c[j] + e[q], b[i] + d[j] + f[q]])
        return np.vstack(out) if out else np.zeros((0, 25))

    @staticmethod
    def pack(L):
        c = C()
        for a, al, m, p in L:
            c[a, al, p] += m
        o = type("Fields", (), {})()
        k = list(c)
        o.a, o.s, o.m = np.array([x[0] for x in k], int), np.array([x[1] for x in k], int), np.array([c[x] for x in k], int)
        o.X = np.array([x[2][:22] for x in k], float).reshape(len(k), 22)
        o.R = np.array([x[2][22:] for x in k], int).reshape(len(k), 9)                # right labels
        return o

    def anomaly(self):
        X, m = self.F.X, self.F.m.astype(float)
        Q3, tr, d = np.einsum("a,ai,aj,ak->ijk", m, X, X, X, optimize=True), m @ X, np.eye(22)
        S = np.einsum("i,jk->ijk", tr, d) + np.einsum("j,ik->ijk", tr, d) + np.einsum("k,ij->ijk", tr, d)
        c = (Q3 * S).sum() / (S * S).sum() if abs(S).max() > 1e-6 else 0
        return float(abs(Q3 - c * S).max()), float(np.linalg.norm(tr))


W5 = {"(6)": (0, 0, 1, 0, 0), "(2,2)": (1, 0, 0, 0, 0), "(6,2,2)": (1, 0, 1, 0, 0), "4A": (.5, .5, .5, .5, .5), "4bA": (.5, .5, .5, .5, -.5), "4B": (.5, -.5, .5, .5, .5), "4bB": (.5, -.5, .5, .5, -.5),
      "2A": (.5, .5, 0, 0, 0), "2B": (.5, -.5, 0, 0, 0), "4": (0, 0, .5, .5, .5), "4b": (0, 0, .5, .5, -.5), "(6,2A)": (.5, .5, 1, 0, 0), "(6,2B)": (.5, -.5, 1, 0, 0)}


def count(o):
    return {k: int(o.m[(np.abs(o.X[:, :5] - np.array(w)) < 1e-4).all(1)].sum()) for k, w in W5.items()}


def show(st):
    f, b = count(st.F), count(st.S)
    return f, b, (f["4A"] - f["4bA"], f["4bB"] - f["4B"])


def strings6(first="0", last="9999", name="good"):
    """the hidden parts left by turn6, both signs: tachyons, anomaly, families, tens"""
    e8, r8, e6, c6, r6 = lat()
    (A, B), RT = parts(), rights()
    print("right movers, massless (kind: number) by class of turn and division", {k: dict(C(x[0] for x in v)) for k, v in RT[0].items()}, "\n energies of the tachyon doors (left norm)", {k: sorted({x[3] for x in v}) for k, v in RT[1].items() if v})
    out = C()
    for i, j in np.load(ROOT / f"{name}.npy")[int(first):int(last)]:
        for eps in (0, 1):
            st = Six(A[i][0], A[i][1], B[j][0], B[j][1], eps, RT)
            f, b, fam = show(st)
            assert abs(st.V[0] @ st.V[0] - 22 / 36) < 1e-9
            out[str((st.tach, fam)), str({k: (f[k], b[k]) for k in f if f[k] or b[k]})] += 1
            if not out.total() % 100:
                print("control: anomaly", st.anomaly(), "roots", len(st.G.X), flush=True)
    for (k, c), n in sorted(out.items()):
        print(n, "x tachyons, families", k, c)


def weights(o, alg):
    """fields as highest weights: {(visible p5 as dimension label, hidden weight by factor): copies}, by class of turn and division"""
    out = C()
    for i in range(len(o.m)):
        w = [np.round(a @ o.X[i]).astype(int) for _, a in alg]
        if all((x >= 0).all() for x in w):
            out[tuple(tuple(x.tolist()) for x in w), int(o.a[i]), int(o.s[i])] += int(o.m[i])
    return out


def three(tens="6"):
    """three families, all tens of kind A: group, shifts and fields with their hidden charge"""
    from nosusy_z3_class import algebra
    (A, B), RT, n = parts(), rights(), 0
    seen = C()
    for i, j in np.load(ROOT / "good.npy"):
        for eps in (0, 1):
            st = Six(A[i][0], A[i][1], B[j][0], B[j][1], eps, RT)
            f, b, fam = show(st)
            if fam == (3, 3) and f["(6)"] == int(tens) and b["(6)"] == 0:
                alg = algebra(st.G.X)
                nm = [(k, len(a)) for k, a in alg]
                F = {k: v for k, v in sorted(weights(st.F, alg).items())}
                key = (str(nm), str(sorted((k[0], v) for k, v in F.items())))
                seen[key] += 1
                if seen[key] == 1:
                    print("string", i, j, eps, "Kac labels", A[i][2], B[j][2], "group", nm, "anomaly", st.anomaly()[0] < 1e-6, "|trace|", round(st.anomaly()[1], 3))
                    print("  V", [np.round(12 * x, 3).tolist() for x in st.V[:2]], "\n  d", [np.round(4 * x, 3).tolist() for x in st.d[:2]])
                    if n < 2:
                        for k, v in F.items():
                            print("   ", v, "x", k)
                    n += 1
    print("different", len(seen), "of", seen.total())


def d19(eps=0):
    """the only content with three families and six tens of kind A"""
    A, B = parts()
    return Six(A[35][0], A[35][1], B[68][0], B[68][1], eps, rights())


class Rule:
    """exact selection rule: a mass term of two fermions with scalars exists at some order if left charges and right labels add to zero with picture changes f = (root; -+e_i) of the supercurrent, one for each scalar after the first"""

    def __init__(self):
        *_, r6 = lat()
        self.S = simple(r6, np.random.default_rng(3).normal(size=6))
        ht = np.round(np.linalg.solve(self.S, np.ones(6)) @ r6.T).astype(int)
        self.F = []
        for i, v in enumerate((1, 1, -2)):
            for sg in (1, -1):
                for r in r6[(ht + sg * v) % 6 == 0]:
                    self.F.append([0] * 22 + np.round(6 * self.S @ r).astype(int).tolist() + [6 * sg * (i == j) for j in range(3)])
        self.F = np.array(self.F)

    def raw(self, o):
        x = np.c_[12 * o.X[:, :16], 6 * o.X[:, 16:] @ self.S.T]
        y = np.round(x).astype(int)
        assert np.abs(x - y).max() < 1e-4
        return np.c_[y, o.R]

    def basis(self, G):
        """echelon basis of the scalars G (raw rows)"""
        n, out = 32, []
        G = [[int(v) for v in x] + [1] for x in (*G, *self.F)] + [[0] * 31 + [2]]
        for c in range(n):
            piv = None
            for g in [g for g in G if g[c]]:
                if piv is None:
                    piv = g
                    continue
                while g[c]:
                    q = piv[c] // g[c]
                    piv[:], g[:] = g[:], [x - q * y for x, y in zip(piv, g, strict=True)]
            if piv is not None:
                out.append((c, piv))
                G = [g for g in G if g is not piv and any(g)]
        return out

    @staticmethod
    def has(basis, t):
        t = [-int(v) for v in t] + [1]
        for c, b in basis:
            if t[c] % b[c]:
                return False
            q = t[c] // b[c]
            if q:
                t = [x - q * y for x, y in zip(t, b, strict=True)]
        return not any(t)


def point(X):
    """largest set of these scalars with D = 0 on the 22 Cartan charges, all sizes positive (linear program)"""
    from scipy.optimize import linprog
    n, on = len(X), np.zeros(len(X), bool)
    z = linprog(-np.r_[np.zeros(n), np.ones(n)], A_eq=np.c_[X.T, np.zeros((22, n))], b_eq=np.zeros(22), A_ub=np.c_[-np.eye(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, 100)] * n + [(0, 1)] * n)
    if z.x is not None:
        on = z.x[:n] > 1e-7
    return on


def look():
    """D19: breakers, neutral scalars, tens, Yukawas at first order"""
    from nosusy_z3_class import algebra
    st, R = d19(), Rule()
    print("anomaly", st.anomaly(), "| sum of charges of our forces", np.round(st.F.m @ st.F.X[:, :5], 6))
    alg = algebra(st.G.X)
    h = np.vstack([a for _, a in alg if np.abs(a[:, :5]).max() < 1e-6])
    for nm, o in (("fermions", st.F), ("scalars", st.S)):
        for k in ("4A", "4bA", "4B", "4bB", "(2,2)", "(6)"):
            i = np.flatnonzero((np.abs(o.X[:, :5] - np.array(W5[k])) < 1e-4).all(1))
            print(nm, k, [(int(o.a[j]), int(o.s[j]), int(o.m[j]), "hidden" if np.abs(h @ o.X[j]).max() > 1e-6 else "-") for j in i])
    s = st.S
    neu = (np.abs(s.X[:, :5]) < 1e-6).all(1)
    print("neutral scalars (weights)", int(s.m[neu].sum()), "distinct", int(neu.sum()), "by class", dict(C(zip(s.a[neu].tolist(), s.s[neu].tolist(), strict=True))))
    on = point(s.X[neu])
    print("with D = 0:", int(on.sum()))
    i = np.flatnonzero(neu)[on]
    B = R.basis(R.raw(s)[i])
    fr = R.raw(st.F)
    for nm, w in {**{k: W5[k] for k in ("(6)", "(6,2,2)", "2A", "2B")}, "4": W5["4"], "4A": W5["4A"], "4B": W5["4B"]}.items():
        I, J = (np.flatnonzero((np.abs(st.F.X[:, :5] - g * np.array(w)) < 1e-4).all(1)) for g in (1, -1))
        ok = np.array([[R.has(B, fr[a] + fr[b]) for b in J] for a in I])
        a, b = (np.repeat(np.arange(len(x)), st.F.m[x]) for x in (I, J))
        rng = np.random.default_rng(1)
        print("massive at some order:", nm, int(np.linalg.matrix_rank(ok[np.ix_(a, b)] * rng.normal(size=(len(a), len(b))))), "of", len(a), len(b), flush=True)


def left(first="0", last="9999", name="good"):
    """every content with three families: half-charged weak doublets that no product of neutral scalars and breakers can pair (rank over all orders, sizes positive for all scalars)"""
    (A, B), RT, R, seen = parts(), rights(), Rule(), {}
    for i, j in np.load(ROOT / f"{name}.npy")[int(first):int(last)]:
        for eps in (0, 1):
            st = Six(A[i][0], A[i][1], B[j][0], B[j][1], eps, RT)
            f, b, fam = show(st)
            key = (f["(6)"], b["(6)"], f["2A"], f["2B"], b["2A"], b["2B"], f["4"])
            if fam != (3, 3) or key in seen:
                continue
            seen[key] = 1
            s, chi = st.S, st.S.R[:, 6:].sum(1) == -6
            v5 = lambda w: (np.abs(s.X[:, :5] - np.array(w)) < 1e-4).all(1)
            on = np.flatnonzero(chi & (v5((0,) * 5) | v5(W5["4B"]) | v5(-np.array(W5["4B"]))))
            Z, fr, out = R.basis(R.raw(s)[on]), R.raw(st.F), {}
            for nm in ("2A", "2B", "4", "(6)"):
                w = np.array(W5[nm])
                I, J = (np.flatnonzero((np.abs(st.F.X[:, :5] - g * w) < 1e-4).all(1)) for g in (1, -1))
                ok = np.array([[R.has(Z, fr[a] + fr[c]) for c in J] for a in I])
                out[nm] = len(I) - (int(np.linalg.matrix_rank(ok * np.random.default_rng(1).normal(size=ok.shape))) if len(I) else 0), len(I)
            print("(6) fermions, scalars", key[:2], "| without mass at any order, of", out, "| hidden part", i, j, eps, flush=True)


def forces():
    """D19 with nothing fitted: six light (6), three married to the breaker at M_R, three d pairs at v_B^2 e^n / Ms; every other spare at v = e Ms; (6,2,2) at e^3 Ms as in build-few2"""
    import build_color as K
    MS = 2.9e17
    # coefficient (weak, SU(4), right) of spares at v: 28 (2L), 28 (2R), 4 of (4) or (4b), one pair F_L and one pair F_R
    # three (2L;2h) and three (2R;2h) never get mass (command look): 2 of weak and 2 of right taken out of p; under M_R they are doublets with Y = 0 and singlets with |Y| = 1/2
    p = 2 / 3 * np.array([14 + 4, 2 + 2 + 2, 14 + 4])
    K.ABOVE["half"], K.BELOW["half"] = np.array([2., 0, 2]), np.array([2 * 3 / 5, 2, 0])
    print("spares at v (weak, SU(4), right)", np.round(p, 2), "W", round(p[0] - p[1], 2))
    K.ABOVE["p"], K.BELOW["p"] = p, np.zeros(3)

    def run(e, n, k=3, big=3, c=1., half=None):
        MR = 1e13
        for _ in range(15):
            m = max(1e3, min(MR, c * (MR / .55)**2 * e**n / MS))
            if half:
                K.ABOVE["p"] = p - K.ABOVE["half"]
            r = K.stair([("half", int(bool(half)), int(bool(half)), half or MS), ("p", 1, 0, MS * e), ("big", 1, 1, MS * e**big), ("six", 6, 0, 1e3), ("six", 0, 6 - k, m)])
            if r is None or abs(r[0] / MR - 1) < .01:
                break
            MR = r[0]
        return "none" if r is None else f"{r[3] - r[2]:+.1f} (M_R {r[0]:.0e}, d {m:.0e})"
    for e in (.06, .17, .5):
        print(f"e {e}:", {n: run(e, n) for n in (0, 1, 2, 3, 5)})
    print("e 0.17, n = 1, the half-charged doublets at", {f"{m:.0e}": run(.17, 1, half=m) for m in (1e3, 1e6, 1e9, 1e12, 1e15)})
    K.ABOVE["p"] = p
    print("e 0.17, all six married at M_R:", run(.17, 0, 6), "| (6,2,2) at v:", run(.17, 1, big=1), "| coefficients 3, 1/3 with n = 1:", run(.17, 1, c=3), run(.17, 1, c=1 / 3))


def sister():
    """forces of the clean string with two tens: 28 (2L), 28 (2R), 4 of (4) or (4b), two pairs F_L and two F_R at v, (6,2,2) at e^3, the two (6) married at M_R"""
    import build_color as K
    p = 2 / 3 * np.array([14 + 8, 2 + 4 + 4, 14 + 8])
    K.ABOVE["p"], K.BELOW["p"] = p, np.zeros(3)
    for e in (.06, .17, .5):
        r = K.stair([("p", 1, 0, 2.9e17 * e), ("big", 1, 1, 2.9e17 * e**3), ("six", 2, 0, 1e3)])
        print(f"e {e}: {K.tell(r)}")


def room():
    """two order-three turns: is there a hidden part deep enough for the two visible blocks of z33 that do not grow to E6?  Needs `build_deep.py blocks` in $NOSUSY13 (a minute)"""
    import build_deep as D
    B, P8, P6, *_ = D.store("depth")
    a, b = (np.array([[*x[3], *(np.array(x[4]) % (216, 216, 108)), round(16 * x[2])] for x in B[six]]) for six in (False, True))
    tot, done = a[:, None] + b[None], []
    for nm, v1, v2, d in (("doors 32, 24, 24", (0, 0, 4), (1, 1, 0), (.5, 0, .5)), ("doors 28, 24, 24", (0, 1, 1), (1, 0, 3), (0, .5, .5))):
        x, y = (6 * np.array(v) for v in (v1, v2))                       # units 1/18 as in build_deep
        dep = [int(36 * low((H, H, 0, 0, 0), [Fr(k * p + q, 3) + Fr(r).limit_denominator(4) for p, q, r in zip(v1, v2, d, strict=True)])) for k in range(3)]
        deep = (tot[..., :3] + dep >= 72).all(2)
        lev = np.all([(tot[..., 3 + i] + z) % m == 0 for i, (z, m) in enumerate(((x @ x, 216), (y @ y, 216), (x @ y, 108)))], axis=0)
        d2 = (tot[..., 6] % 16 == 0) & (tot[..., 6] >= 16)
        keep = np.argwhere(deep & lev & d2)
        np.save(ROOT / f"room{len(done)}.npy", keep)
        done.append(nm)
        print(nm, dep, "| hidden parts deep enough", int(deep.sum()), "of", deep.size, "; also with the levels", int((deep & lev).sum()), "; and d^2 whole", int((deep & lev & d2).sum()), "| deepest hidden part, least door", int(tot[..., :3].min(2).max()))


BLOCK3 = (((0, 0, 4), (1, 1, 0), (2, 0, 2)), ((0, 1, 1), (1, 0, 3), (0, 2, 2)))


def make3(k, i, j, tor, B, P8, P6):
    from build_deep import rep
    from build_nosusytop import NoSusy
    from build_planefam import ROOTS
    v1, v2, d = ([0] * 5 + [6 * x for x in BLOCK3[k][0]], [0] * 5 + [6 * x for x in BLOCK3[k][1]], [2, 2, 0, 0, 0, *BLOCK3[k][2]])
    v1, v2, d = rep(np.array(v1)), np.array(v2), np.array(d)
    p, q = B[False][i], B[True][j]
    V1, V2 = [v1, P8[p[0]][0], P6[q[0]][0]], [v2, P8[p[0]][1], P6[q[0]][1]]
    r0 = next(r for r in ROOTS if r @ v1 // 12 % 2)
    if sum(int(x @ y) for x, y in zip(V1, V2, strict=True)) // 108 % 2:
        V2[0] = V2[0] + 9 * r0
    return NoSusy(V1, V2, tor, [d, p[1], q[1]])


def strings3(k, first="0", last="9999", seconds="100"):
    """today's lattice, aligned visible block k: families and tens for the three phases"""
    import time
    import build_deep as D
    t0, k = time.time(), int(k)
    B, P8, P6, *_ = D.store("depth")
    out, L = C(), np.load(ROOT / f"room{k}.npy")
    for n in range(int(first), min(int(last), len(L))):
        for tor in range(3):
            st = make3(k, *L[n], tor, B, P8, P6)
            f, b = ({x: int(o.m[(np.abs(o.X[:, :5] - np.array(w)) < 1e-4).all(1)].sum()) for x, w in W5.items()} for o in (st.f, st.b))
            fam = f["4A"] - f["4bA"], f["4bB"] - f["4B"]
            if n == int(first):
                print("control", tor, "tachyons", len(st.tachyons), "anomaly", st.anomaly()[0] < 1e-9, f)
            out[fam, (f["(6)"], b["(6)"]), (f["(2,2)"], b["(2,2)"])] += 1
            if abs(fam[0]) == abs(fam[1]) == 3 and b["(6)"] == 0:
                print("HIT", k, n, tor, fam, {x: (f[x], b[x]) for x in f if f[x] or b[x]}, flush=True)
        if time.time() - t0 > float(seconds):
            break
    print("block", k, "done", first, "to", n, round(time.time() - t0), "s")
    for x, m in sorted(out.items(), key=str):
        print("  ", m, "x families, (6), (2,2)", x)


HITS = [(0, n, t) for n, t in ((135, 0), (354, 0), (355, 0), (356, 0), (381, 0), (387, 0), (393, 0), (412, 0), (441, 0), (445, 0), (449, 0), (481, 2), (781, 0), (1117, 0))] + [(1, 45, 2), (1, 55, 1), (1, 65, 2), (1, 465, 1)]


def gate3():
    """every aligned string with three families of today's lattice: all (6) light, three of them married at M_R, the other d pairs at v_B^2 e^n / Ms, every other spare at v = 0.17 Ms, (6,2,2) at e^3 Ms; nothing fitted"""
    import build_color as K
    import build_deep as D
    from nosusy_z3_class import algebra
    MS, e = 2.9e17, .17
    B, P8, P6, *_ = D.store("depth")
    K.BELOW["p"] = np.zeros(3)
    for k, n, tor in HITS:
        st = make3(k, *np.load(ROOT / f"room{k}.npy")[n], tor, B, P8, P6)
        f = {x: int(st.f.m[(np.abs(st.f.X[:, :5] - np.array(w)) < 1e-4).all(1)].sum()) for x, w in W5.items()}
        s = {x: int(st.b.m[(np.abs(st.b.X[:, :5] - np.array(w)) < 1e-4).all(1)].sum()) for x, w in W5.items()}
        fl, fr = (f["4A"] + f["4bA"] - 3) / 2, (f["4B"] + f["4bB"] - 3) / 2
        q = 2 / 3 * np.array([f["2A"] / 2 + 4 * fl, (f["4"] + f["4b"]) / 2 + 2 * fl + 2 * fr, f["2B"] / 2 + 4 * fr])
        K.ABOVE["p"], six, row = q, f["(6)"], []
        for x in (0, 1, 2, 3, 5):
            MR = 1e13
            for _ in range(15):
                m = max(1e3, min(MR, (MR / .55)**2 * e**x / MS))
                r = K.stair([("p", 1, 0, MS * e), ("big", 1, 1, MS * e**3), ("six", six, 0, 1e3), ("six", 0, max(six - 3, 0), m)])
                if r is None or abs(r[0] / MR - 1) < .01:
                    break
                MR = r[0]
            row.append("none" if r is None else f"{r[3] - r[2]:+.1f}")
        print(f"{k} {n} {tor} | (6) {six} | W {q[0] - q[1]:+.1f} | off for n = 0, 1, 2, 3, 5:", *row, f"| M_R {MR:.0e} d {m:.0e} | half-charged doublets {f['2A']} {f['2B']}, (4) {f['4']} | scalars 4A,4bA,4B,4bB", s["4A"], s["4bA"], s["4B"], s["4bB"], "| group", " ".join(a for a, _ in algebra(st.roots)), flush=True)


def string19(k=0, n=393, tor=0):
    import build_deep as D
    B, P8, P6, *_ = D.store("depth")
    return make3(k, *np.load(ROOT / f"room{k}.npy")[n], tor, B, P8, P6)


def rank_any(st, lat_, nm, W=None):
    """spare fields of visible weight nm that pair at some order: (how many without mass, how many)"""
    import build_color as K
    fr, hf = st.f.raw.reshape(len(st.f.nm), -1), K.right(st.f, True)
    w = np.array(W5[nm])
    I, J = (np.flatnonzero((np.abs(st.f.X[:, :5] - g * w) < 1e-4).all(1)) for g in (1, -1))
    if not len(I) or not len(J):
        return int(st.f.m[I].sum()), int(st.f.m[I].sum())
    ok = np.array([[lat_.has(fr[a] + fr[c], hf[a] + hf[c]) for c in J] for a in I])
    a, c = (np.repeat(np.arange(len(x)), st.f.m[x]) for x in (I, J))
    ok = ok[np.ix_(a, c)]
    return len(a) - int(np.linalg.matrix_rank(ok * np.random.default_rng(1).normal(size=ok.shape))), len(a)


def look19(k="0", n="393", tor="0"):
    """D19: group, neutral scalars with D = 0, spares without mass at any order, breakers"""
    import build_color as K
    import build_deep as D
    import build_tie6 as T6
    from nosusy_z3_class import algebra
    st = string19(int(k), int(n), int(tor))
    print("tachyons", len(st.tachyons), "anomaly", st.anomaly(), "group", [a for a, _ in algebra(st.roots)])
    v5 = lambda o, w: (np.abs(o.X[:, :5] - np.array(w)) < 1e-4).all(1)
    neu = np.flatnonzero(v5(st.b, (0,) * 5))
    on, xi = D.point(st, st.b.X[neu])
    rt, rk = D.stay(st, neu[on])
    print("PS-neutral scalars", len(neu), "on with D = 0", int(on.sum()), "roots left", len(rt), "of them hidden", int((np.abs(rt[:, :8]) < 1e-6).all(1).sum()), "rank", rk)
    raw, hb = st.b.raw.reshape(len(st.b.nm), -1), K.right(st.b, False)
    names = ("(6)", "(6,2,2)", "2A", "2B", "4", "4b", "4A", "4B", "4bA", "4bB")
    x = T6.Lattice(raw[neu[on]], hb[neu[on]])
    print("without mass at any order, of:", {q: rank_any(st, x, q) for q in names})
    for rd in ("B", "A"):
        br = np.flatnonzero(v5(st.b, W5["4" + rd]) | v5(st.b, -np.array(W5["4" + rd])))
        s = np.r_[neu, br]
        al, xi = D.point(st, st.b.X[s])
        rt, rk = D.stay(st, s[al])
        print("right = SU(2)", rd, "| breakers", len(br), "on", int(al[len(neu):].sum()), "signs", sorted(np.round(2 * st.b.X[s[al]][len(s[al]) - int(al[len(neu):].sum()):, 0]).astype(int).tolist()), "| roots left", len(rt), "hidden", int((np.abs(rt[:, :8]) < 1e-6).all(1).sum()), "rank", rk, "D", round(xi, 2))
        x = T6.Lattice(raw[s[al]], hb[s[al]])
        print("   without mass:", {q: rank_any(st, x, q) for q in names[:6]})


def orders19(which="all"):
    """D19 with every PS-neutral scalar on: how many spares pair with one scalar, with up to three; the (6) to all orders"""
    import build_color as K
    import build_deep as D
    import build_few2 as F2
    import build_nosusytop as N
    import build_tie6 as T6
    st = string19()
    hb, hf, tm = K.right(st.b, False), K.right(st.f, True), N.Terms(st)
    v5 = lambda o, w: (np.abs(o.X[:, :5] - np.array(w)) < 1e-4).all(1)
    on = np.flatnonzero(v5(st.b, (0,) * 5))
    pr = D.matrix(st, on, tm)
    for q in ("(6,2,2)", "4A", "4B", "2A", "2B", "4", "(6)"):
        I, J = (np.flatnonzero(v5(st.f, g * np.array(W5[q]))) for g in (1, -1))
        print(q, "fields, by one scalar, by up to three:", K.ranks(st, on, I.tolist(), J.tolist(), pr, hf, hb), flush=True)
    I, J = (np.flatnonzero(v5(st.f, g * np.array(W5["(6)"]))) for g in (1, -1))
    O = np.full((len(I), len(J)), np.inf)
    for a, i in enumerate(I):
        for c, j in enumerate(J):
            z = T6.shortest(st.f.X[i] + st.f.X[j], hf[i] + hf[j], st.b.X[on], hb[on])
            O[a, c] = np.inf if z is None else (z[0] + z[1]).sum()
    a, c = (np.repeat(np.arange(len(x)), st.f.m[x]) for x in (I, J))
    print("(6): classes", [(st.f.nm[i], int(st.f.m[i])) for i in I], "orders", O.tolist(), "masses", F2.square(O[np.ix_(a, c)]))


def exact19(kind="2A", breakers="0", cb="5.8", k="0", n="393", tor="0"):
    """orders of all masses of one kind in D19 with every PS-neutral scalar on (and the breaker, each costing cb), equal sums asked once"""
    import time
    import build_color as K
    import build_few2 as F2
    import build_tie6 as T6
    t0, st, cb = time.time(), string19(int(k), int(n), int(tor)), float(cb)
    v5 = lambda o, w: (np.abs(o.X[:, :5] - np.array(w)) < 1e-4).all(1)
    on = np.flatnonzero(v5(st.b, (0,) * 5))
    br = np.flatnonzero(v5(st.b, W5["4B"]) | v5(st.b, -np.array(W5["4B"]))) if int(breakers) else on[:0]
    s = np.r_[on, br]
    # a scalar and its copies or conjugates once
    fr, raw, hb, hf = st.f.raw.reshape(len(st.f.nm), -1), st.b.raw.reshape(len(st.b.nm), -1), K.right(st.b, False), K.right(st.f, True)
    c, lat_ = np.where(np.arange(len(s)) < len(on), 1., cb), T6.Lattice(raw[s], hb[s])
    w = np.array(W5[kind])
    I, J = (np.flatnonzero(v5(st.f, g * w)) for g in (1, -1))
    O, seen = np.full((len(I), len(J)), np.inf), {}
    for a, i in enumerate(I):
        for b, j in enumerate(J):
            y = tuple(np.r_[fr[i] + fr[j], hf[i] + hf[j]].tolist())
            if y not in seen:
                z = T6.shortest(st.f.X[i] + st.f.X[j], hf[i] + hf[j], st.b.X[s], hb[s], c, 12) if lat_.has(fr[i] + fr[j], hf[i] + hf[j]) else None
                seen[y] = np.inf if z is None else float(c @ (z[0] + z[1]))
            O[a, b] = seen[y]
    a, b = (np.repeat(np.arange(len(x)), st.f.m[x]) for x in (I, J))
    print(kind, "classes", dict(C({(st.f.nm[i], int(st.f.s[i])): 0 for i in I} | {})) and C({(st.f.nm[i], int(st.f.s[i])): int(st.f.m[[x for x in I if (st.f.nm[x], st.f.s[x]) == (st.f.nm[i], st.f.s[i])]].sum()) for i in I}), "| asked", len(seen), "| least entries", sorted(C(O[np.isfinite(O)].tolist()).items()), "| masses", [round(float(x), 1) for x in F2.square(O[np.ix_(a, b)])], round(time.time() - t0), "s", flush=True)


def forces19():
    """D19 with every PS-neutral scalar on: masses Ms e^n with the exact orders; nothing chosen"""
    import build_color as K
    MS = 2.9e17
    K.ABOVE |= {"halfL": 2 / 3 * np.array([.5, 0, 0]), "halfR": 2 / 3 * np.array([0, 0, .5]), "four": 2 / 3 * np.array([0, .5, 0]), "fam": 2 / 3 * np.array([4, 4, 4])}
    K.BELOW |= {k: np.zeros(3) for k in ("halfL", "halfR", "four", "fam")}

    def run(e, six, n=4, d=None, c=1.):
        MR = 1e13
        for _ in range(15):
            F = [("halfL", 20, 0, c * MS * e**n), ("halfR", 20, 0, c * MS * e**n), ("four", 28, 0, min(MS, c * MS * e)), ("fam", 1, 0, min(MS, c * MS * e)), ("big", 1, 1, c * MS * e**3)]
            F += [("six", 1, 0, c * MS * e**x if x else 1e3) for x in six]
            if d is not None:                                            # protected: three married, the fourth with two breakers
                F.append(("six", 0, 1, max(1e3, min(MR, (MR / .55)**2 * e**d / MS))))
            r = K.stair(F)
            if r is None or abs(r[0] / MR - 1) < .01:
                break
            MR = r[0]
        return "none" if r is None else f"{r[3] - r[2]:+.1f} (M_R {r[0]:.0e})"
    for e in (.06, .1, .17, .3, .5, .7):
        print(f"e {e}: all on, (6) at 3, 3, 5, 5: {run(e, (3, 3, 5, 5))} | four (6) protected, d of the fourth at n = 0: {run(e, (0, 0, 0, 0), d=0)}, 3: {run(e, (0, 0, 0, 0), d=3)}")
    print("e 0.17, coefficients 3 and 1/3:", run(.17, (3, 3, 5, 5), c=3), run(.17, (3, 3, 5, 5), c=1 / 3), "| doublets at order 1, 2, 3 instead of 4:", *(run(.17, (3, 3, 5, 5), n=n) for n in (1, 2, 3)))


def higgs19():
    """D19 with neutral scalars and breaker on: light ups, downs and leptons that each Higgs component makes heavy at first order; scalar triplets; writes data/build_ten.json"""
    import json
    import build_deep as D
    import build_nosusytop as N
    st = string19()
    v5 = lambda o, w: (np.abs(o.X[:, :5] - np.array(w)) < 1e-4).all(1)
    s = np.flatnonzero(v5(st.b, (0,) * 5) | v5(st.b, W5["4B"]) | v5(st.b, -np.array(W5["4B"])))
    al, _ = D.point(st, st.b.X[s])
    s = s[al]
    q = np.zeros((4, 22))
    q[0, 2:4], q[1, 3:5], q[2, :2] = (1, -1), (1, -1), (1, 1)
    q[3, :5] = .5, -.5, -1 / 3, -1 / 3, -1 / 3
    assert np.abs(st.b.X[s] @ q.T).max() < 1e-6
    tm = N.Terms(st)
    print("net families by label", D.netof(st, q))
    for k, v in D.higgs(st, q, D.matrix(st, s, tm), tm).items():
        print("  ", k, v)
    f, b = ({x: int(o.m[v5(o, w)].sum()) for x, w in W5.items()} for o in (st.f, st.b))
    (ROOT.parents[1] / "agents/opus-5.5-high/data/build_ten.json").write_text(json.dumps({"name": "D19", "lattice": "E8 + E8 + E6*, turns (1,1,1)/3 and (0,1,2)/3, division (-1)^F exp(2 pi i d.P)", "phase": 0,
        "V1 x 18": [x.tolist() for x in st.V1], "V2 x 18": [x.tolist() for x in st.V2], "d x 4": [x.tolist() for x in st.d], "fermions": f, "scalars": b}, indent=0))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
