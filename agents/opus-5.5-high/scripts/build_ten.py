"""build-ten: one division that opens every SO(10) ten the same way (report build-ten.md).
In E8 write SO(16) = SO(10) x SO(6): shifts V = (0^5; a), division d = (1/2, 1/2, 0, 0, 0; d6, d7, d8).  A ten is (+-e_i; h) with h outside SO(10).
s = (-1)^F exp 2 pi i d.P = 1: the (6) has phase d.h, the (2,2) d.h + 1/2.  Fermion (6) with scalar (2,2) (kind A) if d.h = 1/2; fermion (2,2) with scalar (6) (kind B) if d.h = 0.
Commands: z33, z6 (visible blocks, by hand made exhaustive)"""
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
                        if e < .999:
                            T.append((*y, round(1 + e, 6)))
                        elif kind == "b" and abs(h) < .01:
                            L.append(("s", *y))
                        elif kind == "b":
                            if h > 0:
                                L.append(("v", *y))
                        elif h < 0:
                            L.append(("f", *y))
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
                    cnt = C((k, cl, round(g, 6), round(h, 6)) for k, cl, g, h in ((z if not st else ("t", *z[:3])) for z in lst if st == 0 or z[3] == top))
                    for (k, cl, g, h), m in cnt.items():
                        pg = pv + g - aa * V_2 / 2 - al * vd / 2 + eps * al / 2
                        ps = pd + h - aa * vd / 2 - al * d_2 / 2 + eps * aa / 2
                        ok = (c == cl) & (np.abs(pg - np.round(pg)) < 1e-4) & (np.abs(ps - np.round(ps)) < 1e-4)
                        assert (np.abs(6 * pg[c == cl] - np.round(6 * pg[c == cl])) < 1e-3).all() and (np.abs(2 * ps[c == cl] - np.round(2 * ps[c == cl])) < 1e-3).all(), (a, al)
                        if k == "t":
                            self.tach += int(ok.sum()) * m
                        else:
                            {"f": self.f, "s": self.b, "v": self.g}[k].extend((a, al, m, tuple(np.round(y, 9) + 0.)) for y in p[ok])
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
        o.X = np.array([x[2] for x in k], float).reshape(len(k), 22)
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


def strings6(first="0", last="9999"):
    """the hidden parts left by turn6, both signs: tachyons, anomaly, families, tens"""
    e8, r8, e6, c6, r6 = lat()
    (A, B), RT = parts(), rights()
    print("right movers, massless (kind: number) by class of turn and division", {k: dict(C(x[0] for x in v)) for k, v in RT[0].items()}, "\n energies of the tachyon doors (left norm)", {k: sorted({x[3] for x in v}) for k, v in RT[1].items() if v})
    out = C()
    for i, j in np.load(ROOT / "good.npy")[int(first):int(last)]:
        for eps in (0, 1):
            st = Six(A[i][0], A[i][1], B[j][0], B[j][1], eps, RT)
            f, b, fam = show(st)
            out[str((st.tach, fam)), str({k: (f[k], b[k]) for k in f if f[k] or b[k]})] += 1
            if not out.total() % 100:
                print("control: anomaly", st.anomaly(), "roots", len(st.G.X), flush=True)
    for (k, c), n in sorted(out.items()):
        print(n, "x tachyons, families", k, c)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
