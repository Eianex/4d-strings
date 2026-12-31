# ruff: noqa: E501, E741
r"""build-nosusy13: the stored strings with k_Y / k_2 = 7/5 and 3/2 (M39, M40, M46, M47) divided by R-parity (report build-nosusy13.md)

String: left N minus A2 (22), right turn (1/6, 1/6, -1/3) written as a shift of E6, one left shift V (sixth_susy_engine).  Extra division  s = (-1)^F x exp(2 pi i d.p),  2 d = u in L.
Sector (a, b), a mod 6, b mod 2:  p in L* + a V + b d,  k in E6* + a x,  r in (vector or spinor) + a s + b e0, and
    p.V - k.x - r.s - (a V2 + b V.d) / 2 + tor b / 2   whole        V2 = V^2 - x^2 - s^2
    p.d - r0 - (a V.d + b (d^2 - 1)) / 2 + tor a / 2   whole        tor = 0, 1: the free sign between the turn and s
with the representative of d chosen so that V.d is a multiple of 2 (another choice is the other sign).

Run one command at a time; the lists are kept in the folder NOSUSY13 (scratch).
right | control   : right-moving states by sector; conjugation control of the search
lists M..         : all d that keep colour and weak force and make the 3 Q and the 3 u odd, up to reflections of the unbroken group; tachyons (40 s each)
census M [start]  : net fermions of every element with the stored hypercharge
charges M [start seconds kmax] : tachyon-free elements, every hypercharge with exactly three net families and k_Y <= kmax
look(s), show, brief : one element: tachyons, content, loose charges, first-order masses;  whole : confinement of the fractions
rule [M..] | old  : the counting rule against the lists, cubic sums; the 18 of build-nosusytop
forces [M n]      : one-loop running, nothing fitted
"""
import collections
import functools
import json
import os
import pickle
import sys
import time
from pathlib import Path

import numpy as np
from sixth_lattices_tests import E, Q, hidden, model  # noqa: F401
from sixth_susy_engine import ST
from sixth_susy_parity import solve2
from turn_theorem_spectrum import TOL, reduce4, right_fermions

C = collections.Counter
SHARED = Path("/home/ubuntu/work/4d-shared/agents/opus-5.5-high/data")
STR = {"M39": ("a5", (29, 1, 289, 338, 17), 1.4), "M40": ("a5", (32, 2, 55, 44, 3), 1.4), "M46": ("a4", (7, 2, 88, 125, 105, 5), 1.5), "M47": ("a4", (7, 4, 196, 38, 97, 6), 1.5)}
E0 = np.array([1., 0, 0, 0])


@functools.lru_cache(None)
def right(a, b):
    """[(class, k, r, boson, E_R, k.x + r.s, r0)], E_R <= 0"""
    out = []
    for bos in (True, False):
        for r in right_fermions(reduce4(a * ST.s + b * E0), bos):
            for c, w in enumerate(ST.Lx.classes):
                for k in ST.Lx.near(w + a * ST.x, 1.):
                    e = (k @ k + r @ r) / 2 - .5
                    if e < TOL:
                        out.append((c, k, r, bos, round(6 * e) / 6, k @ ST.x + r @ ST.s, r[0]))
    return out


@functools.lru_cache(None)
def row(name):
    tag, V, kY = STR[name]
    if tag == "a5":
        R = json.load(open(SHARED / "low_ky_strings.json"))["pass"]
    else:
        R = [r for x in json.load(open(SHARED / "one_heavy_lists.json"))["screens"].values() for r in x if "y" in r]
    r = next(r for r in R if tuple(r["V"]) == V and abs(r["kY"] - kY) < 1e-4)
    y = np.array(r["y"])
    y = np.where(np.abs(y * 360 - np.round(y * 360)) < 1e-3, np.round(y * 360) / 360, y)
    return tag, dict(r, V=V, y=y, c=tuple(r.get("c", (0, 1))), w=tuple(r["w"]))


@functools.lru_cache(None)
def string(name):
    """the Model of sixth_lattices_tests, kept in the folder NOSUSY13 (scratch) if set"""
    path = Path(os.environ.get("NOSUSY13", "/nonexistent")) / f"{name}.pkl"
    if path.exists():
        return pickle.load(open(path, "rb"))
    M = model(*row(name))
    if path.parent.exists():
        pickle.dump(M, open(path, "wb"))
    return M


@functools.lru_cache(200000)
def comp_near(t, g, s):
    """class g of the component + s: norm <= 2"""
    s, B = np.array(s), E.comp(t)[1]
    s = s - np.round(np.linalg.pinv(B).T @ s) @ B                        # near the origin, then the nearest point: the blocks J have long short vectors, all points kept are searched
    big = E.lattice(t, 0)
    if t[0] != "J":
        big = big[(big * big).sum(1) < 4.1]
    n0 = float(s @ s)
    while True:
        x = big + s
        y = x[(x * x).sum(1).argmin()]
        if y @ y > n0 - 1e-9:
            break
        s, n0 = y, float(y @ y)
    x = E.lattice(t, g) + s
    n = (x * x).sum(1)
    k = n < 2 + 1e-6
    x, n = x[k], n[k]
    o = np.argsort(n)
    return x[o], n[o]


def coset(L, word, S, norm):
    """vectors of word + S with this norm"""
    parts = [comp_near(t, g, tuple(np.round(S[L.off[i]:L.off[i + 1]], 9) + 0.)) for i, (t, g) in enumerate(zip(L.types, word, strict=True))]
    if any(len(n) == 0 for _, n in parts):
        return np.zeros((0, L.off[-1]))
    low = [n[0] for _, n in parts]
    if sum(low) > norm + 1e-6:
        return np.zeros((0, L.off[-1]))
    out, no = np.zeros((1, 0)), np.zeros(1)
    for i, (x, n) in enumerate(parts):
        a, b = np.nonzero(no[:, None] + n[None] < norm + 1e-6 - sum(low[i + 1:]))
        out, no = np.hstack([out[a], x[b]]), no[a] + n[b]
    return out[np.abs(no - norm) < 1e-6]


class Split:
    """spectrum divided by s: fermions (left-handed), scalars (r0 = 0, both a state and its conjugate), tachyons; each entry (a, b, p, k, r, E_R)"""

    def __init__(self, M, d, tor, want=("tachyon", "fermion", "scalar")):
        self.M, self.d, self.tor = M, d, tor
        L, V = M.L, E.vec(M.L, M.V)
        V2, Vd, d2 = V @ V - ST.x @ ST.x - ST.s @ ST.s, V @ d, d @ d
        assert abs(Vd - 2 * round(Vd / 2)) < 1e-6 and abs(d2 - round(d2)) < 1e-6
        self.fer, self.sca, self.tac = [], [], []
        for a in range(6 if len(want) > 1 else 2):                       # tachyons: power 5 is the conjugate of 1 (control), and 2, 3, 4 have none
            for b in (0, 1):
                rows = collections.defaultdict(list)
                for c, k, r, bos, e, ph, r0 in right(a, b):
                    if e < -TOL:
                        kind, to = "tachyon", self.tac
                        if b == 0 and a == 0:
                            continue
                    elif not bos and r0 > 0:
                        kind, to = "fermion", self.fer
                    elif bos and abs(r0) < .1:
                        kind, to = "scalar", self.sca
                    else:
                        continue
                    if kind in want:
                        rows[c, e, round(ph % 1 * 72) % 72, round(r0 * 2) % 2, kind].append((k, r, to))
                need = sorted({(c, e) for c, e, *_ in rows})
                for c, e in need:
                    P = [coset(L, w, a * V + b * d, 2 + 2 * e) for w, j in L.star if j == c]
                    P = np.vstack([p for p in P if len(p)]) if any(len(p) for p in P) else np.zeros((0, L.off[-1]))
                    if not len(P):
                        continue
                    pv, pd = P @ V, P @ d
                    for (c1, e1, ph, h, _), rr in rows.items():
                        if (c1, e1) != (c, e):
                            continue
                        t1 = pv - ph / 72 - (a * V2 + b * Vd) / 2 + tor * b / 2
                        t2 = pd - h / 2 - (a * Vd + b * (d2 - 1)) / 2 + tor * a / 2
                        on = (np.abs(t1 - np.round(t1)) < 1e-5) & (np.abs(t2 - np.round(t2)) < 1e-5)
                        if b == 1:
                            assert np.abs(2 * t2 - np.round(2 * t2)).max() < 1e-5, "order of s"
                        for p in P[on]:
                            for k, r, to in rr:
                                to.append((a, b, p, k, r, e))


def lattice_basis(M):
    """integer basis (rows) of L = left lattice of rank 22"""
    from asym_planes_scan import basis
    L = M.L
    X = []
    for i, t in enumerate(L.types):
        s = E.comp(t)[1]
        X.append(np.pad(s, ((0, 0), (L.off[i], L.off[-1] - L.off[i + 1]))))
    for w, j in L.star:
        if j == 0 and any(w):
            v = [E.lattice(t, g) for t, g in zip(L.types, w, strict=True)]
            X.append(np.concatenate([x[(x * x).sum(1).argmin()] for x in v])[None])
    B = basis(np.vstack(X))
    G = B @ B.T
    assert len(B) == 22 and abs(np.linalg.det(G) - 3) < 1e-3, np.linalg.det(G)
    return B


def parity_rows(M):
    """basis D of representatives (u with V.u in 4 Z), modulo 2 l with V.l even: rows to be combined with coefficients 0, 1"""
    from asym_planes_scan import basis  # noqa: F401
    B, V = lattice_basis(M), E.vec(M.L, M.V)
    q = np.round(6 * B @ V).astype(int)                                  # V.l = q / 6
    assert np.abs(6 * B @ V - q).max() < 1e-6
    B, q = B.copy(), q.copy()                                            # Euclid: one vector carries q = g, the rest 0
    while (q != 0).sum() > 1:
        i = min(np.flatnonzero(q), key=lambda i: abs(q[i]))
        for j in range(len(q)):
            if j != i and q[j]:
                f = q[j] // q[i]
                B[j], q[j] = B[j] - f * B[i], q[j] - f * q[i]
    i = int(np.flatnonzero(q)[0])
    return B, q, i


def candidates(M, tor):
    """all d (half vectors) that keep colour and weak force, make Q and u of the families odd; d^2 whole"""
    B, q, i = parity_rows(M)
    g = abs(q[i])
    m = 24 // np.gcd(24, g)                                              # smallest multiple of the special vector with V.u in 4 Z
    # u = sum n_j B_j (j != i) + n m B_i ;   vectors 2 l with V.l even: 2 B_j, and 2 l = 2 (12 / gcd(12, g)) B_i = m B_i or 2 m B_i
    D = B.copy()
    D[i] = m * B[i]
    # 2 l with l = n B_i, V.l = n g / 6 even: n multiple of 12 / gcd(12, g)
    same = 2 * (12 // np.gcd(12, g)) == m
    if same:
        D = np.delete(D, i, 0)
    a = M.at
    F = np.concatenate([a["Q+"], a["u"]])
    A = np.round(np.vstack([D @ x for x in (*M.c, *M.w)])).astype(int) % 2
    Z = np.array([D @ M.P[f] for f in F])
    assert np.abs(Z - np.round(Z)).max() < 1e-6
    Z = np.round(Z).astype(int) % 2
    b = np.r_[np.zeros(len(A), int), (1 + tor * M.K[F]) % 2]
    H = np.vstack([A, Z])
    X = np.c_[H, b]                                                      # affine: solve with an extra coordinate
    K = solve2(X, X.shape[1])
    on = K[K[:, -1] == 1]
    if not len(on):
        return D, np.zeros((0, len(D)), int), None
    K0 = K[K[:, -1] == 0][:, :-1]
    K0 = np.vstack([K0, *[((x + on[0]) % 2)[None, :-1] for x in on[1:]]]) if len(on) > 1 else K0
    n = len(K0)
    N = np.arange(1 << n)
    T = ((N[:, None] >> np.arange(n)) & 1) @ K0 % 2
    return D, (T + on[0][:-1]) % 2, n


def coords(B, i, g, u):
    """F2 coordinates on the list D of candidates() of a vector u with V.u in 4 Z"""
    x = u @ np.linalg.pinv(B)
    assert np.abs(x - np.round(x)).max() < 1e-5
    x, m = np.round(x).astype(int), 24 // np.gcd(24, g)
    assert x[i] % m == 0
    x[i] //= m
    return np.delete(x, i) % 2 if 2 * (12 // np.gcd(12, g)) == m else x % 2


def orbits(M):
    """one (tor, u) for every orbit of the reflections of the unbroken group; also the size.  A reflection with u.r odd sends u to u + r', sign to sign + V.r"""
    V = E.vec(M.L, M.V)
    B, q, i = parity_rows(M)
    g = q[i]
    sets, base = {}, None
    for tor in (0, 1):
        D, S, n = candidates(M, tor)
        if n is None:
            continue
        base = D
        for x in S:
            sets[tor, tuple(x)] = None
    if base is None:
        return None, []
    D, R = base, []
    for _, s in M.al:
        for r in s:
            vr = round(float(V @ r))
            n = next(n for n in range(-24, 25) if abs((vr + 2 * n * g / 6) / 4 - round((vr + 2 * n * g / 6) / 4)) < 1e-9)
            R.append((r, coords(B, i, abs(g), r + 2 * n * B[i]), vr % 2))
    par = [(np.round(D @ r).astype(int) % 2, c, v) for r, c, v in R]
    out = []
    todo = set(sets)
    while todo:
        x0 = min(todo)
        todo.discard(x0)
        st, n = [x0], 1
        while st:
            tor, x = st.pop()
            for z, c, v in par:
                if np.dot(x, z) % 2:
                    y = ((tor + v) % 2, tuple(((np.array(x) + c) % 2).tolist()))
                    assert y in sets, y
                    if y in todo:
                        todo.discard(y)
                        st.append(y)
                        n += 1
        out.append((x0[0], np.array(x0[1]), n))
    return D, out


KIND = {("q", 1.): "Q", ("3b", -4.): "u", ("3b", 2.): "d", ("2", -3.): "L", ("1", 6.): "e", ("1", 0.): "n"}


def content(M, P):
    """Counter of (kind, 6Y) highest weights, conjugates negative: colour (1,0) 3, (0,1) 3b"""
    if not len(P):
        return C()
    a, b = np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int)
    y = np.round(6 * P @ M.Y, 2) + 0.
    out = C()
    for (x, z, w) in zip(map(tuple, a), b, y, strict=True):
        if min(x) < 0 or z < 0:
            continue
        nm = {(0, 0): "1", (1, 0): "3", (0, 1): "3b", (1, 1): "8"}.get(x, str(x)) + ("" if z == 0 else "w" * z)
        out[nm, float(w)] += 1
    return out


def loose(nm, y):
    """fractional electric charge of a state after colour confinement: Q + (triality)/3 not whole"""
    q = y / 6 + nm.count("w") / 2 + {"3": 1 / 3, "3b": -1 / 3}.get(nm.replace("w", ""), 0)
    return abs(q - round(q)) > 1e-3


def conj(nm, y):
    c = nm.replace("w", "")
    return {"3": "3b", "3b": "3"}.get(c, c) + nm[len(c):], -y + 0.


def net(c):
    """chiral content: n(R) - n(conj R)"""
    out = {}
    for k, n in c.items():
        m = conj(*k)
        if m == k or m in out or k in out:
            continue
        x = n - c.get(m, 0)
        if x:
            out[k if x > 0 else m] = abs(x)
    return out


FAM = {("3w", 1.): 3, ("3b", -4.): 3, ("3b", 2.): 3, ("1w", -3.): 3, ("1", 6.): 3}


def anomaly(M, P):
    """largest cubic sum of the 22 charges divided by what one anomalous U(1) allows, and the mixed trace vector"""
    b = np.linalg.svd(np.vstack([M.P, M.g]), full_matrices=False)
    X = P @ b[2][:22].T
    T = np.einsum("ia,ib,ic->abc", X, X, X)
    t = X.sum(0)
    e = np.eye(22)
    G = np.einsum("a,bc->abc", t, e)
    G = G + G.transpose(1, 0, 2) + G.transpose(1, 2, 0)
    n = float((T * G).sum() / (G * G).sum()) if np.abs(t).max() > 1e-6 else 0.
    return float(np.abs(T - n * G).max()), n, float(np.linalg.norm(t))


def lists(names):
    res = {}
    for nm in names:
        M = string(nm)
        a = M.at
        print(nm, "group", "+".join(n for n, _ in M.al), "u1", 22 - sum(len(s) for _, s in M.al), "| families in sectors: Q", M.K[a["Q+"]].tolist(), "u", M.K[a["u"]].tolist(), "d", M.K[a["d"]].tolist(), "e", M.K[a["e"]].tolist(), "Hu", M.K[a["Hu-"]].tolist())
        t = time.time()
        D, O = orbits(M)
        whole = [(tor, x, n) for tor, x, n in O if abs(((x @ D) @ (x @ D) / 4 + .5) % 1 - .5) < 1e-6]
        print("  elements", sum(n for *_, n in O), "orbits", len(O), "with d^2 whole", len(whole), round(time.time() - t, 1), "s", flush=True)
        c, keep, least = C(), [], C()
        for tor, x, n in whole:
            s = Split(M, x @ D / 2, tor, ("tachyon",))
            c[str(sorted({(z[0], round(z[5], 3)) for z in s.tac}))] += 1
            least[len(s.tac)] += 1
            keep.append((tor, x.tolist(), n, len(s.tac)))
        print("  tachyons by (power of the turn, energy)", dict(c), round(time.time() - t, 1), "s")
        print("  how many tachyons: orbits", sorted(least.items())[:6], flush=True)
        res[nm] = keep
        pickle.dump(keep, open(Path(os.environ["NOSUSY13"]) / f"{nm}.lst", "wb"))


def census(nm, start="0", seconds="50"):
    """net fermions of every element of the list, tachyons or not: closest to three families"""
    M, t0 = string(nm), time.time()
    keep = pickle.load(open(Path(os.environ["NOSUSY13"]) / f"{nm}.lst", "rb"))
    f = Path(os.environ["NOSUSY13"]) / f"{nm}.net"
    out = pickle.load(open(f, "rb")) if f.exists() and start != "0" else {}
    D, _, _ = candidates(M, 0)
    n = int(start)
    while n < len(keep) and time.time() - t0 < float(seconds):
        tor, x, size, tac = keep[n]
        s = Split(M, np.array(x) @ D / 2, tor, ("fermion", "none"))
        cf = content(M, np.array([z[2] for z in s.fer]))
        out[n] = tac, net(cf), sum(v for k, v in cf.items() if loose(*k)), max(cf["3w", 1.], cf["3bw", -1.])
        n += 1
    pickle.dump(out, open(f, "wb"))
    std = {k for k in FAM}
    clean = [(k, v[0], v[1], v[2]) for k, v in out.items() if set(v[1]) <= std]
    print(nm, "done", n, "of", len(keep), "| only whole families net:", len(clean), "| three:", [(k, t, l) for k, t, c, l in clean if c == FAM][:12], "| others", C((str(sorted(c.values())), t) for k, t, c, l in clean if c != FAM), flush=True)


def charges(nm, start="0", seconds="50", kmax="1.7", most="0"):
    """tachyon-free elements with net Q = 3 and net 3b = 6: every hypercharge that gives exactly three net families"""
    from nosusy_e6_scan import orient, solve, species
    from nosusy_z3_class import algebra
    M, t0 = string(nm), time.time()
    keep = pickle.load(open(Path(os.environ["NOSUSY13"]) / f"{nm}.lst", "rb"))
    D, _, _ = candidates(M, 0)
    b = np.linalg.svd(np.vstack([M.P, M.g]), full_matrices=False)[2][:22]
    for n, (tor, x, _, tac) in enumerate(keep):
        if tac > int(most) or n < int(start):
            continue
        if time.time() - t0 > float(seconds):
            print("next", n)
            return
        s = Split(M, np.array(x) @ D / 2, tor)
        P = np.array([z[2] for z in s.fer])
        r = M.g @ s.d
        g = M.g[np.abs(r - np.round(r)) < 1e-6]
        c, q = orient(P, M.c, M.w)
        A, B = np.round(P @ c.T).astype(int), np.round(P @ M.w[0]).astype(int)
        T = int(((A == (0, 1)).all(1) & (B == 0)).sum() - ((A == (1, 0)).all(1) & (B == 0)).sum())
        if q != 3 or T != 6:
            print(nm, n, "net Q", q, "net 3b", T, flush=True)
            continue
        W = np.vstack([b @ g.T]).T
        u, sv, vt = np.linalg.svd(W)
        U = vt[(sv > 1e-8).sum():] @ b                                   # the U(1)s
        U = np.linalg.qr(np.random.default_rng(7).normal(size=(len(U), len(U))))[0] @ U
        sol, cut = solve(species(P, c, M.w, U), len(U), P.sum(0) @ U.T, cap=20000, kmax=float(kmax))
        res = []
        for y, F in sol:
            Y = y @ U
            fr = np.abs(P @ M.w[0] / 2 + P @ Y - 2 * (P @ (c[0] + 2 * c[1])) / 3)
            res.append((round(float(2 * Y @ Y), 4), len(F), int((np.abs(fr - np.round(fr)) > 1e-3).sum()), tuple(np.round(Y, 9)), tuple(map(tuple, c))))
        res.sort()
        path = Path(os.environ["NOSUSY13"]) / f"{nm}.Y{kmax}"
        old = pickle.load(open(path, "rb")) if path.exists() else {}
        pickle.dump(old | {n: res}, open(path, "wb"))
        print(nm, n, "tachyons", tac, "net Q", q, "net 3b", T, "unbroken", "+".join(a for a, _ in algebra(g)), "u1", len(U), "| hypercharges", len(sol), "search cut" if cut else "complete", "(k_Y, free directions, loose fermions):", [x[:3] for x in res][:7], flush=True)


B0 = {"Y": 41 / 6, "2": -19 / 6, "3": -7.}


def shift(cf, cs):
    """what the fields beyond the known particles and one Higgs doublet add to (b_Y, b_2, b_3); cs counts r0 = 0 states (two per complex scalar)"""
    out = np.zeros(3)
    for c, w in ((cf, 2 / 3), (cs, 1 / 6)):
        for (nm, y6), n in c.items():
            d2, col = 1 + nm.count("w"), nm.replace("w", "")
            d3, t3 = (3, .5) if col in ("3", "3b") else (8, 3.) if col == "8" else (1, 0.)
            t2 = {1: 0., 2: .5, 3: 2.}[d2]
            out += w * n * np.array([d2 * d3 * (y6 / 6)**2, d3 * t2, d2 * t3])
    return out - np.array([41 / 6, 4 + 1 / 6, 4.])


def confined(P, fr, al):
    """hidden factors whose confinement leaves only whole charges: the fraction must be a character of the centre of the hidden group; None if there is none"""
    import itertools
    ph = []
    for _, x in al:
        W = np.linalg.inv(np.round(x @ x.T))
        o = [next(m for m in range(1, 13) if np.abs(m * w - np.round(m * w)).max() < 1e-6) for w in W]
        k = int(np.argmax(o))
        ph.append((max(o), P @ x.T @ W[k]))
    best = None
    for cs in itertools.product(*[range(n) for n, _ in ph]):
        t = fr - sum((c * p for c, (_, p) in zip(cs, ph, strict=True)), np.zeros(len(P)))
        if np.abs(t - np.round(t)).max() < 1e-3:
            on = [al[i][0] for i, c in enumerate(cs) if c]
            best = on if best is None or len(on) < len(best) else best
    return best


A0, BSM = np.array([98.4, 29.6, 8.5]), np.array([41 / 6, -19 / 6, -7.])


def forces(nm="M40", n="719"):
    """one loop: 1/alpha (Y, 2, 3) = A0 - b X, X = ln(M / 91.2) / 2 pi.  Known particles only, and with every field of the element at one common mass; tree-level string scale 5.27e17 g GeV; nothing fitted"""
    X = lambda m: np.log(m / 91.2) / 2 / np.pi                          # noqa: E731
    for k in (1.29, 1.4, 1.5, 1.549, 5 / 3):
        x = (A0[0] - k * A0[1]) / (BSM[0] - k * BSM[1])
        a = A0 - BSM * x
        M = 2.7e17
        for _ in range(30):
            q = A0 - BSM * X(M)
            M = 5.27e17 * (4 * np.pi / q[1])**.5
        print(f"known particles, k_Y {k:.3f}: hypercharge and weak force meet at {91.2 * np.exp(2 * np.pi * x):.1e} GeV, 1/a_2 {a[1]:.1f}, 1/a_3 {a[2]:.1f} (misses by {a[2] - a[1]:+.1f}); at the string scale {M:.1e}: 1/a_Y {q[0]:.1f}, asked {k * q[1]:.1f} (misses by {k * q[1] - q[0]:+.1f}), 1/a_2 {q[1]:.1f}, 1/a_3 {q[2]:.1f}")
    M_ = string(nm)
    tor, x, *_ = pickle.load(open(Path(os.environ["NOSUSY13"]) / f"{nm}.lst", "rb"))[int(n)]
    D, _, _ = candidates(M_, 0)
    s = Split(M_, np.array(x) @ D / 2, tor)
    cf, cs = (content(M_, np.array([z[2] for z in l])) for l in (s.fer, s.sca))
    k, db = 2 * M_.Y @ M_.Y, shift(cf, cs)
    print(nm, n, f"k_Y {k:.3f}", "extra b (Y, 2, 3)", db.round(2).tolist())
    for m in (1e3, 1e10, 1e13, 1e15, 1e16, 1e17):
        M = 2.7e17
        for _ in range(200):
            a = A0 - BSM * X(M) - db * max(0, X(M) - X(m))
            if a.min() <= 0:
                break
            M = 5.27e17 * (4 * np.pi / a[1])**.5
        x = [91.2 * np.exp(2 * np.pi * z) for z in np.arange(0, 6, .001) if (A0 - BSM * z - db * max(0, z - X(m))).min() <= 0][:1]
        print(f"   all extra fields at {m:.0e}: " + (f"a coupling blows up at {x[0]:.1e} GeV" if a.min() <= 0 else f"string scale {M:.1e}: 1/a {a.round(1).tolist()}, 1/a_Y asked {k * a[1]:.1f}, misses {k * a[1] - a[0]:+.1f} and 1/a_3 - 1/a_2 = {a[2] - a[1]:+.1f}"))
    part = {}
    for c, tag in ((cf, "fermion"), (cs, "scalar")):
        for key, v in c.items():
            q = min(key, conj(*key))
            z = (C({key: v}), C()) if tag == "fermion" else (C(), C({key: v}))
            part[tag, q] = part.get((tag, q), 0) + shift(*z) - shift(C(), C())
    print("   what each kind adds to (1/a_Y - k/a_2, 1/a_Y - k/a_3) per unit of X; both have to grow (known families included)")
    for (tag, q), b in sorted(part.items(), key=lambda t: -abs(t[1][0])):
        if abs(b).max() > .3:
            print("     ", tag, q[0], f"6Y {abs(q[1]):g}", "loose" if loose(*q) else "whole", "b", b.round(2).tolist(), "->", round(float(-b[0] + k * b[1]), 2), round(float(-b[0] + k * b[2]), 2))


def look(nm, n, kmax="", which="0"):
    """one element: tachyons, content, first-order masses, contributions to the forces.  kmax empty: stored hypercharge; else the hypercharge number `which` found by charges"""
    from nosusy_z3_class import algebra
    M = string(nm)
    n = int(n)
    tor, x, size, tac = pickle.load(open(Path(os.environ["NOSUSY13"]) / f"{nm}.lst", "rb"))[n]
    D, _, _ = candidates(M, 0)
    s = Split(M, np.array(x) @ D / 2, tor)
    if kmax:
        kY, free, _, Y, c = pickle.load(open(Path(os.environ["NOSUSY13"]) / f"{nm}.Y{kmax}", "rb"))[n][int(which)]
        M.Y, M.c = np.array(Y), np.array(c)
    F, B, T = (np.array([z[2] for z in l]).reshape(-1, M.L.off[-1]) for l in (s.fer, s.sca, s.tac))
    r = M.g @ s.d
    g = M.g[np.abs(r - np.round(r)) < 1e-6]
    al = [(a, z) for a, z in algebra(g) if np.abs(z @ M.w.T).max() < 1e-6 and np.abs(z @ M.c.T).max() < 1e-6]
    cf, cs, ct = content(M, F), content(M, B), content(M, T)
    fr = [(p @ M.w[0] / 2 + p @ M.Y - 2 * (p @ (M.c[0] + 2 * M.c[1])) / 3) for p in np.vstack([F, B, T])]
    fr = np.array(fr)
    fr = np.round(fr - np.round(fr), 4)
    print(f"## {nm} element {n} sign {tor} k_Y {2 * M.Y @ M.Y:.4f} hidden", "+".join(a for a, _ in al), "| tachyons", tac, {k[0] + f" {k[1]:g}": v for k, v in ct.items()}, "neutral under all hidden groups:", int((np.abs(T @ np.vstack([z for _, z in al]).T) < 1e-6).all(1).sum()) if len(T) else "-")
    print("   net", {k[0] + f" {k[1]:g}": v for k, v in net(cf).items()}, "THREE" if net(cf) == FAM else "", "| loose: fermions", int((fr[:len(F)] != 0).sum()), "scalars", int((fr[len(F):len(F) + len(B)] != 0).sum()), "fractions", dict(C(np.abs(fr).tolist())))
    print("   confining groups that leave whole charges:", confined(np.vstack([F, B, T]), fr, al))
    nice = lambda c: {k[0] + f" {k[1]:g}": v for k, v in sorted(c.items()) if not loose(*k)}      # noqa: E731
    print("   whole fermions", nice(cf), "\n   whole scalars", nice(cs))
    b = shift(cf, cs)
    print("   extra (b_Y, b_2, b_3) of all fields", np.round(b, 2).tolist(), "gauge part standard")
    # first-order masses: two fermions and one scalar, sum p = 0, sum k = 0, sum r (internal) = 0
    key = lambda p, k, r: tuple(np.round(np.r_[p, k, r[1:]] * 60).astype(int).tolist())        # noqa: E731
    at = collections.defaultdict(list)
    for i, z in enumerate(s.sca):
        at[key(-z[2], -z[3], -z[4])].append(i)
    a_, b_ = np.round(F @ M.c.T).astype(int), np.round(F @ M.w[0]).astype(int)
    y = np.round(6 * F @ M.Y, 2) + 0.
    pick = lambda c, w, q: np.flatnonzero((a_ == c).all(1) & (b_ == w) & (np.abs(y - q) < .02))     # noqa: E731
    sets = {"up": (pick((1, 0), -1, 1), pick((-1, 0), 0, -4)), "down": (pick((1, 0), 1, 1), pick((-1, 0), 0, 2)), "lepton": (pick((0, 0), 1, -3), pick((0, 0), 0, 6))}
    for k, (I, J) in sets.items():
        m = collections.defaultdict(set)
        for i in I:
            for j in J:
                u, v = s.fer[i], s.fer[j]
                for h in at.get(key(u[2] + v[2], u[3] + v[3], u[4] + v[4]), []):
                    m[h].add((int(i), int(j)))
        rk = {}
        for h, z in m.items():
            A = np.zeros((len(F), len(F)))
            for i, j in z:
                A[i, j] = 1
            rk[h, s.sca[h][0], s.sca[h][1]] = (len(z), int(np.linalg.matrix_rank(A)), [(s.fer[i][:2], s.fer[j][:2]) for i, j in sorted(z)][:3], sorted(z)[:3])
        print("  ", k, len(I), "x", len(J), "| masses for each Higgs component (terms, rank, sectors, pairs):", {str(h): v for h, v in rk.items()} or "none")
        # one more neutral scalar N: sum p = 0, sum k + (a root of E6) = 0, sum r (internal) = one unit vector (the supercurrent); allowed by the rule, the size is not computed
        H = [h for h, z in enumerate(s.sca) if tuple(np.round(z[2] @ M.c.T).astype(int)) == (0, 0) and abs(z[2] @ M.w[0]) > .5 and abs(6 * abs(z[2] @ M.Y) - 3) < .02]
        N = [h for h, z in enumerate(s.sca) if np.abs(np.r_[z[2] @ M.c.T, z[2] @ M.w[0], z[2] @ M.Y]).max() < 1e-6 and np.abs(z[2]).max() > 1e-6]
        two = collections.defaultdict(set)
        nq = np.array([s.sca[h][2] for h in N]).reshape(-1, F.shape[1])
        nk, nr = np.array([s.sca[h][3] for h in N]).reshape(-1, 8), np.array([s.sca[h][4][1:] for h in N]).reshape(-1, 3)
        for i in I:
            for j in J:
                u, v = s.fer[i], s.fer[j]
                for h in H:
                    z = s.sca[h]
                    for m_ in np.flatnonzero(np.abs(nq + u[2] + v[2] + z[2]).max(1) < 1e-5):
                        t, q = nk[m_] + u[3] + v[3] + z[3], nr[m_] + u[4][1:] + v[4][1:] + z[4][1:]
                        if abs(t @ t - 2) < 1e-5 and abs(q @ q - 1) < 1e-5:
                            two[tuple(np.round(z[2], 3))].add((int(i), int(j)))
        print("      with one more neutral field: (pairs, rank) for each Higgs", sorted({(len(z), int(np.linalg.matrix_rank(np.array([[float((i, j) in z) for j in J] for i in I]) * np.random.default_rng(1).uniform(1, 2, (len(I), len(J)))))) for z in two.values()}) or "none")
    sys.stdout.flush()


def looks(*spec):
    """look for many: M40:719  M47:586:1.67:0"""
    for x in spec:
        nm = x.split(":")[0]
        M = string(nm)
        Y, c = M.Y, M.c
        look(*x.split(":"))
        M.Y, M.c = Y, c


def brief(nm, most="0"):
    M = string(nm)
    keep = pickle.load(open(Path(os.environ["NOSUSY13"]) / f"{nm}.lst", "rb"))
    D, _, _ = candidates(M, 0)
    for n, (tor, x, _, tac) in enumerate(keep):
        if tac > int(most):
            continue
        s = Split(M, np.array(x) @ D / 2, tor)
        F, B = np.array([z[2] for z in s.fer]), np.array([z[2] for z in s.sca])
        cf, cb = content(M, F), content(M, B)
        lf, lb = (sum(v for k, v in c.items() if loose(*k)) for c in (cf, cb))
        f = lambda c: {k[0] + f" {k[1]:g}": v for k, v in sorted(c.items()) if k != ("1", 0.)}    # noqa: E731
        print(nm, n, "sign", tor, "| tachyons", tac, f"| anomaly {anomaly(M, F)[0]:.1g}", "| loose", lf, lb, "| THREE" if net(cf) == FAM else "| net " + str(f(net(cf))), "|", {k: v for k, v in f(cf).items()} if lf + lb == 0 else "", "| Hu", cb["1w", 3.], flush=True)


def show(nm, most="0"):
    M = string(nm)
    keep = pickle.load(open(Path(os.environ["NOSUSY13"]) / f"{nm}.lst", "rb"))
    D, _, _ = candidates(M, 0)
    for n, (tor, x, size, tac) in enumerate(keep):
        if tac > int(most):
            continue
        s = Split(M, np.array(x) @ D / 2, tor)
        F, B = np.array([z[2] for z in s.fer]), np.array([z[2] for z in s.sca])
        cf, cb, ct = content(M, F), content(M, B), content(M, np.array([z[2] for z in s.tac]))
        r = M.g @ s.d
        print(nm, n, "sign", tor, "orbit", size, "d^2", round(float(s.d @ s.d), 3), "| tachyons", tac, dict(ct), "| fermions", len(F), "scalar states", len(B), "| gauge roots left", int((np.abs(r - np.round(r)) < 1e-6).sum()), "of", len(M.g))
        print("   anomaly", [f"{z:.2g}" for z in anomaly(M, F)], "| by sector", dict(C((z[0], z[1]) for z in s.fer)), dict(C((z[0], z[1]) for z in s.sca)))
        print("   net fermions", {k[0] + f" {k[1]:g}": v for k, v in net(cf).items()}, "| three families", net(cf) == FAM)
        print("   loose fermions", {k[0] + f" {k[1]:g}": v for k, v in cf.items() if loose(*k)}, "scalars", {k[0] + f" {k[1]:g}": v for k, v in cb.items() if loose(*k)})
        print("   fermions", {k[0] + f" {k[1]:g}": v for k, v in sorted(cf.items()) if not loose(*k)})
        print("   scalars ", {k[0] + f" {k[1]:g}": v for k, v in sorted(cb.items()) if not loose(*k)}, flush=True)


def control():
    """nothing lost: sectors a and 6 - a give conjugate states, for tachyons and scalars"""
    for nm in STR:
        M, bad = string(nm), 0
        D, S, _ = candidates(M, 0)
        n2 = ((S @ D)**2).sum(1) / 4
        S = S[np.abs(n2 - np.round(n2)) < 1e-6]
        for x in S[:: len(S) // 12]:
            s = Split(M, x @ D / 2, 0)
            for T in (s.tac, s.sca):
                key = lambda z, g: (g * z[0] % 6, z[1], *np.round(g * 60 * np.r_[z[2], z[3], z[4]]).astype(int).tolist())    # noqa: E731
                bad += C(key(z, 1) for z in T) != C(key(z, -1) for z in T)
        print(nm, "lists that are not their own conjugate:", bad, "of 24+", flush=True)


def rights():
    for a in range(6):
        for b in (0, 1):
            c = C(("boson" if x[3] else "fermion", x[4], "r0 0" if abs(x[6]) < .1 else "r0 !=0") for x in right(a, b))
            print("sector", (a, b), {str(k): v for k, v in sorted(c.items(), key=str)})


def whole():
    """tachyon-free elements with three net families: is there a listed hypercharge whose fractions a hidden group confines?"""
    from nosusy_z3_class import algebra
    for nm in ("M39", "M40", "M47"):
        M = string(nm)
        keep = pickle.load(open(Path(os.environ["NOSUSY13"]) / f"{nm}.lst", "rb"))
        D, _, _ = candidates(M, 0)
        for n, res in pickle.load(open(Path(os.environ["NOSUSY13"]) / f"{nm}.Y1.67", "rb")).items():
            if not res:
                continue
            s = Split(M, np.array(keep[n][1]) @ D / 2, keep[n][0])
            P = np.array([z[2] for z in s.fer + s.sca])
            r = M.g @ s.d
            al = [(a, z) for a, z in algebra(M.g[np.abs(r - np.round(r)) < 1e-6]) if np.abs(z @ M.w.T).max() < 1e-6 and np.abs(z @ M.c.T).max() < 1e-6]
            out = C()
            for _, free, _, Y, c in res:
                fr = P @ M.w[0] / 2 + P @ np.array(Y) - 2 * (P @ (np.array(c[0]) + 2 * np.array(c[1]))) / 3
                out[free, str(confined(P, fr, al))] += 1
            print(nm, n, "k_Y", sorted({x[0] for x in res}), "(free directions, confining groups): number", dict(out), flush=True)


def rule(*names):
    """the counting rule against the lists, and the cubic sums of every kept spectrum"""
    for nm in names or STR:
        M, S = string(nm), Path(os.environ["NOSUSY13"])
        keep, net_ = pickle.load(open(S / f"{nm}.lst", "rb")), pickle.load(open(S / f"{nm}.net", "rb"))
        D, _, _ = candidates(M, 0)
        w, t = np.array([k[2] for k in keep]), np.array([k[3] for k in keep])
        print(nm, f"tachyons: mean over orbits {t.mean():.2f}, over elements {np.average(t, weights=w):.2f}; elements without {w[t == 0].sum() / w.sum():.4f}; exp(-mean) {np.exp(-np.average(t, weights=w)):.4f}")
        V, out = E.vec(M.L, M.V), []
        for n, (tor, x, _, tac) in enumerate(keep):
            if tac and net_[n][1] != FAM:
                continue
            d = np.array(x) @ D / 2
            a = anomaly(M, np.array([z[2] for z in Split(M, d, tor, ("fermion", "none")).fer]))
            out.append((tac, sum(len(coset(M.L, u, V + d, 5 / 3)) for u, _ in M.L.star), a[0], round(a[1], 4)))
        print("   kept", len(out), f"worst cubic sum {max(o[2] for o in out):.1e} ratio", sorted({o[3] for o in out}), "| (tachyons, vectors of norm 5/3)", sorted(o[:2] for o in out), flush=True)


def old():
    """the 18 one-copy survivors of build-nosusytop: vectors of norm 5/3 in w, wt, wtt and how many have the phase of the tachyon"""
    from build_nosusytop import dot, sector
    for r in json.load(open(Path(__file__).resolve().parents[1] / "data" / "build_nosusytop.json")):
        V1, V2, d = ([np.array(x) for x in r[k]] for k in ("V1_18", "V2_18", "d_quarters"))
        out = []
        for a in range(3):
            g = [V2[b] + a * V1[b] for b in range(3)]
            P, _ = sector(g, d, V1, V2, 60)
            q = (sum(P[:, b] @ V1[b] for b in range(3)) - 3 * dot(g, V1)) // 162 % 3
            out.append((len(P), int(((q - r["phase"]) % 3 == 0).sum())))
        print(r["n"], "mother", r["string"], "d norms", [round(float(x @ x) / 16, 2) for x in d], out, flush=True)


if __name__ == "__main__":
    {"control": lambda *_: control(), "right": lambda *_: rights(), "lists": lambda *a: lists(a or STR), "show": show, "brief": brief, "census": census, "charges": charges, "look": look, "looks": looks, "whole": lambda *_: whole(), "rule": rule, "old": lambda *_: old(), "forces": forces}[sys.argv[1]](*sys.argv[2:])
