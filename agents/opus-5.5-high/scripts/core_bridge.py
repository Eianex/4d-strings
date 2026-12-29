# ruff: noqa: E501, E741
r"""CORE-4: the bridge between the four planes, the order-6 element and matter  (task core-bridge, R10760-R10772).   Run: python core_bridge.py [OUT.json], about half a minute.

1 turns:   every lattice rotation of three planes whose NS vacuum is -1/6.
2 planes:  the lattice of the four interchangeable planes S = A2 x D4 has no symmetry with the angles (0, 1/6, 1/6, 1/3); the frame 1, i-j, i+j+k, i+j-2k of D4 has norms 1, 2, 3, 6.
3 element: the product of cycles 2, 3, 6 inside E8 is conjugate to exp(2 pi i Y), Y the SU(5) hypercharge; what its powers leave.
4 string:  E8 x E8 x E6 with that element in both E8, right turn (1/6, 1/6, 1/3): spectrum, couplings, charges.
5 copies:  number of equal copies the right side can give in each sector, for every string with this turn and no left turn.
"""
import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q

import numpy as np
from sixth_susy_engine import FLOW, RIGHT, ST, cubics
from sympy import cyclotomic_poly, totient
from turn_theorem_spectrum import L8, LX, String, reduce4, right_fermions

TOL = 1e-6
OUT = {}


def turns():
    from math import gcd
    orders = [n for n in range(1, 31) if totient(n) <= 6]
    angles = {n: sorted(Q(j, n) for j in range(n // 2 + 1) if gcd(j, n) == 1 or n == 1) for n in orders}     # t in [0, 1/2]
    size = {n: int(totient(n)) for n in orders}
    out = []

    def rec(i, left, c):
        if left == 0:
            t = []
            for n, m in c.items():
                if size[n] == 1 and m % 2:
                    return
                t += angles[n] * (m // 2 if size[n] == 1 else m)
            t.sort()
            if sum(t) == Q(2, 3):
                det = int(np.prod([int(cyclotomic_poly(n, 1)) ** m for n, m in c.items()]))
                out.append((t, det, t[2] == t[0] + t[1]))
            return
        for j in range(i, len(orders)):
            n = orders[j]
            for m in range(1, left // size[n] + 1):
                rec(j + 1, left - m * size[n], {**c, n: m})
    rec(0, 6, {})
    print("1. three internal planes, lattice rotations with NS vacuum -1/6")
    for t, det, s in sorted(out):
        first = min(Q(1, 2) - y for y in t)
        print("   ", *t, "| det(1 - turn)", det, "| first fermion", first, "| supersymmetric", s)
    OUT["turns"] = [{"angles": [str(y) for y in t], "det": d, "susy": bool(s)} for t, d, s in sorted(out)]


def planes():
    d4 = [np.array(r) for r in ((1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1))]
    R = [np.array(v) for v in itertools.product((-1, 0, 1), repeat=4) if sum(abs(y) for y in v) == 2]
    # Aut(D4): images of the simple roots with the same Gram matrix
    B = np.array(d4)
    C = B @ B.T
    auts = []
    for a in R:
        for b in R:
            if a @ b != C[0, 1]:
                continue
            for c in R:
                if a @ c != C[0, 2] or b @ c != C[1, 2]:
                    continue
                for d in R:
                    if (a @ d, b @ d, c @ d) == (C[0, 3], C[1, 3], C[2, 3]):
                        auts.append(np.linalg.solve(B, np.array([a, b, c, d])))
    assert len(auts) == 1152
    c, s = np.cos(np.pi / 3), np.sin(np.pi / 3)
    rot, ref = np.array([[c, -s], [s, c]]), np.diag([1., -1.])
    a2 = [np.linalg.matrix_power(rot, k) @ m for k in range(6) for m in (np.eye(2), ref)]
    key = lambda M: tuple(np.round(np.poly(M), 4) + 0.)   # noqa: E731
    pd = {}
    for M in auts:
        pd.setdefault(key(M), M)
    polys = {key(np.kron(a, M)) for a in a2 for M in pd.values()}
    want = np.eye(8)
    for i, t in enumerate((0, 1, 1, 2)):
        want[2 * i:2 * i + 2, 2 * i:2 * i + 2] = np.linalg.matrix_power(rot, t)
    assert key(want) not in polys
    half = np.diag([1., 1, 1, 1, -1, -1, -1, -1])
    assert key(half) in polys                                                                                # control
    q = np.array([[1, 0, 0, 0], [0, 1, -1, 0], [0, 1, 1, 1], [0, 1, 1, -2]])
    g = q @ q.T
    assert (g == np.diag([1, 2, 3, 6])).all()
    share = [[str(Q(int(q[m, i])**2, int(g[m, m]))) for m in (1, 2, 3)] for i in (1, 2, 3)]
    print("2. O(A2 x D4):", len(polys), "characteristic polynomials; the turn (0, 1/6, 1/6, 1/3) is none of them.  Frame norms 1, 2, 3, 6; share of each plane in the modes (2, 3, 6):", share)
    OUT["planes"] = {"polynomials": len(polys), "turn present": False, "shares": share}


def simples(R):
    f = R @ np.random.default_rng(3).normal(size=R.shape[1])
    P = R[f > 0]
    S = {tuple(np.round(y, 3) + 0.) for y in P}
    return np.array([y for y in P if not any(tuple(np.round(y - z, 3) + 0.) in S for z in P)])


def chains(S0):
    A = np.round(S0 @ S0.T).astype(int)
    left, comps = set(range(len(S0))), []
    while left:
        st = [left.pop()]
        c = set(st)
        while st:
            i = st.pop()
            for j in list(left):
                if A[i, j]:
                    left.discard(j)
                    c.add(j)
                    st.append(j)
        seq = [min(i for i in c if sum(A[i, j] != 0 for j in c if j != i) <= 1)]
        while n := [j for j in c if A[seq[-1], j] and j not in seq]:
            seq.append(n[0])
        comps.append(S0[seq + [j for j in c if j not in seq]])
    return sorted(comps, key=len, reverse=True)


def census(y):
    """Dimensions of the eigenspaces of exp(2 pi i y) on the 248."""
    c = Counter((np.round(6 * (L8.R @ y)).astype(int) % 6).tolist())
    c[0] += 8
    return [c[k] for k in range(6)]


def element():
    w = L8.W[int(np.argmax((L8.W * L8.W).sum(1)))]
    v = w / 6
    assert abs(v @ v - 5 / 6) < TOL
    groups = {k: [len(c) for c in chains(simples(L8.R[np.abs(k * L8.R @ v - np.round(k * L8.R @ v)) < TOL]))] for k in (1, 2, 3)}
    A5, A2, A1 = chains(simples(L8.R[np.abs(L8.R @ v - np.round(L8.R @ v)) < TOL]))
    rho = lambda S: np.linalg.solve(S @ S.T, S).sum(0)   # noqa: E731
    y = rho(A5) / 6 + rho(A2) / 3 + rho(A1) / 2                                                               # cyclic shift in SU(n) = diag of n-th roots = rho / n
    z = np.round(6 * y @ L8.W.T, 6)
    assert np.abs(z - np.round(z)).max() < 1e-5 and abs(y @ y - 5 / 6) < TOL and census(y) == census(v) == [46, 36, 45, 40, 45, 36]
    assert len(L8.near(y, 5 / 6)) == len(L8.near(v, 5 / 6)) == 6
    Y = L8.near(v, 5 / 6)[0]                                                                                   # a minimal vector of E8 + v
    f = A5 @ Y
    print("3. cycles 2, 3, 6 in E8: y^2 =", round(y @ y, 6), "eigenspaces", census(y), "; ranks of what exp(y), exp(2y), exp(3y) leave:", groups, "; lightest vectors 6, labels under the A5:", np.round(f).astype(int).tolist())
    assert max(np.abs(A2 @ Y).max(), np.abs(A1 @ Y).max()) < TOL and Counter(np.round(np.abs(f)).astype(int).tolist())[1] in (1, 2)
    five = [r for r in L8.R if abs(r @ Y) < TOL]
    d = [len(c) for c in chains(simples(np.array(five)))]
    print("   centraliser of the vector Y itself:", d, "; k_Y = 2 Y^2 =", round(2 * Y @ Y, 6), "; 6Y on the 248:", sorted(Counter(np.round(6 * L8.R @ Y).astype(int).tolist()).items()))
    OUT["element"] = {"eigenspaces": census(v), "groups of g, g^2, g^3 (ranks)": groups, "centraliser of Y": d}
    return v


REP = {(0, 0, 0, 0, 0): "1", (1, 0, 0, 0, 0): "6", (0, 0, 0, 0, 1): "6b", (0, 1, 0, 0, 0): "15", (0, 0, 0, 1, 0): "15b", (0, 0, 1, 0, 0): "20", (0, 0): "1", (1, 0): "3", (0, 1): "3b", (0,): "1", (1,): "2", (0,) * 6: "1"}


def string(v):
    S = String("susy6", np.array([v, v, np.zeros(8)]))
    assert S.level() and S.spectrum() is not None                                                             # level matching, no tachyon
    sm = []
    for b in range(2):
        g = L8.R[np.abs(L8.R @ v - np.round(L8.R @ v)) < TOL]
        z = np.zeros((len(g), 24))
        z[:, 8 * b:8 * b + 8] = g
        sm += chains(simples(z))
    z = np.zeros((72, 24))
    z[:, 16:] = LX["E6"].R
    sm += chains(simples(z))
    ch = []
    for a in range(6):
        for p, k, r, b, _ in S.sector(a):
            h = (r + FLOW)[1:]
            if not b and r[0] > 0 and not (a == 0 and h.sum() > 2.9):
                assert abs(h.sum() - 1) < TOL
                ch.append((a, p, k, h))
    P = np.array([c[1] for c in ch])
    rng = np.random.default_rng(1)
    an = max(max(abs(((P @ t)**3).sum()), abs((P @ t).sum())) for t in rng.normal(size=(4, 24)))
    assert an < 1e-8
    # orient colour so that U1, U2 hold (6b, 3, 2) in both blocks
    for b in (0, 1):
        t = sm[3 * b:3 * b + 3]
        for a, p, _, h in ch:
            if a == 0 and h[2] < .1 and min((y @ p).min() for y in sm) > -TOL and (t[2] @ p)[0] > .5:
                if (t[0] @ p)[0] > .5:
                    sm[3 * b] = t[0][::-1]
                if (t[1] @ p)[1] > .5:
                    sm[3 * b + 1] = t[1][::-1]
    tab = defaultdict(Counter)
    for a, p, _, h in ch:
        if min((y @ p).min() for y in sm) > -TOL:
            lab = tuple(REP[tuple(np.round(y @ p).astype(int).tolist())] for y in sm)
            tab[a, lab][tuple(np.round(h, 3).tolist())] += 1
    print("4. string: chiral fields", len(ch), "largest anomaly", f"{an:.0e}", "; fields (SU6, SU3, SU2; SU6, SU3, SU2; E6)")
    rows = []
    for (a, l), h in sorted(tab.items()):
        print("    sector", a, "(" + ",".join(l[:3]) + "; " + ",".join(l[3:6]) + "; " + l[6] + ")", "copies", sum(h.values()), "planes", dict(h) if a == 0 else "")
        rows.append([a, *l, sum(h.values())])
    cu = cubics(ch)
    kinds = Counter("".join(str(ch[i][0]) for i in t) for t in cu)
    print("    cubic terms", dict(kinds))
    s3, s2 = sm[1], sm[2]
    doublet = [i for i, (_, p, _, _) in enumerate(ch) if (np.abs(s3 @ p).max() > .5 and np.abs(s2 @ p).max() > .5)]
    colour = lambda i: np.abs(s3 @ ch[i][1]).max() > .5   # noqa: E731
    used = defaultdict(set)
    for t in cu:
        for i in t:
            if i in doublet:
                o = [j for j in t if j != i]
                used["mass" if sorted(map(colour, o)) == [False, True] else "Q Q D"].add(ch[i][0])
    print("    sectors of the (3, 2) fields:", dict(Counter(ch[i][0] for i in doublet)), "| in a mass term Q q H:", used["mass"], "| only in Q Q D:", used["Q Q D"])

    def ycharges(F, bars=()):
        Y = F.copy()
        for T in (sm[1], sm[2], *bars):
            Y = Y - Y @ np.linalg.pinv(T) @ T
        n = Counter()
        for p in P:
            if (s3 @ p).min() > -TOL and (s2 @ p).min() > -TOL:
                n[tuple(np.round(s3 @ p).astype(int).tolist()), int(round((s2 @ p)[0])) + 1, int(round(6 * float(Y @ p)))] += 1
        net = {}
        for (c, d, y), m in n.items():
            k = m - n.get(((c[1], c[0]), d, -y), 0)
            if k > 0:
                net[f"({'1' if c == (0, 0) else '3' if c == (1, 0) else '3b'},{d}) 6Y={y}"] = k
        return 2 * Y @ Y, net

    r1 = [r for r in L8.R if abs(r @ v - 1 / 6) < TOL]
    Fa = next(np.r_[r, np.zeros(16)] for r in r1 if min((s3 @ np.r_[r, np.zeros(16)]).min(), (s2 @ np.r_[r, np.zeros(16)]).min()) > -TOL)
    if (s3 @ Fa)[1] < .5 or (s2 @ Fa)[0] < .5:
        Fa = -Fa
    frac = lambda F: {a: sorted({round(float((p @ F) % 1), 3) % 1 for s, p, _, _ in ch if s == a}) for a in range(6)}   # noqa: E731
    k1, _ = ycharges(Fa)
    print("    forces in ONE block: k_Y =", round(k1, 4), "; charge + colour third, modulo 1, by sector:", frac(Fa))
    assert all(np.abs(p[8:16]).max() > TOL for s, p, _, _ in ch if s), "every turned state feels the second block"
    sb = next(r for r in L8.R if abs((Fa[:8] @ v + r @ v) % 1) < TOL or abs((Fa[:8] @ v + r @ v) % 1 - 1) < TOL)
    F2 = Fa + np.r_[np.zeros(8), sb, np.zeros(8)]
    k2, net = ycharges(F2)
    print("    whole charges with one more root of the second block: k_Y =", round(k2, 4), frac(F2), "net", net)
    # diagonal forces of the two blocks with whole charges: the exchange of the blocks sends the reading to its conjugate
    F3 = Fa - np.r_[np.zeros(8), Fa[:8], np.zeros(8)]
    n = Counter(tuple(np.round(p[[*range(8, 16), *range(8), *range(16, 24)]] * 6).astype(int)) for p in P)
    assert n == Counter(tuple(np.round(p * 6).astype(int)) for p in P)
    print("    forces on both blocks: levels 2, 2, k_Y =", round(2 * k1, 4), frac(F3), "| exchange of the blocks is a symmetry of the spectrum and sends every charge to minus itself: net families 0")
    OUT["string"] = {"chirals": len(ch), "fields": rows, "cubic": dict(kinds), "one block": {"kY": k1, "fractions": frac(Fa)}, "extra root": {"kY": k2, "net": net}, "both blocks": {"kY": 2 * k1, "k3": 2, "k2": 2, "net": 0}}


def lightest_27(v):
    """Lightest states with charge under the third E8 block (class j != 0 of E6): sector 3, p^2 = 1/2 + 1/2 + 4/3, level 1/6 on both sides; all projections."""
    small = {0: 0., 1: 5 / 3, 2: 4 / 3, 3: 1., 4: 4 / 3, 5: 5 / 3}
    floor = {a: round((4 / 3 + small[a]) / 2 - 1, 4) for a in range(6)}                                       # sector 0 needs an even norm: 4/3 + 8/3, level 1
    S = String("susy6", np.array([v, v, np.zeros(8)]))
    A, V2, n = L8.near(3 * v, .5), S.V2, Counter()
    t = reduce4(3 * ST.s)
    lift = 3 * ST.s - t                                                                                      # phases use the true shift
    assert abs(lift.sum() % 2) < TOL
    for j, w in enumerate(ST.Lx.classes):
        B = ST.Lx.near(w, 4 / 3)
        B = B[(B * B).sum(1) > 1]
        for b in (True, False):
            for k in ST.Lx.near(w + 3 * ST.x, 4 / 3):
                for r in right_fermions(t, b, 4 / 3):
                    if abs((k @ k + r @ r) / 2 - 2 / 3) < TOL and j:
                        ph = (A @ v)[:, None] + (A @ v)[None] - k @ ST.x - r @ ST.s - 3 * V2 / 2
                        n[("scalar or vector" if b else "fermion"), round(float(r[0]), 1)] += int((np.abs(ph - np.round(ph)) < 1e-5).sum()) * len(B)
    n = {str(a): m for a, m in n.items() if m}
    print("   class of E6: lowest left level by sector", floor, "; states with no oscillator at level 1/6 of sector 3 (kind, helicity):", n)
    OUT["class of E6"] = {"floor": floor, "level 1/6": n}


def copies():
    out = {}
    for a in range(6):
        n = Counter()
        for c, _, r, b, e, ph in RIGHT[a]:
            h = (r + FLOW)[1:]
            if abs(e) < TOL and not b and r[0] > 0 and not (a == 0 and h.sum() > 2.9):
                n[c, round(36 * ph) % 36] += 1
        out[a] = {f"class {c}, phase {p}/36": m for (c, p), m in sorted(n.items())}
    top = {a: max(m.values()) for a, m in out.items() if m}
    print("5. equal copies of one left momentum, by sector:", {a: sorted(m.values()) for a, m in out.items()}, "| largest", top)
    OUT["copies"] = {str(a): sorted(m.values()) for a, m in out.items()}


if __name__ == "__main__":
    turns()
    planes()
    v = element()
    string(v)
    lightest_27(v)
    copies()
    if len(sys.argv) > 1:
        json.dump(OUT, open(sys.argv[1], "w"), indent=1, default=str)
