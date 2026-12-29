# ruff: noqa: E501, E741
r"""CORE-10: what tells 1/72 + 1/144 from the undivided common charge  (report core-split.md, R10880 to R10899).

  turns    the nine lattice turns with one still plane and one charge of each kind: levels of sector 1, still planes of the powers, untwisted particles when g = exp(2 pi i Y)
  fields   the common charge (one boson) against the plane turned by 1/6: same vacuum energy, different states
  group    symmetries of the right lattice that commute with the turn and do not touch the glue: order, and how they act on the three planes
  copies   turn (1, 1, 2)/6: states per sector of the right side, and which copies enter the three-field terms
  weil     the nine-element clock-and-shift group of sector 2 and its splitting 3 = 2 + 1
  strings  the same left element exp(2 pi i Y) in both E8 with right turns of order 6, 6, 12 and 3: spectra
  twelve   the turn of order 12 with the same left element is the string of order 6 (levels up to 1/3); the power that acts on the right only gives back all the supersymmetry
  oneside  the powers that act on the left only give back 480 charged gauge bosons
  order    level matching of the element Y (one block, two blocks) against every turn; smallest E8 element that leaves colour and weak force as separate factors
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_split.py turns | fields | group | copies | weil | strings | twelve | oneside | order
"""
import itertools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, lcm

import numpy as np

H = F(1, 2)
NINE = [(6, 1, 1, 2), (8, 1, 2, 3), (12, 1, 4, 5), (7, 1, 2, 3), (12, 1, 5, 6), (8, 1, 3, 4), (6, 1, 2, 3), (4, 1, 1, 2), (3, 1, 1, 1)]


def signed(n, a, b, c):
    """(0, a, b, -(a + b)) / n: the sum of the three angles is zero (for (1,1,1)/3 the last one is -2/3)."""
    return F(a, n), F(b, n), -F(a + b, n)


def small(t):
    """angle in [0, 1/2] of the plane."""
    t = t % 1
    return min(t, 1 - t)


def level(t, r):
    """NS or R energy of the state exp(i r.H) in the sector with turn t, bosons in their ground state."""
    x = sum(small(y) * (1 - small(y)) / 2 for y in t)
    return sum(y * y for y in r) / 2 + x - H


def turns():
    print("order angles | NS vacuum, first boson, first fermion | lightest massive matter scalar, lightest state with a space index in sector 1 | powers with one still inner plane")
    for n, a, b, c in NINE:
        t = signed(n, a, b, c)
        grid = [(F(k0), k1 + t[0], k2 + t[1], k3 + t[2]) for k0 in (-1, 0, 1) for k1 in range(-2, 3) for k2 in range(-2, 3) for k3 in range(-2, 3)]
        vac = min(level(t, r) for r in grid)
        odd = [r for r in grid if (sum(r) % 2) == 1]
        massless = [r for r in odd if level(t, r) == 0]
        # bosonic oscillators cost the angles; keep the GSO-odd states; matter = no space index
        s1 = min(small(y) for y in t)
        W = min(level(t, r) for r in odd if r[0])
        assert W == max(t[0] + t[1], -t[2]) and vac == max(-H + sum(map(small, t)) / 2, vac)
        assert len(massless) == 1 and all(level(t, r) >= 0 for r in odd)
        fixed = defaultdict(list)
        for k in range(1, n):
            still = [i + 1 for i, y in enumerate(t) if (k * y).denominator == 1]
            if len(still) == 1:
                fixed[still[0]].append(k)
        who = {F(1, 6): "Q", F(1, 3): "colour triplet, no weak charge", H: "weak doublet, no colour"}
        U = [who.get(small(y), "-") for y in t]
        print(n, (a, b, c), "|", vac, s1, H - max(map(small, t)), "|", s1, W, "| planes", dict(fixed), "| untwisted with g = exp(2 pi i Y):", U)


def fields(top=6):
    """Generating functions in steps of 1/12 above the vacuum: one boson (common charge, class of W, period 3 charges) and one plane turned by 1/6 (2 bosons, 2 fermions, NS)."""
    n = 12 * top
    def mul(p, q):
        out = [0] * (n + 1)
        for i, x in enumerate(p):
            if x:
                for j in range(n + 1 - i):
                    out[i + j] += x * q[j]
        return out
    one = [1] + [0] * n
    def bosons(p, step0, step):
        for m in range(step0, n + 1, step):
            for i in range(m, n + 1):
                p[i] += p[i - m]
        return p
    def fermions(p, step0, step):
        for m in range(step0, n + 1, step):
            for i in range(n, m - 1, -1):
                p[i] += p[i - m]
        return p
    charge = [0] * (n + 1)
    for q in range(-9, 10):                                   # common charge q (every whole value), energy q^2 / 6
        if 2 * q * q <= n:
            charge[2 * q * q] += 1
    charge = bosons(charge, 12, 12)
    plane = list(one)
    for s in (2, 10):
        plane = bosons(plane, s, 12)                          # 1/6, 5/6
    for s in (4, 8):
        plane = fermions(plane, s, 12)                        # 1/3, 2/3
    show = lambda p: {str(F(i, 12)): x for i, x in enumerate(p[:13]) if x}   # noqa: E731
    print("vacuum of the common charge", -F(1, 24), "; of the plane turned 1/6", 2 * (-F(1, 24) + F(5, 144)) + 2 * (-F(1, 48) + F(1, 144)))
    print("levels above the vacuum, common charge:", show(charge))
    print("levels above the vacuum, plane 1/6    :", show(plane))
    assert charge[:13] != plane[:13]
    t = (F(1, 6), F(1, 6), -F(1, 3))
    for name, r in (("vacuum (removed)", t), ("matter scalar", (t[0], t[1], t[2] + 1)), ("space index", t)):
        q = sum(r)
        rest = sum((y - q / 3)**2 for y in r) / 2 + sum(small(y) * (1 - small(y)) / 2 for y in t)
        print(f"   {name}: common charge {q}, its cost {q * q / 6}; weight of the other eight units {rest}, energy {rest - F(1, 3)}")
    for n_, a, b, c in NINE:
        t = signed(n_, a, b, c)
        rest = sum(y * y for y in t) / 2 + sum(small(y) * (1 - small(y)) / 2 for y in t)
        print("   turn", (a, b, c), "/", n_, ": other eight units on the class with a space index:", rest - F(1, 3))


# ---------------------------------------------------------------- symmetries that commute with the turn
def roots(name):
    e = np.eye(8)
    if name == "E6":
        S = np.array([(e[0] + e[7] - e[1:7].sum(0)) / 2, e[0] + e[1]] + [e[i + 1] - e[i] for i in range(4)])
    elif name == "A2+D4":
        S = np.array([e[0] - e[1], e[1] - e[2], e[2] - e[3], e[2] + e[3], e[4] - e[5], e[5] - e[6]])
    elif name == "D6":
        S = np.array([e[i] - e[i + 1] for i in range(5)] + [e[4] + e[5]])
    elif name == "A6":
        S = np.array([e[i] - e[i + 1] for i in range(6)])
    elif name == "D5+A1":
        S = np.array([e[i] - e[i + 1] for i in range(4)] + [e[3] + e[4], e[5] - e[6]])
    elif name == "A3+A3":
        S = np.array([e[i] - e[i + 1] for i in range(3)] + [e[4 + i] - e[5 + i] for i in range(3)])
    elif name == "D4+A1+A1":
        S = np.array([e[0] - e[1], e[1] - e[2], e[2] - e[3], e[2] + e[3], e[4] - e[5], e[6] - e[7]])
    return S


def weyl(S):
    """All elements of the Weyl group as whole matrices on simple-root coefficients (rows)."""
    C = np.round(S @ S.T).astype(int)
    gens = []
    for i in range(6):
        g = np.eye(6, dtype=int)
        g[:, i] -= C[:, i]
        gens.append(g)
    seen, new = {np.eye(6, dtype=np.int8).tobytes()}, [np.eye(6, dtype=int)]
    out = [np.eye(6, dtype=int)]
    while new:
        nxt = []
        for x in new:
            for g in gens:
                y = x @ g
                k = y.astype(np.int8).tobytes()
                if k not in seen:
                    seen.add(k)
                    nxt.append(y)
        out += nxt
        new = nxt
    return np.array(out)


def eigen(M, S, t):
    """Orthonormal basis (columns) of the eigenspace exp(2 pi i t) of the turn M (rows = images of simple roots), in the ambient space."""
    Q = np.linalg.pinv(S)
    T = Q @ M @ S                                             # x (row) -> x T
    w, v = np.linalg.eig(T.T)
    k = np.abs(w - np.exp(2j * np.pi * t)) < 1e-8
    u, s, _ = np.linalg.svd(v[:, k])
    return u[:, :k.sum()]


def char(t):
    p = np.array([1.])
    for y in t:
        p = np.convolve(p, [1, -2 * np.cos(2 * np.pi * float(y)), 1])
    return np.round(p).astype(int)


def group():
    todo = {"E6": [(6, 1, 1, 2), (12, 1, 4, 5), (3, 1, 1, 1)], "A2+D4": [(6, 1, 2, 3)], "D6": [(8, 1, 2, 3), (4, 1, 1, 2), (12, 1, 5, 6)], "A6": [(7, 1, 2, 3)], "D5+A1": [(8, 1, 3, 4)], "A3+A3": [(4, 1, 1, 2)], "D4+A1+A1": [(4, 1, 1, 2)]}
    for name, ts in todo.items():
        S = roots(name)
        W = weyl(S)
        P = np.array([np.round(np.poly(M)).astype(int) for M in W]) if len(W) < 6000 else None
        if P is None:                                          # traces of powers fix the characteristic polynomial
            P, A = [], W.copy()
            tr = [np.trace(A, axis1=1, axis2=2)]
            for _ in range(5):
                A = A @ W
                tr.append(np.trace(A, axis1=1, axis2=2))
            c = [np.ones(len(W))]
            for k in range(1, 7):
                c.append(-sum(c[k - j] * tr[j - 1] for j in range(1, k + 1)) / k)
            P = np.round(np.array(c).T).astype(int)
        for n, a, b, c in ts:
            t = signed(n, a, b, c)
            hit = np.flatnonzero((P == char(t)).all(1))
            if not len(hit):
                print(f"{name}: order {len(W)}; turn ({a},{b},{c})/{n}: not a symmetry that keeps the glue")
                continue
            w = W[hit[0]]
            Z = W[(W @ w == w @ W).all((1, 2))]
            line = []
            for ang in sorted({y % 1 if y % 1 != H else H for y in t}):
                E = eigen(w, S, float(ang))
                T = np.linalg.pinv(S)[None] @ Z @ S[None]
                R = np.einsum("ia,nij,jb->nab", E.conj(), np.transpose(T, (0, 2, 1)), E)
                chi = np.trace(R, axis1=1, axis2=2)
                img = {tuple((np.round(m, 5) + 0.).ravel().tolist()) for m in R}
                line.append(f"angle {ang}: dimension {E.shape[1]}, irreducible {abs((abs(chi)**2).mean() - 1) < 1e-6}, image of order {len(img)}")
            orders = Counter()
            for z in Z:
                y, k = z, 1
                while not (y == np.eye(6, dtype=int)).all():
                    y, k = y @ z, k + 1
                orders[k] += 1
            comm = (np.einsum("aij,bjk->abik", Z, Z) == np.einsum("bij,ajk->abik", Z, Z)).all((2, 3)).mean() if len(Z) < 700 else float("nan")
            print(f"{name}: Weyl group {len(W)}; turn ({a},{b},{c})/{n}: {len(Z)} commuting symmetries, classes {comm * len(Z):.0f}, orders {dict(sorted(orders.items()))}")
            print("      ", " | ".join(line))


def copies():
    from sixth_susy_engine import FLOW, RIGHT
    st = {}
    for a in range(4):
        d = defaultdict(list)
        for c, k, r, b, e, ph in RIGHT[a]:
            h = (r + FLOW)[1:]
            if abs(e) < 1e-6 and not b and r[0] > 0 and not (a == 0 and h.sum() > 2.9):
                d[c, round(36 * ph) % 36].append((np.round(k, 6), np.round(h, 6)))
        st[a] = d
        print("sector", a, {f"class {c}, phase {p}/36": len(v) for (c, p), v in sorted(d.items())})
    allst = {a: [(len(v), key, i, k, h) for key, v in st[a].items() for i, (k, h) in enumerate(v)] for a in st}
    for trip in ((0, 0, 0), (0, 3, 3), (1, 2, 3), (2, 2, 2), (0, 2, 4)):
        if 4 in trip:
            continue
        n, pat = Counter(), defaultdict(set)
        for x, y, z in itertools.product(*(allst[a] for a in trip)):
            if np.abs(x[3] + y[3] + z[3]).max() < 1e-5 and np.abs(x[4] + y[4] + z[4] - 1).max() < 1e-5:
                n[x[0], y[0], z[0]] += 1
                pat[x[1], y[1], z[1]].add((x[2], y[2], z[2]))
        print("three-field terms", trip, "by number of copies of each field:", dict(n))
        twos = {tuple(sorted(v)) for k, v in pat.items() if sum(len(st[a][q]) == 2 for a, q in zip(trip, k, strict=True)) == 2}
        print("     with two paired fields, index of the copy used:", twos)
        assert all(sum(m == 2 for m in k) % 2 == 0 for k in n)


def weil():
    """N = E6, turn^2 has angles (1/3, 1/3, 1/3 up to sign): the vertex factors of sector 2 depend on E6 / (1 - turn^2) E6*, of order nine."""
    S = roots("E6")
    W = weyl(S)
    tr = np.trace(W, axis1=1, axis2=2)
    t = signed(6, 1, 1, 2)
    w = next(M for M in W[tr == round(2 * sum(np.cos(2 * np.pi * float(y)) for y in t))] if (np.round(np.poly(M)).astype(int) == char(t)).all())
    Z = W[(W @ w == w @ W).all((1, 2))]
    G = np.round(S @ S.T)
    th = w @ w                                                # rows: images of simple roots
    D = (np.eye(6) - th)
    L = np.linalg.inv(G) @ D                                  # generators of (1 - th) E6* in root coefficients
    assert np.abs(3 * L - np.round(3 * L)).max() < 1e-9
    Li = np.linalg.inv(L)
    same = lambda x: np.abs(x @ Li - np.round(x @ Li)).max() < 1e-6   # noqa: E731
    reps = []
    for x in itertools.product((-1, 0, 1), repeat=6):
        if not any(same(np.array(x) - y) for y in reps):
            reps.append(np.array(x))
    assert len(reps) == 9
    # commutator phase: product over the turn of exp(2 pi i j/3 (th^j x).y); alternating form with values in thirds
    form = lambda x, y: int(round(sum(j * (x @ np.linalg.matrix_power(th, j) @ G @ y) for j in range(3)))) % 3   # noqa: E731
    e = next((x, y) for x in reps for y in reps if form(x, y))
    if form(*e) == 2:
        e = e[::-1]
    co = lambda x: (form(x, e[1]), form(e[0], x) % 3)   # noqa: E731
    assert len({co(x) for x in reps}) == 9
    acts = {tuple(np.array([co(e[i] @ z) for i in range(2)]).ravel().tolist()) for z in Z}
    det = {(a * d - b * c) % 3 for a, b, c, d in acts}
    gw = tuple(np.array([co(e[i] @ w) for i in range(2)]).ravel().tolist())
    print(f"sector 2: classes {len(reps)}, one irreducible space of dimension 3; the {len(Z)} commuting symmetries act on the classes as {len(acts)} matrices of determinant {det}: SL(2,3); the turn itself acts as {gw} = -1")
    assert len(acts) == 24 and det == {1} and gw == (2, 0, 0, 2)
    # -1 sends state f(x) to f(-x): even functions on three points = 2, odd = 1
    om = np.exp(2j * np.pi / 3)
    FT = np.array([[om**(i * j) for j in range(3)] for i in range(3)]) / np.sqrt(3)
    Tm = np.diag([om**(2 * i * i % 3) for i in range(3)])
    ev = np.array([[1, 0], [0, 1 / np.sqrt(2)], [0, 1 / np.sqrt(2)]])
    a, b = ev.T @ FT @ ev, ev.T @ Tm @ ev
    print("   on the two even states the generators commute:", np.allclose(a @ b, b @ a), "-> irreducible pair; the odd state is alone")
    assert not np.allclose(a @ b, b @ a)


# ---------------------------------------------------------------- the same left element with other right turns
def cases():
    import turn_theorem_spectrum as T
    old = T.simple
    T.simple = lambda name: roots("A2+D4") if name == "A2D4" else old(name)
    T.LX["A2D4"] = T.Lattice("A2D4")
    six = [0, 1 / 6, 1 / 6, -1 / 3]
    T.CASES["susy6"] = ("E6", 6, six, lambda L: L.rho / 6)
    T.CASES["susy6ii"] = ("A2D4", 6, [0, 1 / 6, 1 / 3, -1 / 2], lambda L: L.W[:4].sum(0) / 6 + L.W[4:].sum(0) / 3)
    T.CASES["susy12"] = ("E6", 12, [0, 1 / 12, 1 / 3, -5 / 12], lambda L: L.rho / 12)
    T.CASES["susy3"] = ("E6", 6, [0, 1 / 3, 1 / 3, -2 / 3], lambda L: L.W[3] / 3)
    return T


def strings():
    T = cases()
    from core_bridge import chains, simples
    w = T.L8.W[int(np.argmax((T.L8.W * T.L8.W).sum(1)))]
    v = w / 6                                                  # exp(2 pi i Y)
    z = np.zeros(8)
    flow = np.array([-.5, .5, .5, .5])
    for case, blocks in (("susy6", 2), ("susy6ii", 2), ("susy12", 2), ("susy12", 1), ("susy3", 2), ("susy6", 1), ("susy6ii", 1), ("susy3", 1)):
        S = T.String(case, np.array([v, v if blocks == 2 else z, z]))
        print(f"{case}, exp(2 pi i Y) in {blocks} block(s): level matching {S.level()}")
        if not S.level():
            continue
        lx = S.Lx
        assert np.abs(S.N * S.x @ lx.W.T - np.round(S.N * S.x @ lx.W.T)).max() < 1e-6, "N x in the root lattice"
        vec, ch, tach, scal, left = [], [], 0, Counter(), Counter()
        for a in range(S.N):
            for p, _, r, b, e in S.sector(a):
                tach += e < -1e-6
                if e < -1e-6:
                    continue
                if b and abs(r[0]) > .6 and r[0] > 0 and p.any():
                    vec.append((a, p))
                elif b and abs(r[0]) < .4:
                    scal[a] += 1
                elif not b and r[0] > 0:
                    h = (r + flow)[1:]
                    if abs(h.sum() - 1) < 1e-6:
                        ch.append((a, p))
                    elif abs(h.sum()) < 1e-6 or h.sum() > 2.9:
                        left["gaugino"] += 1
                    else:
                        left[round(float(h.sum()), 3)] += 1
        G = np.array([p for _, p in vec])
        S0 = chains(simples(G))
        P = np.array([p for _, p in ch])
        rng = np.random.default_rng(1)
        an = max(max(abs(((P @ t)**3).sum()), abs((P @ t).sum())) for t in rng.normal(size=(4, 24)))
        cnt = Counter(tuple(np.round(p * 72).astype(int)) for p in P)
        net = sum(max(0, m - cnt.get(tuple(-np.array(q)), 0)) for q, m in cnt.items())
        print(f"   tachyons {tach}; charged gauge bosons by sector {dict(Counter(a for a, _ in vec))}; simple factors (roots, rank): {sorted(((int((np.abs(G @ np.linalg.pinv(c) @ c - G).max(1) < 1e-6).sum()), len(c)) for c in S0), reverse=True)}")
        print(f"   chiral fields {len(P)} by sector {dict(sorted(Counter(a for a, _ in ch).items()))}, net {net}, largest anomaly {an:.0e}; other fermions {dict(left)}")
        # colour-weak doublets of the first block, from its own SU(6) x SU(3) x SU(2)
        own = T.L8.R[np.abs(T.L8.R @ v - np.round(T.L8.R @ v)) < 1e-6]
        A5, A2, A1 = chains(simples(own))
        q3, q2 = P[:, :8] @ A2.T, P[:, :8] @ A1.T
        Q = [a for (a, _), x, y in zip(ch, q3, q2, strict=True) if np.abs(x).max() > .4 and np.abs(y).max() > .4]
        d = [a for (a, _), x, y in zip(ch, q3, q2, strict=True) if np.abs(x).max() > .4 and np.abs(y).max() < .1]
        l = [a for (a, _), x, y in zip(ch, q3, q2, strict=True) if np.abs(x).max() < .1 and np.abs(y).max() > .4]
        print("   components by sector, colour and weak:", dict(sorted(Counter(Q).items())), " colour only:", dict(sorted(Counter(d).items())), " weak only:", dict(sorted(Counter(l).items())))


def content(S, top):
    """Physical states at the levels E_L = E_R <= top (< 1/2): {(level, left charge squared, 2 x right helicity): number}."""
    T, tab = cases(), Counter()
    for a in range(S.N):
        for b in (True, False):
            q = T.reduce4(a * S.s)
            assert abs((a * S.s - q).sum() % 2) < 1e-6
            for c, w in enumerate(S.Lx.classes):
                K = S.Lx.near(w + a * S.x, 1 + 2 * top)
                right = defaultdict(Counter)
                for r in T.right_fermions(q, b, 1 + 2 * top):
                    e = ((K * K).sum(1) + r @ r) / 2 - .5
                    for k, y in zip(K, e, strict=True):
                        if y < top + 1e-6:
                            ph = -(k @ S.x) - r @ S.s - a * S.V2 / 2
                            right[round(y, 5)][round(float(ph) * 72 % 72) % 72, round(2 * r[0])] += 1
                for y, R in right.items():
                    A, B = (T.L8.near(a * S.v[i], 2 + 2 * y) for i in (0, 1))
                    C = S.Lx.near(S.Lx.classes[c] + a * S.v[2], 2 + 2 * y)
                    for i in range(len(A)):
                        for j in range(len(B)):
                            base = A[i] @ A[i] + B[j] @ B[j]
                            if base > 2 + 2 * y + 1e-6:
                                continue
                            n2 = base + (C * C).sum(1)
                            for n, mult in ((0, 1), (1, 22)):                    # left oscillators, 22 inner ones
                                for z in np.flatnonzero(np.abs(n2 / 2 + n - 1 - y) < 3e-5):
                                    f = round(float(A[i] @ S.v[0] + B[j] @ S.v[1] + C[z] @ S.v[2]) * 72)
                                    for (ph, h), m in R.items():
                                        if (f + ph) % 72 == 0:
                                            tab[round(y, 4), round(float(n2[z]), 3), h] += m * mult
    return tab


def twelve():
    """Order 12 against order 6 with the same left element; and what the power that acts on the right only does by itself."""
    T = cases()
    w = T.L8.W[int(np.argmax((T.L8.W * T.L8.W).sum(1)))]
    v, z = w / 6, np.zeros(8)
    T.CASES["half"] = ("E6", 2, [0, 1 / 2, 0, -1 / 2], lambda L: L.rho / 2)
    T.CASES["none"] = ("E6", 1, [0, 0, 0, 0], lambda L: L.rho * 0)
    for case, blocks in (("none", 0), ("half", 0), ("susy6", 2), ("susy12", 2), ("susy12", 1), ("susy6ii", 2)):
        S = T.String(case, np.array([v if blocks else z, v if blocks == 2 else z, z]))
        n = Counter()
        for a in range(S.N):
            t = a * S.s
            for r in T.right_fermions(T.reduce4(t), False):
                for k in S.Lx.near(a * S.x, 1.):
                    if abs((k @ k + r @ r) / 2 - .5) < 1e-6 and r[0] > 0 and all(np.abs(T.L8.reduce(a * y)).max() < 1e-6 for y in S.v[:2]):
                        ph = -(k @ S.x) - r @ S.s - a * S.V2 / 2
                        n[a] += int(abs(ph - round(ph)) < 1e-6)
        print(case, "blocks", blocks, ": gravitini by sector", {a: m for a, m in n.items() if m})
    from core_bridge import chains, simples
    c = chains(simples(T.L8.R[np.abs(T.L8.R @ v - np.round(T.L8.R @ v)) < 1e-6]))                               # SU(6), SU(3), SU(2) of one block

    def labels(case, conj):
        """All left-handed matter in Dynkin labels; conj: opposite charges, and the SU(2) of the two blocks exchanged."""
        n, S, fl = Counter(), T.String(case, np.array([v, v, z])), np.array([-.5, .5, .5, .5])
        for a in range(S.N):
            for p, _, r, b, _ in S.sector(a):
                if not b and r[0] > 0 and abs((r + fl)[1:].sum() - 1) < 1e-6:
                    x = [[np.round(y @ p[8 * i:8 * i + 8]).astype(int) for y in c] for i in (0, 1)]
                    if conj:
                        x[0][2], x[1][2] = x[1][2], x[0][2]
                        x = [[-y for y in u] for u in x]
                    n[tuple(int(q) for u in x for y in u for q in y)] += 1
        return n
    m6, m12 = labels("susy6", False), labels("susy12", True)
    print("matter of order 6 = matter of order 12 with the SU(2) of the two blocks exchanged and opposite charges:", m6 == m12, sum(m6.values()))
    assert m6 == m12
    ca = content(T.String("susy6", np.array([v, v, z])), 1 / 3)
    cb = content(T.String("susy12", np.array([v, v, z])), 1 / 3)
    print("order 6 and order 12, exp(2 pi i Y) in both blocks: same table of levels up to 1/3", ca == cb)
    for y in sorted({k[0] for k in ca} | {k[0] for k in cb}):
        print("   level", y, "states", sum(m for k, m in ca.items() if k[0] == y), sum(m for k, m in cb.items() if k[0] == y))


def oneside():
    """A power of the generator that acts on the left only, exp(2 pi i j Y) in both E8: gauge bosons of the 16 inner units, by sector."""
    T = cases()
    v = T.L8.W[int(np.argmax((T.L8.W * T.L8.W).sum(1)))] / 6
    for j in (1, 2, 3):
        m, n = 6 // j, Counter()
        for a in range(m):
            A = T.L8.near(a * j * v, 2.)
            q, f = (A * A).sum(1), j * A @ v
            x = np.abs(q[:, None] + q - 2) < 1e-6
            ph = f[:, None] + f - a * j * j * 5 / 6
            n[a] = int((x & (np.abs(ph - np.round(ph)) < 1e-6)).sum())
        print(f"exp(2 pi i {j} Y) in both blocks, order {m}, right side untouched: charged gauge bosons by sector {dict(n)}, total {sum(n.values())} (E8 x E8 has 480)")
        assert sum(n.values()) == 480


def order():
    print("level matching: E_L - E_R of sector 1 must be a multiple of 1/N, N = lcm(6, order of the turn)")
    for n, a, b, c in NINE:
        N, ER = lcm(6, n), -(H - max(small(y) for y in signed(n, a, b, c))) if (n, a, b, c) != (3, 1, 1, 1) else F(0)
        ok = {k: (N * (-1 + k * F(5, 12) - ER)).denominator == 1 for k in (1, 2)}
        print(f"   ({a},{b},{c})/{n}: N {N}, one block {ok[1]}, two blocks {ok[2]}; first power that acts on the left only: {n if n % 6 else None}; on the right only: {6 if n % 6 == 0 and n > 6 else (6 if n in (4, 8, 7) else None)}")
    marks = {0: 1, 1: 2, 2: 3, 3: 4, 4: 5, 5: 6, 6: 4, 7: 2, 8: 3}                                              # affine E8: chain 0-1-2-3-4-5-6-7 with 8 on 5
    edges = [(i, i + 1) for i in range(7)] + [(5, 8)]
    def comps(keep):
        keep, out = set(keep), []
        while keep:
            st, c = [keep.pop()], set()
            while st:
                i = st.pop()
                c.add(i)
                for x, y in edges:
                    for j in ((y,) if x == i else (x,) if y == i else ()):
                        if j in keep:
                            keep.discard(j)
                            st.append(j)
            out.append(len(c) if len(c) < 4 or not {4, 5, 6, 8} <= c else ("DE", len(c)))
        return out
    def parts(m, i=0):
        if i == 9:
            if m == 0:
                yield ()
            return
        for x in range(m // marks[i] + 1):
            for y in parts(m - x * marks[i], i + 1):
                yield (x, *y)
    first = {}
    for m in range(1, 9):
        for s in parts(m):
            if gcd(*s) == 1:
                k = comps([i for i in range(9) if not s[i]])
                if 1 in k and 2 in k:
                    first.setdefault(m, []).append((s, k))
        print("   E8 elements of order", m, "with both SU(3) and SU(2) as separate simple factors:", [(x[0], x[1]) for x in first.get(m, [])])


if __name__ == "__main__":
    {f.__name__: f for f in (turns, fields, group, copies, weil, strings, twelve, oneside, order)}[sys.argv[1]]()
