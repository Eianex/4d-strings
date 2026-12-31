# ruff: noqa: E501, E741, B905
"""build-amp: four-fermion tree amplitude in the E8 x E8 x E6 string with exp(2 pi i Y) and the
right turn (1/6, 1/6, -1/3), from one lattice of charges.

At the E6 point the right turn is conjugate to a shift, so every vertex of a massless fermion is an
exponential with left charge P (22 components, P^2 = 2) and right charge R = (p; q) (6 + 3
components, R^2 = 3/4).  All inner products are kept as integers over 36.
  python build_amp.py twist | spectrum | table | width | mixed | check
"""

import itertools as it
import sys
from collections import Counter, defaultdict

import numpy as np

A6 = [(0, 2), (2, 3), (3, 4), (4, 5), (1, 3)]
A8 = A6 + [(5, 6), (6, 7)]


def cartan(n):
    c = 2 * np.eye(n, dtype=int)
    for i, j in A8:
        if i < n and j < n:
            c[i, j] = c[j, i] = -1
    return c


C6, C8 = cartan(6), cartan(8)
I6 = np.rint(3 * np.linalg.inv(C6)).astype(int)  # 3 C6^-1
I8 = np.rint(np.linalg.inv(C8)).astype(int)


def roots(c):
    """All roots, in the root basis."""
    n = len(c)
    seen = {tuple(r) for r in np.eye(n, dtype=int)}
    todo = list(seen)
    while todo:
        r = np.array(todo.pop())
        for i in range(n):
            s = r.copy()
            s[i] -= c[i] @ r
            if tuple(s) not in seen:
                seen.add(tuple(s))
                todo.append(tuple(s))
    return np.array(sorted(seen))


R6, R8 = roots(C6), roots(C8)
HIGH8 = R8[R8.sum(1).argmax()]
NODE = int(np.argmax(HIGH8))  # the node of mark 6
assert HIGH8[NODE] == 6
# shifts, in units 1/6 of the root basis: V = fundamental weight of NODE / 6
V8 = I8[NODE]
MARK6 = R6[R6.sum(1).argmax()]
# Kac labels of the regular element of order 6 of E6 (class E6(a2)): 1 on the three ends, 1 on the
# centre, 0 on the three middle nodes. The affine end takes 1 by itself: 6 - 3 - 1 - 1 = 1.
S6 = np.array([1, 0, 0, 1, 0, 1])
assert 6 - S6 @ MARK6 == 1
V6 = S6 @ I6  # units 1/18 of the root basis
PHI = np.array([1, 1, -2])  # units 1/6


def e8_vectors(k, top):
    """Vectors of kV + E8 with norm <= top, in units 1/6 of the root basis (norm x 36)."""
    # closed under descent by roots: start from minimal vectors by reduction, then grow
    v = k * V8.copy()
    while True:  # reduce
        n = v @ C8 @ v
        w = v + 6 * R8
        m = np.einsum("ij,jk,ik->i", w, C8, w)
        if m.min() >= n:
            break
        v = w[m.argmin()]
    seen, todo = {tuple(v)}, [v]
    while todo:
        w = todo.pop() + 6 * R8
        m = np.einsum("ij,jk,ik->i", w, C8, w)
        for x in w[m <= 36 * top]:
            if tuple(x) not in seen:
                seen.add(tuple(x))
                todo.append(x)
    a = np.array(sorted(seen))
    return a, np.einsum("ij,jk,ik->i", a, C8, a)


def e6_vectors(k, top):
    """Vectors of k v + E6 (class 0) with norm <= top, units 1/18 (norm x 324)."""
    v = k * V6.copy()
    while True:
        n = v @ C6 @ v
        w = v + 18 * R6
        m = np.einsum("ij,jk,ik->i", w, C6, w)
        if m.min() >= n:
            break
        v = w[m.argmin()]
    seen, todo = {tuple(v)}, [v]
    while todo:
        w = todo.pop() + 18 * R6
        m = np.einsum("ij,jk,ik->i", w, C6, w)
        for x in w[m <= 324 * top]:
            if tuple(x) not in seen:
                seen.add(tuple(x))
                todo.append(x)
    a = np.array(sorted(seen))
    return a, np.einsum("ij,jk,ik->i", a, C6, a)


GL = np.zeros((16, 16), int)
GL[:8, :8] = GL[8:, 8:] = C8


def massless():
    """Left-handed massless fermions: dict sector -> (P [units 1/6], p [1/18], q [1/12])."""
    out = {}
    for k in range(6):
        a, n = e8_vectors(k, 2)
        left = []
        by = defaultdict(list)
        for i, x in enumerate(n):
            by[int(x)].append(i)
        for x in by:
            for i in by[x]:
                for j in by.get(72 - x, []):
                    left.append(np.concatenate([a[i], a[j]]))
        left = np.array(left)
        b, nb = e6_vectors(k, 0.76)
        right = []
        for x, nx in zip(b, nb):
            for s in it.product((-9, -3, 3, 9), repeat=3):  # half integers in units 1/6
                s = np.array(s)
                if (s.sum() - 9) % 12:  # same chirality as (1/2,1/2,1/2)
                    continue
                q = s + k * PHI
                if nx + 9 * (q @ q) == 243:  # p^2 + q^2 = 3/4
                    right.append((x, q))
        # projection: P.W - k W^2 / 2 integer, W = (V, V; v, PHI)
        w2 = (2 * V8 @ C8 @ V8) * 9 - (V6 @ C6 @ V6) - 9 * (PHI @ PHI)  # units 1/324
        rows = []
        vv = np.concatenate([V8, V8])
        for x, q in right:
            c = 9 * (left @ GL @ vv) - (x @ C6 @ V6) - 9 * (q @ PHI)
            ok = (2 * c - k * w2) % 648 == 0
            for y in left[ok]:
                rows.append(np.concatenate([y, x, q]))
        out[k] = np.array(rows)
    return out


def rep_dim(ps):
    """Weights (distinct) -> label by orbits under the unbroken roots, block by block."""
    lab = []
    for b in range(2):
        w = np.unique(ps[:, 8 * b : 8 * b + 8], axis=0)
        lab.append(block_label(w))
    return "; ".join(lab)


def split_zero():
    """Simple components of the 46 - 8 = 38 unbroken roots."""
    g = R8 @ C8 @ V8  # six times V.root
    z = R8[g % 6 == 0]
    comp, left = [], list(range(len(z)))
    ip = z @ C8 @ z.T
    while left:
        s, todo = {left[0]}, [left[0]]
        while todo:
            i = todo.pop()
            for j in left:
                if j not in s and ip[i, j]:
                    s.add(j)
                    todo.append(j)
        comp.append(z[sorted(s)])
        left = [j for j in left if j not in s]
    return sorted(comp, key=len, reverse=True)


COMP = split_zero()  # SU(6), SU(3), SU(2)


def simple(c):
    """Simple roots of a component, positive for a generic height, ordered as a chain."""
    h = np.array([1.0, 1.414213, 1.7320508, 2.2360679, 2.645751, 3.3166247, 3.605551, 4.123105])
    pos = c[c @ h > 0]
    s = {tuple(x) for x in pos}
    sim = [x for x in pos if not any(tuple(x - y) in s for y in pos)]
    ip = np.array([[a @ C8 @ b for b in sim] for a in sim])
    if len(sim) == 1:
        return np.array(sim)
    i = next(i for i in range(len(sim)) if (ip[i] == -1).sum() == 1)
    order = [i]
    while len(order) < len(sim):
        order.append(next(j for j in range(len(sim)) if j not in order and ip[order[-1], j] == -1))
    return np.array([sim[i] for i in order])


SIM = [simple(c) for c in COMP]


def dynkin(p):
    """Dynkin labels of block vectors (units 1/6) under SU(6), SU(3), SU(2)."""
    return [(p @ C8 @ s.T) // 6 for s in SIM]


NAMES = {
    (0,): "1",
    (1,): "2",
    (2,): "3",
    (0, 0): "1",
    (1, 0): "3",
    (0, 1): "3b",
    (1, 1): "8",
    (2, 0): "6",
    (0, 2): "6b",
    (0, 0, 0, 0, 0): "1",
    (1, 0, 0, 0, 0): "6",
    (0, 0, 0, 0, 1): "6b",
    (0, 1, 0, 0, 0): "15",
    (0, 0, 0, 1, 0): "15b",
    (0, 0, 1, 0, 0): "20",
    (1, 0, 0, 0, 1): "35",
    (2, 0, 0, 0, 0): "21",
    (0, 0, 0, 0, 2): "21b",
}


def block_label(w):
    d = dynkin(w)
    hw = np.all(np.concatenate(d, 1) >= 0, axis=1)
    out = set()
    for i in np.flatnonzero(hw):
        out.add(
            "("
            + ",".join(
                NAMES.get(tuple(int(t) for t in x[i]), str(tuple(int(t) for t in x[i]))) for x in d
            )
            + ")"
        )
    return "+".join(sorted(out))


def group(rows):
    """Split rows into gauge multiplets: same right charge, joined by unbroken roots."""
    z = np.concatenate(COMP) * 6
    z = np.concatenate([np.hstack([z, 0 * z]), np.hstack([0 * z, z])])
    byr = defaultdict(list)
    for r in rows:
        byr[tuple(r[16:])].append(r[:16])
    out = []
    for r, ps in byr.items():
        left = {tuple(p) for p in ps}
        while left:
            s = left.pop()
            comp, todo = {s}, [s]
            while todo:
                x = np.array(todo.pop())
                for y in x + z:
                    y = tuple(y)
                    if y in left:
                        left.discard(y)
                        comp.add(y)
                        todo.append(y)
            out.append((r, np.array(sorted(comp))))
    return out


def ip_left(a, b):
    return a @ GL @ b.T  # units 1/36


def ip_right(a, b):
    return a[..., :6] @ C6 @ b[..., :6].T + 9 * (a[..., 6:] @ b[..., 6:].T)  # units 1/324


def spectrum():
    m = massless()
    tot = 0
    for k in range(6):
        g = group(m[k]) if len(m[k]) else []
        c = Counter(rep_dim(p) + f"  [{len(p)}]" for _, p in g)
        n = len(m[k])
        tot += n
        print(f"sector {k}: {n} left-handed charged fermions")
        for a, b in sorted(c.items()):
            print("    ", b, "x", a)
    print("total", tot, "(expected 692)")
    return m


def twist():
    """The rotation of E6 by (1/6,1/6,1/3), the shift, and the four-twist lattice identity."""
    from mpmath import exp, hyp2f1, mp, mpf, pi, sin

    mp.dps = 20
    # Coxeter element squared
    w = np.eye(6, dtype=int)
    for i in range(6):
        r = np.eye(6, dtype=int)
        r[:, i] -= C6[:, i]
        w = w @ r
    w = w @ w  # acts on row vectors in root basis: x -> x w
    assert (w @ C6 @ w.T == C6).all()
    pw = [np.linalg.matrix_power(w, k) for k in range(6)]
    # rotation: trace on the algebra = trace on Cartan + roots fixed; shift: 6 + sum of phases
    ang = R6 @ C6 @ V6  # 18 v.root
    for k in range(6):
        rot = np.trace(pw[k]) + sum((r @ pw[k] == r).all() for r in R6)
        sh = 6 + np.cos(2 * np.pi * k * ang / 18).sum()
        print(f"power {k}: trace on the 78 currents, rotation {rot}, shift {sh:.6f}")
    b, n = e6_vectors(1, 0.6)
    print("vectors of v + E6 with norm 1/2:", (n == 162).sum(), " shorter:", (n < 162).sum())
    # eigenplanes
    L = np.linalg.cholesky(C6.astype(float))
    val, vec = np.linalg.eig((np.linalg.inv(L) @ w @ L).T.T)
    # row action x -> x w; in orthonormal coordinates y = x L, y -> y (L^-1 w L)
    M = np.linalg.inv(L) @ w @ L
    proj = {}
    for nm, th in (("1/6", 1 / 6), ("1/3", 1 / 3)):
        P = np.zeros((6, 6))
        for k in range(6):
            P = P + np.cos(2 * np.pi * th * k) * np.linalg.matrix_power(M, k) / 3
        proj[nm] = P
    print("ranks of the planes", {k: round(np.trace(v), 6) for k, v in proj.items()})
    # vectors of E6 up to norm 12, with split norms
    seen, todo = {(0,) * 6}, [np.zeros(6, int)]
    while todo:
        x = todo.pop() + R6
        nn = np.einsum("ij,jk,ik->i", x, C6, x)
        for y in x[nn <= 14]:
            if tuple(y) not in seen:
                seen.add(tuple(y))
                todo.append(y)
    a = np.array(sorted(seen)) @ L
    n6 = np.einsum("ij,jk,ik->i", a, proj["1/6"], a)
    n3 = np.einsum("ij,jk,ik->i", a, proj["1/3"], a)
    cnt = Counter(zip(np.round(n6, 8), np.round(n3, 8)))
    print("E6 vectors used:", len(a))
    for z in ("0.05", "0.15", "0.3", "0.5"):
        z = mpf(z)

        def F(t, x):
            return hyp2f1(t, 1 - t, 1, x)

        q6 = exp(-pi / sin(pi / 6) * F(mpf(1) / 6, 1 - z) / F(mpf(1) / 6, z))
        q3 = exp(-pi / sin(pi / 3) * F(mpf(1) / 3, 1 - z) / F(mpf(1) / 3, z))
        s = sum(c * q6 ** (mpf(u) / 2) * q3 ** (mpf(v) / 2) for (u, v), c in cnt.items())
        rhs = F(mpf(1) / 6, z) ** 2 * F(mpf(1) / 3, z)
        print(f"z = {float(z)}: lattice sum / product of F = {mp.nstr(s / rhs, 14)}")


def matter(m):
    """Matter multiplets (gauginos left out): (sector, right charge, weights)."""
    out = []
    for k in range(6):
        for r, p in group(m[k]) if len(m[k]) else []:
            if k == 0 and (np.array(r)[6:] == 3).all():
                continue
            out.append((k, np.array(r), p))
    return out


def table():
    """First new level of every pair of coloured fields (colour and weak force of block 1)."""
    from fractions import Fraction as Fr

    ms = [
        x for x in matter(massless()) if rep_dim(x[2]).split("; ")[0].split(",")[1] in ("3", "3b")
    ]
    seen = set()
    for i, (k1, r1, p1) in enumerate(ms):
        for k2, r2, p2 in ms[i:]:
            for sg, kind in ((1, "A B  spin 0"), (-1, "A Bb spin 1")):
                r = Fr(int(sg * ip_right(r1, r2)), 324) - (Fr(3, 4) if sg == 1 else Fr(1, 4))
                e = sg * ip_left(p1, p2)
                lev = np.unique(e)
                # pole at 1 + max(left, right exponent)
                lo = min(1 + max(Fr(int(x), 36), r) for x in lev)
                assert all((Fr(int(x), 36) - r).denominator == 1 for x in lev)
                w = [1 + max(Fr(int(x), 36), r) == lo for x in lev]
                sel = np.isin(e, lev[w])
                a, b = np.nonzero(sel)
                ps = np.unique(p1[a] + sg * p2[b], axis=0)
                nrm = Fr(int(ps[0] @ GL @ ps[0]), 72) - 1
                lab = close(ps) if nrm == lo else "(with oscillators)"
                t = (str(lo), kind, f"{k1}:" + rep_dim(p1), f"{k2}:" + rep_dim(p2), lab)
                if t not in seen:
                    seen.add(t)
    for t in sorted(seen, key=lambda x: (Fr(x[0]), x)):
        print("level", t[0].ljust(4), t[1], "|", t[2], "x", t[3], "->", t[4])


def close(ps):
    return rep_dim(ps)


def width():
    """Decay pairs of the first resonances: every resonance is one weight, every coupling is g."""
    m = massless()
    ms = matter(m)
    rows = np.array([np.concatenate([p, r]) for _, r, ps in ms for p in ps])
    sec = np.array([k for k, _, ps in ms for _ in ps])
    print("matter fermions", len(rows))
    il, ir = ip_left(rows[:, :16], rows[:, :16]), ip_right(rows[:, 16:], rows[:, 16:])
    for lev in (6, 12, 18, 24, 30):  # units 1/36 of the level
        # scalars from two left-handed fermions: P.P = level - 1, R.R - 3/4 = level - 1
        up = np.triu(np.ones_like(il, bool), 1)
        sc = np.argwhere((il == lev - 36) & (ir * 4 <= 4 * 9 * (lev - 36) + 972) & up)
        ve = np.argwhere((-il == lev - 36) & (-ir * 4 <= 4 * 9 * (lev - 36) + 324) & up)
        for nm, pr, sg in (("scalar", sc, 1), ("vector", ve, -1)):
            c = defaultdict(list)
            for i, j in pr:
                x = rows[i] + sg * rows[j]
                if sg == -1:  # a vector and its conjugate are one particle
                    x = max(tuple(x), tuple(-x))
                c[tuple(x)].append((sec[i], sec[j]))
            byn = defaultdict(list)
            for x, l in c.items():
                byn[
                    (
                        len(l),
                        tuple(
                            sorted(Counter(tuple(sorted((int(a), int(b)))) for a, b in l).items())
                        ),
                    )
                ].append(x)
            print(f"level {lev}/36, {nm}: {len(c)} charged states")
            for (n, l), xs in sorted(byn.items()):
                byr = defaultdict(list)
                for x in xs:
                    byr[x[16:]].append(x[:16])
                labs = Counter(rep_dim(np.array(v)) for v in byr.values())
                print(
                    f"   {n} pairs, sectors {dict(l)}: {len(xs)} states;",
                    "; ".join(f"{b} x {a}" for a, b in labs.items()),
                )


def mixed():
    """Can a level-1/6 scalar also go into scalar + anti-scalar? Left charge test, then right."""
    m = massless()
    rows = np.array([np.concatenate([p, r]) for _, r, ps in matter(m) for p in ps])
    rr = rows[:, 16:]
    il, ir = ip_left(rows[:, :16], rows[:, :16]), ip_right(rr, rr)
    res = {tuple(rows[i] + rows[j]) for i, j in np.argwhere((il == -30) & (ir == -27))}
    bl = defaultdict(set)
    for x in res:
        bl[x[:16]].add(x[16:])
    n = Counter()
    for i, j in np.argwhere(il == 30):  # A and anti-B with the left charge of a resonance
        p = tuple(rows[i, :16] - rows[j, :16])
        for sg in (1, -1):
            for x in bl.get(tuple(sg * np.array(p)), ()):
                d = np.array(x) - sg * (rr[i] - rr[j])
                n[(tuple(int(t) for t in d[6:]), int(d[:6] @ C6 @ d[:6]) / 324)] += 1
    print(
        "level 1/6 scalars",
        len(res),
        "; left-allowed (scalar, anti-scalar) pairs by missing",
        "H charge (units 1/6) and norm of the missing E6 vector:",
    )
    for a, b in sorted(n.items()):
        print("  ", a, b)


def amp(l, r, x, y):
    """M(l12, l13, l14; r12, r13, r14); x = alpha' s/4 in channel 13, y = alpha' t/4 in 12."""
    from mpmath import gamma, pi, rgamma

    w = -x - y
    return (
        pi
        * gamma(1 + l[1] - x)
        * gamma(1 + l[2] - w)
        * gamma(1 + l[0] - y)
        * rgamma(x - r[1])
        * rgamma(w - r[2])
        * rgamma(y - r[0])
    )


def check():
    """Integral = Gamma formula; massless poles; residues; high energy."""
    from mpmath import expj, log, mp, mpf, pi, quad

    mp.dps = 20
    # 1. the plane integral, with l = r (real integrand), against the Gamma functions
    a, b = mpf(-3) / 5, mpf(-7) / 10

    def ang(rad):
        return quad(lambda t: abs(1 - rad * expj(t)) ** (2 * b), [0, 1, pi]) * 2

    mp.dps = 12
    v = quad(lambda q: q ** (2 * a + 1) * ang(q), [0, 0.5, 1]) + quad(
        lambda q: q ** (-2 * a - 2 * b - 3) * ang(q), [0, 0.5, 1]
    )
    mp.dps = 20
    print(
        "plane integral / Gamma formula",
        mp.nstr(v / amp((-2 - a - b, a, b), (-2 - a - b, a, b), 0, 0), 8),
    )
    # 2. t channel, massless pole: residue = pi (l - x), l = P_A.P_B, in every elastic pair
    print("t pole: residue / (pi (P_A.P_B - x)), x = 0.37")
    y = mpf(10) ** -12
    x = mpf("0.37")
    for l, r in (
        (mpf(-5) / 6, mpf(-5) / 6),
        (mpf(1) / 6, mpf(-5) / 6),
        (mpf(7) / 6, mpf(-5) / 6),
        (mpf(-1) / 3, mpf(-1) / 3),
        (mpf(2) / 3, mpf(-1) / 3),
        (mpf(1), mpf(0)),
        (mpf(0), mpf(0)),
    ):
        v = amp((mpf(-2), l, -l), (mpf(-1), r, -1 - r), x, y) * y / (pi * (l - x))
        print("  P_A.P_B =", mp.nstr(l, 5), mp.nstr(v, 10))
    # 3. level 1/6: residue in the 13 channel, for elastic and inelastic final states
    print("level 1/6: residue / pi for y = -0.05, -0.1")
    d = mpf(10) ** -12
    for l12, r12 in ((-2, -1), (mpf(-1), mpf(-1)), (mpf(-7) / 6, mpf(-1) / 6)):
        out = []
        for yy in (mpf("-0.05"), mpf("-0.1")):
            f5 = mpf(-5) / 6
            out.append(
                mp.nstr(
                    amp((l12, f5, -2 - f5 - l12), (r12, f5, -2 - f5 - r12), mpf(1) / 6 + d, yy)
                    * d
                    / pi,
                    9,
                )
            )
        print("  l12, r12 =", mp.nstr(mpf(l12), 4), mp.nstr(mpf(r12), 4), out)
    # 4. level 1/3 in the A anti-B channel (14): residue
    print(
        "level 1/3, channel A anti-B:",
        [
            mp.nstr(
                amp(
                    (-2, mpf(2) / 3, mpf(-2) / 3),
                    (-1, mpf(-1) / 3, mpf(-2) / 3),
                    -mpf(1) / 3 - d - yy,
                    yy,
                )
                * d
                / pi,
                9,
            )
            for yy in (mpf("-0.05"), mpf("-0.1"))
        ],
    )
    # 5. crossing 3 <-> 4 (B against anti-B)
    l, r = (-2, mpf(1) / 6, mpf(-1) / 6), (-1, mpf(-5) / 6, mpf(-1) / 6)
    x, y = mpf("0.31"), mpf("-0.22")
    print(
        "crossing",
        mp.nstr(amp(l, r, x, y) / amp((l[0], l[2], l[1]), (r[0], r[2], r[1]), -x - y, y), 12),
    )
    # 6. fixed angle: |M| s against exp(-2 (x ln x + y ln|y| + w ln|w|)), between the poles
    print(
        "fixed angle 90 degrees: log|sM| and -2(x ln x + y ln|y| + w ln|w|), at imaginary direction"
    )
    for X in (10, 40, 160):
        x = X * expj(mpf("0.3"))
        y = -x / 2
        v = log(abs(x * amp(l, r, x, y)))
        h = -2 * (x * log(x) + 2 * y * log(-y))
        print("  |x| =", X, mp.nstr(v, 8), mp.nstr(h.real, 8))
    # 7. Regge: growth power in x at fixed y, expected 1 + 2 y (times <13>[24] = s: 2 + 2 y)
    for yy in (mpf("-0.1"), mpf("-0.6")):
        f = [abs(amp(l, r, X * expj(mpf("0.3")), yy)) for X in (mpf(1000), mpf(2000))]
        print(
            "Regge power at y =",
            mp.nstr(yy, 3),
            mp.nstr(log(f[1] / f[0]) / log(2), 8),
            "expected",
            mp.nstr(1 + 2 * yy, 5),
        )


def quartic():
    """Superpotential couplings of four fields, one per sector 0, 1, 2, 3: G at zero momentum."""
    from fractions import Fraction as Fr

    from mpmath import gamma, mpf, rgamma

    m = massless()
    m[0] = m[0][~(m[0][:, 22:] == 3).all(1)]

    def gam(v):
        """v = four fields (fermion, fermion, picture -1, picture 0); (G, l, r)."""
        a = [x[22:] + 3 for x in v]  # H charge of the scalar
        lf = [Fr(int(ip_left(v[0][:16], v[n][:16])), 36) for n in (1, 2, 3)]
        p = [int(v[0][16:22] @ C6 @ v[n][16:22]) for n in (1, 2)]
        r = [Fr(p[0] + 9 * int(v[0][22:] @ v[1][22:]), 324) - Fr(3, 4)]
        r.append(Fr(p[1] + 9 * int(v[0][22:] @ a[2]), 324) - Fr(1, 2))
        r.append(-2 - r[0] - r[1])
        g = mpf(1)
        for x, y in zip(lf, r):
            g *= gamma(1 + mpf(x.numerator) / x.denominator) * rgamma(-mpf(y.numerator) / y.denominator)
        return float(abs(g)), tuple(map(str, lf)), tuple(map(str, r))

    # start from a quark of sector 1 and one of sector 0, keep every completion
    b = [x for x in matter(m) if x[0] == 1 and rep_dim(x[2]).startswith('(1,3b,2)')][0]
    one = np.concatenate([b[2][0], b[1]])
    out, n = Counter(), 0
    three = {}
    for x in m[3]:
        three.setdefault(tuple(x[:16]), []).append(x)
    for u in m[0]:
        if '3b' not in block_label(u[None, :8]) and not np.any(dynkin(u[None, :8])[1]):
            continue
        for w in m[2]:
            for z in three.get(tuple(-(one + u + w)[:16]), []):
                v = [one, u, w, z]
                h = sum(x[22:] + 3 for x in v) - 6
                e = sum(x[16:22] for x in v)
                if sorted(h) != [0, 0, 6] or e @ C6 @ e != 648:
                    continue
                vals = [gam([v[i] for i in p]) for p in it.permutations(range(4))]
                g = {round(q[0], 9) for q in vals}
                out[tuple(sorted(g)), tuple(sorted({tuple(sorted(q[1])) for q in vals})), tuple(int(t) for t in h)] += 1
                n += 1
    print('couplings (sector 1 quark fixed)', n)
    for k, c in sorted(out.items(), key=str):
        print('  G over the 24 orders', k[0], 'left exponents', k[1], 'plane', k[2], ':', c)


if __name__ == '__main__':
    {'twist': twist, 'spectrum': spectrum, 'table': table, 'width': width, 'mixed': mixed,
     'check': check, 'quartic': quartic}[sys.argv[1]]()
