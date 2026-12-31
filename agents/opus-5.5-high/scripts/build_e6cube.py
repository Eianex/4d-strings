"""build-e6cube: T6/(theta, rho) with tau = exp(2 pi i/3) and no shift.

A. Which sets of points each element keeps, order of vanishing where they meet, three-brane charge.
B. The heterotic reading: T2 at the E6^3 point turned on the right only, T4/Z3 on both sides.
   Massless charged fields for a gauge shift V and one Wilson line W, with the full anomaly test.
Lengths of E6 vectors are exact: integers in the basis of simple roots, multiplied by 3 or 9.
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction as Fr

import numpy as np

C = 2 * np.eye(6, dtype=int)
for _i, _j in ((0, 1), (1, 2), (2, 3), (3, 4), (2, 5)):
    C[_i, _j] = C[_j, _i] = -1
CI3 = np.rint(3 * np.linalg.inv(C)).astype(int)  # 3 x inverse Cartan matrix


def vectors(limit):
    """Weights of E6 (Dynkin labels) with norm <= limit, by adding weights of the 27."""
    start = np.array([1, 0, 0, 0, 0, 0])
    w27 = {tuple(start)}
    todo = [start]
    while todo:
        w = todo.pop()
        for i in range(6):
            if w[i] > 0:
                u = w - C[i]
                if tuple(u) not in w27:
                    w27.add(tuple(u))
                    todo.append(u)
    assert len(w27) == 27
    steps = np.array(list(w27))
    steps = np.concatenate([steps, -steps])
    seen = {(0,) * 6}
    layer = seen
    while layer:
        cand = np.array(list(layer))[:, None, :] + steps[None]
        cand = np.unique(cand.reshape(-1, 6), axis=0)
        n3 = np.einsum("ij,jk,ik->i", cand, CI3, cand)
        layer = {tuple(x) for x in cand[n3 <= 3 * limit]} - seen
        seen |= layer
    out = np.array(sorted(seen))
    cls = (out[:, 0] + 2 * out[:, 1] + out[:, 3] + 2 * out[:, 4]) % 3
    rep = (start[0] + 0) % 3
    return out, (cls * rep) % 3, np.einsum("ij,jk,ik->i", out, CI3, out)


WT, CLS, N3 = vectors(8)
ROOTS = WT[(CLS == 0) & (N3 == 6)]
SMALL = WT[CLS == 0]
assert len(ROOTS) == 72 and (N3[CLS != 0].min(), (N3 == 4).sum()) == (4, 54)


def dot9(a, b):
    """9 x (a/3).(b/3) x 3 = 3 a.b for Dynkin-label vectors."""
    return a @ CI3 @ b


def reduce(v3):
    """Shortest representative of v3 modulo 3 x the root lattice (steps by roots, then exact)."""
    v3 = np.array(v3)
    while True:
        cand = v3 + 3 * SMALL
        n = np.einsum("ij,jk,ik->i", cand, CI3, cand)
        if n.min() >= v3 @ CI3 @ v3:
            return v3
        v3 = cand[n.argmin()]


def near(v3):
    """Vectors w + v3/3 of norm <= 14/9: list of (class of w, 27 x norm, 3 x labels)."""
    p3 = 3 * WT + reduce(v3)
    n27 = np.einsum("ij,jk,ik->i", p3, CI3, p3)  # 27 x norm
    keep = n27 <= 42  # norm <= 14/9
    return list(zip(CLS[keep], n27[keep], map(tuple, p3[keep]), strict=True))


def twisted(v):
    """States (3 x labels in the three E6, multiplicity per fixed point): p^2/2 + N = 7/9."""
    lists = [near(np.array(x)) for x in v]
    osc = {42: 1, 24: 2, 6: 5}  # 27 p^2 -> oscillator states with N = 0, 1/3, 2/3
    out = []
    for a, b in itertools.product(lists[0], lists[1]):
        if a[1] + b[1] > 42:
            continue
        for c in lists[2]:
            n = a[1] + b[1] + c[1]
            if n in osc and (a[0] + b[0] + c[0]) % 3 == 0:
                out.append(((a[2], b[2], c[2]), osc[n]))
    return out


def level(v):
    """3 x (-7/9 + V^2/2) an integer?"""
    n27 = sum(int(dot9(np.array(x), np.array(x))) for x in v)
    return (n27 - 42) % 18 == 0


def fields(v, w=None):
    """Left-handed charged fields (3 x labels, number). Plane 1 has the Wilson line w."""
    zero = [np.zeros(6, int)] * 3
    out = Counter()
    for k in range(3):
        for r in ROOTS:
            if w is not None and int(dot9(r, np.array(w[k]))) % 9:
                continue
            ph = int(dot9(r, np.array(v[k]))) % 9  # 9 r.V
            assert ph % 3 == 0
            if ph == 3:
                p = [tuple(x) for x in zero]
                p[k] = tuple(3 * r)
                out[tuple(p)] += 3
    shifts = (
        [v]
        if w is None
        else [[np.array(a) + n * np.array(b) for a, b in zip(v, w, strict=True)] for n in range(3)]
    )
    for s in shifts:
        if not level(s):
            return None
        for p, m in twisted(s):
            out[p] += m * 9 // len(shifts)
    return out


def anomaly_ok(f, sign):
    """sum q^3 = h^2 sum q / 4 for any charge h, untwisted fields counted with the given sign."""
    rng = np.random.default_rng(5)
    for _ in range(6):
        h = rng.normal(size=(3, 6))
        h2 = sum(x @ CI3 @ x / 3 for x in h)
        s1 = s3 = 0.0
        for p, m in f.items():
            q = sum(np.array(p[k]) @ CI3 @ h[k] / 9 for k in range(3))
            long = sum(int(dot9(np.array(x), np.array(x))) for x in p) == 54
            q *= sign if long else 1
            s1, s3 = s1 + m * q, s3 + m * q**3
        if abs(s3 - h2 * s1 / 4) > 1e-7 * (1 + abs(s3)):
            return False
    return True


def whole(f, k, v, w=None):
    """If the k-th E6 is unbroken: (number of 27, number of 27bar)."""
    if any(int(dot9(r, np.array(x[k]))) % 9 for x in ([v] if w is None else [v, w]) for r in ROOTS):
        return None
    n = Counter()
    for p, m in f.items():
        q = np.array(p[k])
        if any(q) and int(dot9(q, q)) == 36:
            n[int(CLS[(3 * WT == q).all(axis=1)][0])] += m
    return n[1] / 27, n[2] / 27


def running(f, v, w):
    """For each unbroken simple factor: (E6 slot, number of roots, b = 3 h - T(matter))."""
    out = []
    for k in range(3):
        kept = [q for q in ROOTS if int(dot9(q, v[k])) % 9 == 0 == int(dot9(q, w[k])) % 9]
        while kept:
            comp, grew = [kept.pop()], True
            while grew:
                more = [q for q in kept if any(int(dot9(q, c)) for c in comp)]
                kept = [q for q in kept if not any(int(dot9(q, c)) for c in comp)]
                comp += more
                grew = bool(more)
            basis = np.array(comp)
            rank = np.linalg.matrix_rank(basis)
            h = comp[0]
            index = sum(m * Fr(int(dot9(np.array(q[k]), h)), 9) ** 2 for q, m in f.items()) / 4
            out.append((k + 1, len(comp), int(rank), str(3 * Fr(len(comp), int(rank)) - index)))
    return out


def report_a():
    rho, theta = (1, -1, 1, -1), (1, 1, 1, 0)
    print("a, b: turn of planes 1 2 3 and of the tau torus, in thirds, for rho^a theta^b")
    for a, b in itertools.product(range(3), repeat=2):
        t = [(a * x + b * y) % 3 for x, y in zip(rho, theta, strict=True)]
        turned = [i + 1 for i in range(3) if t[i]]
        kind = {
            0: "-",
            1: "SEVEN-BRANE at 3 points of plane",
            2: "curves at fixed points of planes",
            3: "points",
        }
        print("  ", a, b, t, kind[len(turned)], turned if turned else "")
    print(
        "order of g: E6 (IV*) 4, SU(3) (IV) 2; E6 meets SU(3):",
        4 + 2,
        " E6 meets E6:",
        4 + 4,
        " particles only below 6",
    )
    print(
        "three-brane charge 504/24 =",
        Fr(504, 24),
        " = 9 points x 3 x (1 - 2/9) =",
        9 * 3 * (1 - Fr(2, 9)),
    )


def report_b():
    r = ROOTS[0]
    x = None
    for u in WT[(CLS == 1) & (N3 == 4)]:
        if int(dot9(r, u)) == 3:
            x = r - 3 * u
            break
    zero = np.zeros(6, int)
    cases = {
        "V = 0": [zero] * 3,
        "V = root/3 in the second E6": [zero, r, zero],
        "V = x/3 in the second E6, x.x = 8": [zero, x, zero],
    }
    for name, v in cases.items():
        print(name, "| level matching", level(v))
        if level(v):
            f = fields(v)
            print(
                "   fields",
                sum(f.values()),
                "anomalies cancel, relative hand +1, -1:",
                anomaly_ok(f, 1),
                anomaly_ok(f, -1),
            )
            print("   (27, 27bar) of each whole E6:", [whole(f, k, v) for k in range(3)])
    wilson(x)


def wilson(x):
    """One Wilson line (0, y, z)/3 in plane 1, all y, z modulo 3 x the root lattice."""
    zero = np.zeros(6, int)
    grid = np.array(list(itertools.product(range(3), repeat=6)))  # coefficients on simple roots
    vec = grid @ C
    code = 3 ** np.arange(5, -1, -1)
    n27 = np.einsum("ij,jk,ik->i", vec, CI3, vec)
    # short[v][class] = number of vectors with 27 x norm = 0 and = 6 in each class of w
    short = np.zeros((729, 3, 2), int)
    for i, v in enumerate(vec):
        for c, n, _ in near(v):
            if n in (0, 6):
                short[i, c, n // 6] += 1
    gx = np.rint(np.linalg.solve(C.astype(float), x)).astype(int) % 3
    total = np.zeros((729, 729, 2), int)
    good = np.ones((729, 729), bool)
    for n in range(3):
        i2 = ((gx + n * grid) % 3) @ code
        i3 = ((n * grid) % 3) @ code
        good &= (n27[i2][:, None] + n27[i3][None] - 42) % 18 == 0
        for hand, tot in ((1, 2), (2, 1)):  # classes of the other two add up to minus the first
            for c in range(3):
                a, b = short[i2, c], short[i3, (tot - c) % 3]
                k = a[:, 0][:, None] * b[:, 1][None] + a[:, 1][:, None] * b[:, 0][None]
                total[:, :, hand - 1] += 3 * k
    count = Counter(map(tuple, total[good]))
    print("Wilson lines (0, y, z)/3 in plane 1:", int(good.sum()), "level matched of", 729**2)
    print(
        "   (27, 27bar) of the first E6:",
        dict(sorted((tuple(map(int, k)), n) for k, n in count.items())),
    )
    v = [zero, x, zero]
    three = np.argwhere(
        good & (np.abs(total[:, :, 0] - total[:, :, 1]) == 3) & (total.min(axis=2) == 0)
    )
    print("   exactly three families of one hand:", len(three))
    both = [t for t in three if t[1] == 0]
    print("   of them with the third E6 whole too:", len(both))
    for j, k in [*three[:2], *both[:2]]:
        w = [zero, vec[j], vec[k]]
        f = fields(v, w)
        left = [
            sum(int(dot9(q, v[i])) % 9 == 0 == int(dot9(q, w[i])) % 9 for q in ROOTS)
            for i in range(3)
        ]
        print(
            "   3W (simple roots) =",
            grid[j],
            grid[k],
            "| roots kept in the three E6:",
            left,
            "| (27, 27bar):",
            [whole(f, i, v, w) for i in range(3)],
            "| anomalies cancel:",
            anomaly_ok(f, 1),
            "| charged fields",
            sum(f.values()),
        )
        print("      (E6, roots, rank, one-loop b):", running(f, v, w))


if __name__ == "__main__":
    report_a()
    report_b()
