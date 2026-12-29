# ruff: noqa: E501, E741
r"""Input of sixth_lattices_orbits.cpp for N(A4^6) minus an A2: five A4 and the complement J4 of A2 in A4 (roots A1, one U(1))  (task low-ky-2, step 2)

Only the strings with colour in the first A4 and an unbroken hidden SU(5) in the second one.  Weak in any of the others.
Symmetries: Weyl groups, translations by L*, permutations and conjugations that keep the glue code, reflection of J4.
Run: python FILE OUT.txt   |  python FILE test LIST  |  python FILE anomaly LIST
"""
import itertools
import sys

import numpy as np
import sixth_lattices_engine as Q
from nosusy_z3_class import algebra

E = Q.E
T4, J = E.comp("A4"), E.comp("J4")
WORDS = Q.EXTRA["A4^5"][1]


def alcove(x):
    """Label of a vector of the A4: gaps of the sorted coordinates."""
    r, s, m, w, lab = T4
    x = x.copy()
    hi = r[(r @ w.T @ np.ones(4)).argmax()]
    while True:
        a = s @ x
        i = int(a.argmin())
        if a[i] < -1e-9:
            x = x - a[i] * s[i]
        elif hi @ x > 1 + 1e-9:
            x = x - (hi @ x - 1) * hi
        else:
            k = tuple(int(z) for z in np.round(6 * a))
            return next(i for i, y in enumerate(lab) if y[0][1:] == k)


_at = {}


def jlabel(x):
    s = J[1]
    if not _at:
        for i, (_, v, _) in enumerate(J[4]):
            c = v @ np.linalg.pinv(s)
            _at[tuple(np.round((c - np.floor(c + 1e-9)) * 180).astype(int) % 180)] = i
        assert len(_at) == len(J[4])
    c = x @ np.linalg.pinv(s)
    return _at[tuple(np.round((c - np.floor(c + 1e-9)) * 180).astype(int) % 180)]


def kinds(t):
    r, lab = E.comp(t)[0], E.comp(t)[4]
    return [[n for n, _ in algebra(r[np.abs(r @ v - np.round(r @ v)) < 1e-6])] for _, v, _ in lab]


def group():
    H = {(*w[:5], w[5] // 3) for w, _ in WORDS}
    con = np.array([alcove(-v) for _, v, _ in T4[4]])
    root = J[0][0]
    jm = {(s, e): np.array([jlabel(s * (v - (v @ root) * root if e else v)) for _, v, _ in J[4]]) for s in (1, -1) for e in (0, 1)}
    ta = [np.array([alcove(v + min(E.lattice("A4", g), key=lambda y: y @ y)) for _, v, _ in T4[4]]) for g in range(5)]
    tj = [np.array([jlabel(v + min(E.lattice("J4", g), key=lambda y: y @ y)) for _, v, _ in J[4]]) for g in range(15)]
    out, one = [], np.arange(len(T4[4]))
    for q in itertools.permutations((2, 3, 4)):
        p = (0, 1, *q)
        for s in itertools.product((1, -1), repeat=6):
            if all((*(s[i] * h[p[i]] % 5 for i in range(5)), s[5] * h[5] % 5) in H for h in H):
                for e in (0, 1):
                    for w, _ in WORDS:
                        out.append(((*p, 5), [ta[w[i]][con if s[i] < 0 else one] for i in range(5)] + [tj[w[5]][jm[s[5], e]]]))
    return out


if __name__ == "__main__":
    ka, kj = kinds("A4"), kinds("J4")
    if sys.argv[1] == "anomaly":                                         # sum (p.a)^3 = (a.a)(A.a)/4 for every a: gravitational, cubic and mixed anomalies cancelled by one axion
        from sixth_susy_engine import chirals
        L, rng = E.Left("A4^5"), np.random.default_rng(5)
        rows = [tuple(map(int, l.split())) for l in open(sys.argv[2])]
        worst = 0.
        for i in rng.choice(len(rows), 12):
            P = np.array([x[1] for x in chirals(L, rows[i])])
            for _ in range(3):
                a = rng.normal(size=P.shape[1])
                a = a @ np.linalg.pinv(P, 1e-9) @ P
                worst = max(worst, abs(((P @ a)**3).sum() - a @ a * (P.sum(0) @ a) / 4) / np.abs(P @ a).max()**3)
            print(rows[i], len(P), "anomalous" if np.abs(P.sum(0)).max() > 1e-6 else "", worst)
        sys.exit()
    G = group()
    if sys.argv[1] == "test":
        have = {l.strip() for l in open(sys.argv[2])}
        rng, got, tot = np.random.default_rng(3), 0, 0
        zero = [w for w, j in WORDS if j == 0]
        while tot < 200:
            w = zero[rng.integers(len(zero))]
            a = [int(rng.choice([k for k, x in enumerate(T4[4]) if x[2] == w[i] and (i != 1 or "A4" in ka[k])])) for i in range(5)] + [int(rng.choice([k for k, x in enumerate(J[4]) if x[2] == w[5]]))]
            q = 3 * (sum(T4[4][k][1] @ T4[4][k][1] for k in a[:5]) + J[4][a[5]][1] @ J[4][a[5]][1])
            if "A2" not in ka[a[0]] or not (any("A1" in ka[k] for k in a[:5]) or "A1" in kj[a[5]]) or abs(q - round(q)) > 1e-6:
                continue
            tot += 1
            got += any(" ".join(str(int(m[i][a[p[i]]])) for i in range(6)) in have for p, m in G)
        print(got, tot)
        sys.exit()
    print("group", len(G), "labels", len(ka), len(kj), "colour", sum("A2" in k for k in ka), "SU(5)", sum("A4" in k for k in ka))
    with open(sys.argv[1], "w") as f:
        print(6, file=f)
        print(0, 1, 5, 2, 3, 4, file=f)
        for i in range(6):
            lab, kd = (T4[4], ka) if i < 5 else (J[4], kj)
            print(len(lab), file=f)
            for k, x in enumerate(lab):
                print(x[2] if i != 1 or "A4" in kd[k] else 99, x[1] @ x[1], int("A1" in kd[k]), file=f)
        c = [i for i, k in enumerate(ka) if "A2" in k]
        print(len(c), *c, file=f)
        w = [w for w, j in WORDS if j == 0]
        print(len(w), file=f)
        for x in w:
            print(*x, file=f)
        print(len(G), file=f)
        for p, m in G:
            print(*p, file=f)
            for x in m:
                print(*x, file=f)
