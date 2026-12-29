# ruff: noqa: E501, E741
r"""Input of sixth_lattices_orbits.cpp for N(D4^6) minus an A2: five D4 and the rank-two lattice K; colour in the first D4  (task sixth-lattices)

Symmetries: Weyl groups (Kac labels), translations by L*, automorphisms of the hexacode that fix the sixth letter (acting on each D4 by triality), and the turns of K.
Run: python FILE OUT.txt   (then ./orbits OUT.txt > LIST)  |  python FILE test LIST
"""
import itertools
import sys

import numpy as np
import sixth_lattices_engine as Q
from nosusy_e6_list import alcove
from nosusy_z3_class import algebra

E = Q.E
R, S, MK, W, LAB = E.comp("D4")
KL = E.comp("K")[4]


def rot(t, y):
    return np.array([lab_of(t, x[1] + y) for x in E.comp(t)[4]])


def lab_of(t, x):
    if t == "D4":
        return alcove("D4", x)
    s = E.comp("K")[1]
    m = np.round(12 * x @ np.linalg.pinv(s)).astype(int)
    assert np.abs(m @ s / 12 - x).max() < 1e-6
    return int(m[0] % 12 * 12 + m[1] % 12)


def s3():
    """Orthogonal maps of the planes (A2, diagonal A2, diagonal A2) for S3 on the classes: Weyl group of the diagonal A2 (fixes kappa), with a matching map of D4 from the diagram."""
    a, b = Q.A2S
    refl = lambda r: np.eye(3) - np.outer(r, r)                         # noqa: E731
    G = [np.eye(3)]
    for g in G:
        for r in (refl(a), refl(b)):
            h = g @ r
            if all(np.abs(h - x).max() > 1e-6 for x in G):
                G.append(h)
    assert len(G) == 6
    return G


def class_map(g):
    """0..3 -> 0..3 of an element of S3 (acts on column vectors x g)."""
    out = []
    for d in range(4):
        y = Q.HALF[d] @ g
        out.append(next(e for e in range(4) if np.abs((c := (y - Q.HALF[e]) @ np.linalg.pinv(Q.A2S)) - np.round(c)).max() < 1e-6))
    return tuple(out)


def group():
    G = s3()
    cm = [class_map(g) for g in G]
    assert len(set(cm)) == 6
    H = sorted({(*w[:5], w[5] // 3) for w, _ in Q.EXTRA["D4^5"][1]})
    Hs = set(H)
    by3 = {}
    for h in H:
        by3[h[:3]] = h
    big = [np.kron(np.diag([1, 0, 0]), np.eye(3)) + np.kron(np.diag([0, 1, 1]), g) for g in G]
    dl = np.array([[alcove("D4", x[1] @ b) for x in LAB] for b in big])
    kl = np.array([[lab_of("K", x[1] @ np.kron(np.eye(2), g) * e) for x in KL] for g in G for e in (1, -1)])
    auts = []
    for p in itertools.permutations(range(1, 5)):
        p = (0, *p, 5)                                                 # d[i] = m_i(c[p[i]]); colour stays at 0, K at 5
        for m in itertools.product(range(6), repeat=3):
            tab = [{} for _ in range(6)]
            ok = True
            for h in H:
                t = by3[tuple(cm[m[i]][h[p[i]]] for i in range(3))]
                for i in range(6):
                    if tab[i].setdefault(h[p[i]], t[i]) != t[i]:
                        ok = False
                if not ok:
                    break
            if ok:
                ms = [cm.index(tuple(tab[i][x] for x in range(4))) for i in range(6)]
                assert all(tuple(cm[ms[i]][h[p[i]]] for i in range(6)) in Hs for h in H)
                auts.append((p, ms))
    # translations by L*
    td = [rot("D4", min(E.lattice("D4", g), key=lambda y: y @ y)) for g in range(4)]
    tk = [rot("K", min(E.lattice("K", g), key=lambda y: y @ y)) for g in range(12)]
    out = []
    for p, ms in auts:
        for e in range(2):
            base = [dl[ms[i]] for i in range(5)] + [kl[2 * ms[5] + e]]
            for w, _ in Q.EXTRA["D4^5"][1]:
                out.append((p, [td[w[i]][base[i]] for i in range(5)] + [tk[w[5]][base[5]]]))
    return auts, out


def test(path, n=300, seed=3):
    """Random admissible V with colour at position 0: is some element of its orbit in the list?"""
    have = {l.strip() for l in open(path)}
    _, G = group()
    rng = np.random.default_rng(seed)
    zero = [w for w, j in Q.EXTRA["D4^5"][1] if j == 0]
    got = tot = 0
    kd = kinds()
    while tot < n:
        w = zero[rng.integers(len(zero))]
        x = []
        for t, g in zip(E.Left("D4^5").types, w, strict=True):
            s = E.comp(t)[1]
            y = rng.integers(-3, 4, len(s)) @ s + min(E.lattice(t, g), key=lambda y: y @ y)
            x.append(y / 6)
        q = 3 * sum(y @ y for y in x)
        if abs(q - round(q)) > 1e-6:
            continue
        a = [lab_of(t, y) for t, y in zip(E.Left("D4^5").types, x, strict=True)]
        if "A2" not in kd[a[0]] or not any("A1" in kd[i] for i in a[1:5]):
            continue
        tot += 1
        got += any(" ".join(str(int(m[i][a[p[i]]])) for i in range(6)) in have for p, m in G)
    return got, tot


def kinds():
    out = []
    for x in LAB:
        q = R @ x[1]
        out.append([n for n, _ in algebra(R[np.abs(q - np.round(q)) < 1e-6])])
    return out


if __name__ == "__main__":
    if sys.argv[1] == "test":
        print(test(sys.argv[2]))
        sys.exit()
    auts, G = group()
    kd = kinds()
    print("automorphisms", len(auts), "group", len(G), "colour labels", sum("A2" in k for k in kd))
    with open(sys.argv[1], "w") as f:
        print(6, file=f)
        print(0, 5, 1, 2, 3, 4, file=f)
        for i in range(6):
            lab = LAB if i < 5 else KL
            print(len(lab), file=f)
            for k, x in enumerate(lab):
                print(x[2], x[1] @ x[1], int(i < 5 and "A1" in kd[k]), file=f)
        c = [i for i, k in enumerate(kd) if "A2" in k]
        print(len(c), *c, file=f)
        w = [w for w, j in Q.EXTRA["D4^5"][1] if j == 0]
        print(len(w), file=f)
        for x in w:
            print(*x, file=f)
        print(len(G), file=f)
        for p, m in G:
            print(*p, file=f)
            for x in m:
                print(*x, file=f)
