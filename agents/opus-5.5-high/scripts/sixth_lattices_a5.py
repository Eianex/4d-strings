# ruff: noqa: E501, E741
r"""Input of sixth_lattices_orbits.cpp for N(A5^4 D4) minus an A2 of the D4: four A5 and the rank-two lattice K  (task sixth-lattices)

Only the strings with colour in the first A5 and an unbroken hidden SU(5) in the second one: the case where two odd hidden groups, SU(5) and SU(3), are possible.
Symmetries: Weyl groups, translations by L*, permutations and conjugations of the A5 that keep the glue code (with triality on K), the turns of K.
Run: python FILE OUT.txt [KIND]  (then ./orbits OUT.txt > LIST)  |  python FILE test LIST        KIND: simple factor asked in the second A5 (default A4 = SU(5); A5 = SU(6), D3 = SU(4), any = no condition)
"""
import itertools
import sys

import numpy as np
import sixth_lattices_engine as Q
from nosusy_e6_list import alcove
from nosusy_z3_class import algebra
from sixth_lattices_d4 import class_map, lab_of, s3

E = Q.E
R, S, MK, W, LAB = E.comp("A5")
KL = E.comp("K")[4]


def label(t, x):
    return alcove("A5", x) if t == "A5" else lab_of(t, x)


def rot(t, y):
    return np.array([label(t, x[1] + y) for x in E.comp(t)[4]])


def group(second=True):
    G = s3()
    cm = [class_map(g) for g in G]
    H = sorted({(*w[:4], w[4] // 3) for w, _ in Q.EXTRA["A5^4"][1]})
    Hs = set(H)
    con = np.array([label("A5", -x[1]) for x in LAB])
    kl = np.array([[label("K", x[1] @ np.kron(np.eye(2), g) * e) for x in KL] for g in G for e in (1, -1)])
    td = [rot("A5", min(E.lattice("A5", g), key=lambda y: y @ y)) for g in range(6)]
    tk = [rot("K", min(E.lattice("K", g), key=lambda y: y @ y)) for g in range(12)]
    auts, out = [], []
    for p in itertools.permutations(range(4)):
        for s in itertools.product((1, -1), repeat=4):
            for m in range(6):
                if all((*(s[i] * h[p[i]] % 6 for i in range(4)), cm[m][h[4]]) in Hs for h in H):
                    auts.append((p, s, m))
    for p, s, m in auts:
        if p[0] != 0 or second and p[1] != 1:
            continue
        for e in range(2):
            for w, _ in Q.EXTRA["A5^4"][1]:
                out.append(((*p, 4), [td[w[i]][con if s[i] < 0 else np.arange(len(con))] for i in range(4)] + [tk[w[4]][kl[2 * m + e]]]))
    return auts, out


def kinds():
    out = []
    for x in LAB:
        q = R @ x[1]
        out.append([n for n, _ in algebra(R[np.abs(q - np.round(q)) < 1e-6])])
    return out


def test(path, n=200, seed=3):
    have = {l.strip() for l in open(path)}
    _, G = group()
    rng, kd = np.random.default_rng(seed), kinds()
    zero = [w for w, j in Q.EXTRA["A5^4"][1] if j == 0]
    five = [k for k, x in enumerate(kd) if "A4" in x]
    ks = [E.comp("K")[4][i] for i in range(144)]
    got = tot = 0
    while tot < n:
        w = zero[rng.integers(len(zero))]
        a = [int(rng.choice([k for k in range(len(LAB)) if LAB[k][2] == w[i] and (i != 1 or k in five)] or [-1])) for i in range(4)]
        if min(a) < 0 or "A2" not in kd[a[0]] or not any("A1" in kd[a[i]] for i in (0, 2, 3)):
            continue
        a.append(int(rng.choice([k for k in range(144) if ks[k][2] == w[4]])))
        q = 3 * (sum(LAB[a[i]][1] @ LAB[a[i]][1] for i in range(4)) + ks[a[4]][1] @ ks[a[4]][1])
        if abs(q - round(q)) > 1e-6:
            continue
        tot += 1
        got += any(" ".join(str(int(m[i][a[p[i]]])) for i in range(5)) in have for p, m in G)
    return got, tot


if __name__ == "__main__":
    if sys.argv[1] == "test":
        print(test(sys.argv[2]))
        sys.exit()
    kd, second = kinds(), sys.argv[2] if len(sys.argv) > 2 else "A4"
    auts, G = group(second != "any")
    print("automorphisms", len(auts), "group that keeps the first two", len(G), "colour labels", sum("A2" in k for k in kd), f"{second} labels", sum(second in k for k in kd))
    with open(sys.argv[1], "w") as f:
        print(5, file=f)
        print(0, 1, 4, 2, 3, file=f)
        for i in range(5):
            lab = LAB if i < 4 else KL
            print(len(lab), file=f)
            for k, x in enumerate(lab):
                c = x[2] if i != 1 or second == "any" or second in kd[k] else 99             # the second A5 must keep SU(5), or KIND
                print(c, x[1] @ x[1], int(i < 4 and "A1" in kd[k]), file=f)
        c = [i for i, k in enumerate(kd) if "A2" in k]
        print(len(c), *c, file=f)
        w = [w for w, j in Q.EXTRA["A5^4"][1] if j == 0]
        print(len(w), file=f)
        for x in w:
            print(*x, file=f)
        print(len(G), file=f)
        for p, m in G:
            print(*p, file=f)
            for x in m:
                print(*x, file=f)
