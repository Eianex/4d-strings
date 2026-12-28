# ruff: noqa: E501, E741
r"""D = 8 with the only right plane turned by k/9 of a circle  (task origin-18, orders other than 3).

A right turn of order 9 needs an isometry g of the even unimodular lattice of signature (18, 2) with the six primitive ninth roots of 1 on a sublattice of signature (4, 2):
four left directions turn as well (the other two pairs of angles).  No size is left (one pair of each root), so the lemma of origin18_lemma.py does not say that something stays flat.
Case studied: the sublattice is A2 + 2 U (discriminant 3, the smallest one) and its complement I = E8 + E6, where g acts as a shift v with 9 v in I.
Sector a: p in I* + a v, left energy -1 + e(a) + p^2/2 + modes, right energy of NS with phi_a = a phi_1, phi_1 = k/9 + (0 or 1) with even numerator, so that g^9 = 1 on fermions.
For a prime to 3 the projection is only E_L = E_R; for a = 3, 6 a level that both sides have is counted as a tachyon if one of the three fixed points or the modes can carry it (necessary condition
for a clean string: listed as `sector 3`).
Run: python FILE
"""
import itertools
from collections import Counter

import numpy as np
from nosusy_z3_class import E6R, kac
from nosusy_z3_model import E8

R8 = E8[np.abs((E8 * E8).sum(1) - 2) < .1]


def e6dual(cap=6.):
    from nosusy_z3_class import simple
    s = simple(E6R, np.random.default_rng(3).normal(size=E6R.shape[1]))
    w = np.linalg.pinv(s).T
    x = np.zeros((1, E6R.shape[1]))
    seen = {tuple(np.zeros(6, int)): x[0]}
    small = [np.zeros(E6R.shape[1])] + [np.array(v) for v in E6R]
    for i in range(6):                                                     # orbit of the minimal weights
        if abs(w[i] @ w[i] - 4 / 3) < 1e-6:
            orb, new = {tuple(np.round(w[i], 5)): w[i]}, [w[i]]
            while new:
                y = new.pop()
                for r in E6R:
                    z = y - (y @ r) * r
                    k = tuple(np.round(z, 5) + 0.)
                    if k not in orb:
                        orb[k] = z
                        new.append(z)
            small += list(orb.values())
    small = np.unique(np.round(small, 8) + 0., axis=0)
    out = small
    for _ in range(2):
        out = (out[:, None] + small[None]).reshape(-1, small.shape[1])
        out = out[(out * out).sum(1) <= cap + 1e-6]
        out = np.unique(np.round(out, 6) + 0., axis=0)
    del seen
    return out


D6 = e6dual()


def coset(L, s, cap):
    """Counter of p^2 <= cap in L + s."""
    while True:
        x = L + s
        n = (x * x).sum(1)
        if n.min() > s @ s - 1e-9:
            break
        s = x[n.argmin()]
    n = np.round(n * 162).astype(int)
    return Counter(n[n <= cap * 162 + .5].tolist())


def modes(angles, cap):
    """Energies of left modes: planes with angle t have t and 1 - t; 14 + 6 flat ones have 1.  {162 E: number}"""
    out = Counter({0: 1})
    for t in angles:
        for m in (t % 1, 1 - t % 1):
            step = round(162 * m)
            new = Counter()
            for e, c in out.items():
                for n in range(0, int(cap * 162) // step + 1):
                    if e + n * step <= cap * 162:
                        new[e + n * step] += c
            out = new
    return out


def right(phi, fermions=False):
    """{162 E: number} for E <= 0 in NS (or R), turned plane with rotation phi (fermion shift phi, GSO odd)."""
    t = phi % 1
    out = Counter()
    bos = modes([t], 1.)
    for r in itertools.product(range(-3, 4), repeat=1):
        r = r[0]
        for others, mult in ((0, 1), (1, 6)) if not fermions else ((.75, 4),):
            if not fermions and (r + others) % 2 == 0:
                continue
            x = r + phi + (.5 if fermions else 0)
            h = x * x / 2 + (others / 2 if not fermions else 3 / 8) + t * (1 - t) / 2 - .5
            for m, c in bos.items():
                e = round(162 * h) + m
                if e <= 0:
                    out[e] += c * mult
    return out


def check(p1, p2, k):
    """Tachyons by sector a = 1, 2, 4 (a and -a are conjugate) and 3, or None if the level does not match."""
    others = [x for x in (1, 2, 4) if x != k]
    phi1 = k / 9 if k % 2 == 0 else k / 9 + 1
    res = {}
    for a in (1, 2, 4, 3):
        ang = [a * x / 9 for x in others]
        e0 = -1 + sum((t % 1) * (1 - t % 1) / 2 for t in ang)
        L, w = Counter(), modes(ang, 1.2)
        for x, c in p1[a].items():
            for y, d in p2[a].items():
                for m, f in w.items():
                    L[round(162 * e0) + (x + y) / 2 + m] += c * d * f
        R = right(((a * phi1 + 1) % 2) - 1)
        if a == 1:
            gap = min(abs(((l - r) / 18) - round((l - r) / 18)) for l in list(L)[:1] for r in list(R)[:1])
            if gap > 1e-6:
                return None
        res[a] = sum(R[e] * L.get(e, 0) for e in R if e < 0)
        res[f"m{a}"] = R[0] * L.get(0, 0)
    return res


if __name__ == "__main__":
    k8, k6 = kac(R8, 9), kac(E6R, 9)
    print("shifts of order 9 up to equivalence: E8", len(k8), "E6", len(k6), flush=True)
    c8 = [{a: coset(E8, a * V, 3.) for a in (1, 2, 3, 4)} for V, _ in k8]
    c6 = [{a: coset(D6, a * V, 3.) for a in (1, 2, 3, 4)} for V, _ in k6]
    for k in (1, 2, 4):
        n, best, clean3 = 0, [], 0
        for i, j in itertools.product(range(len(k8)), range(len(k6))):
            r = check(c8[i], c6[j], k)
            if r is None:
                continue
            n += 1
            clean3 += r[3] == 0
            best.append((r[1] + r[2] + r[4] + r[3], r, k8[i][1], k6[j][1]))
        best.sort(key=lambda x: x[0])
        print("right angle", k, "/ 9: level-matched", n, "clean in sector 3:", clean3, "least tachyons:", *best[:4], sep="\n   ", flush=True)
