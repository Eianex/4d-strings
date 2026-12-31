# ruff: noqa: E501, E741
"""build-cube: SU(3) x SU(3) x SU(3) whole from the string down to M3  (R18079, R18140-R18149, R18180-R18189)

hand            : one loop; where the three forces meet for each number of light Higgs doublets, with the superpartners at m <= M3
exchange PLACE ... : one string of the E6 mother: matter under SU(3)^3, and whether the exchange colour -> left -> right is a map of the lattice that keeps turn, line and spectrum
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_cube.py COMMAND ...
"""
import collections
import itertools
import math
import os
import sys

import numpy as np

Z, P2 = np.array([59.0, 29.6, 8.45]), 2 * math.pi            # 1/alpha at the Z: hypercharge / (5/3), weak, colour


def plain(d):
    """slopes without superpartners, d scalar doublets"""
    return np.array([4 + d / 10, -10 / 3 + d / 6, -7.])


def super_(n):
    """slopes with superpartners, n pairs of Higgs doublets"""
    return np.array([6 + .6 * n, n, -3.])


def at(M, m, d, n):
    m = min(m, M)
    return Z - (plain(d) * math.log(m / 91.19) + super_(n) * math.log(M / m)) / P2


def best(m, d, n):
    """M3 with the least half spread; m None: superpartners at M3 itself"""
    return min((float(np.ptp(v)) / 2, M, v) for M in 10**np.arange(10, 18.01, .02) if m is None or M >= m for v in [at(M, m or M, d, n)])


def hand():
    print("superpartners at M3 (m = M3); d scalar doublets at the weak scale")
    for d in (1, 2, 3, 5, 6, 7, 8, 9):
        s, M, v = best(None, d, 1)
        print(f"  d {d}: miss {s:.2f} at M3 {M:.1e} GeV, 1/alpha {v.round(1).tolist()}")
    print("superpartners at m below M3; n pairs of Higgs above m, d doublets below")
    for d, n in ((1, 1), (2, 1), (1, 2), (1, 3), (2, 3), (6, 3)):
        print(f"  d {d}, n {n}:", "; ".join(f"m {m:.0e}: {best(m, d, n)[0]:.2f} at {best(m, d, n)[1]:.0e}" for m in (1e3, 1e5, 1e7, 1e9, 1e11, 1e13)))
    print("above M3: slope of each SU(3) = -9 + 9 (three 27) + number of light sets; largest number of sets light all the way with 1/alpha > 1 and > 8 at 5.3e17")
    for d in (6, 7, 9):
        s, M, v = best(None, d, 1)
        L = math.log(5.3e17 / M) / P2
        print(f"  d {d}: 1/alpha {v.mean():.1f} at {M:.1e}; sets {(v.mean() - 1) / L:.1f} and {(v.mean() - 8) / L:.1f}")


def mother(a="6,14,0,5"):
    """build_line3 for one mother of build_turn123"""
    import build_turn123 as B
    B.patch()
    os.environ.update(THIRD="D4A2", MOTHER=",".join(map(str, B.index(*map(int, a.split(","))))))
    import build_line3 as L
    return L


def three(L, x):
    """simple roots of colour, left, right, ordered so that every 27 is (3, 3bar, 1) + (1, 3, 3bar) + (3bar, 1, 3); None if they are not three SU(3)"""
    X, sm = x["X"], x["sm"]
    b = [L.simple(z) for z in L.blocks(x["g"]) if (abs(z @ sm.T) > 1e-6).any()]
    if len(b) != 3 or any(len(z) != 2 for z in b):
        return None
    col = next(k for k, z in enumerate(b) if (abs(z @ sm[:2].T) > 1e-6).any())
    left = next(k for k, z in enumerate(b) if (abs(z @ sm[2]) > 1e-6).any())
    c, l, r = b[col], b[left], b[3 - col - left]
    w = lambda z: np.round(X @ z.T).astype(int)                                # noqa: E731
    for l_, r_ in itertools.product((l, l[::-1]), (r, r[::-1])):
        A, B, D = w(c), w(l_), w(r_)
        n = lambda P, Q, O: int(((P == (1, 0)).all(1) & (Q == (0, 1)).all(1) & (O == 0).all(1)).sum())      # noqa: E731
        if n(A, B, D) and n(B, D, A) and n(D, A, B):
            return c, l_, r_
    return None


def exchange(*places):
    L = mother()
    O = L.classes()
    for o in places:
        i, j, m, e, _ = map(int, o.split(","))
        x = L.look(tuple(map(int, o.split(","))), O)[1]
        t = three(L, x)
        if t is None:
            print("place", o, "SU(3)^3 is not whole or larger")
            continue
        X, lab = x["X"], x["lab"]
        w = [np.round(X @ z.T).astype(int) for z in t]
        top = np.all([(z >= 0).all(1) for z in w], axis=0)
        print("place", o, "highest weights under (colour, left, right):", sorted(collections.Counter(tuple("".join(map(str, z[k])) for z in w) for k in np.flatnonzero(top)).items()))
        # orthogonal map: planes colour -> left -> right -> colour, the rest fixed
        a = np.vstack(t)
        M = np.eye(33)
        dual = np.linalg.pinv(a).T
        M += sum(np.outer(a[(k + 2) % 6] - a[k], dual[k]) for k in range(6))
        assert abs(M @ M.T - np.eye(33)).max() < 1e-6 and abs(M @ M @ M - np.eye(33)).max() < 1e-6
        roots = L.comp("E8")[0]
        key = lambda Z: {tuple(q) for q in np.round(Z * 72).astype(int).tolist()}                            # noqa: E731
        R = np.hstack([roots, np.zeros((len(roots), 33 - roots.shape[1]))])
        print("   the exchange keeps the lattice (roots of the first E8 go to roots):", key(R @ M.T) == key(R))
        V, W, n = np.concatenate(L.VV), np.concatenate([O[0][i], O[1][j], O[2][m]]), roots.shape[1]
        fine = [(*z[:2], *np.round(6 * np.r_[z[2], z[3]]).astype(int).tolist()) for z in lab]
        # the fourth plane of the first E8 (its hidden SU(3)): the exchange may come with one of the twelve maps of that hexagon
        r4 = roots[(abs(roots @ a[:, :n].T) < 1e-6).all(1)]
        a1 = r4[0]
        a2 = next(q for q in r4 if abs(q @ a1 + 1) < 1e-6)
        rest = np.linalg.pinv(np.array([a1, a2])).T
        found = []
        for b1, b2 in itertools.product(r4, r4):
            if abs(abs(b1 @ b2) - 1) > 1e-6 or b1 @ b2 > 0:
                continue
            H = np.eye(33)
            H[:n, :n] += np.outer(b1 - a1, rest[0]) + np.outer(b2 - a2, rest[1])
            G = M @ H
            good = moved(roots, G @ V - V), moved(roots, G @ W - W)
            if all(good):
                k, Q = 1, G
                while abs(Q - np.eye(33)).max() > 1e-6:
                    k, Q = k + 1, Q @ G
                found.append((k, G))
        print("   without help the line moves by a lattice vector:", moved(roots, M @ W - W), "(three times:", moved(roots, 3 * (M @ W - W)), "); turn:", moved(roots, M @ V - V), "; roots of the fourth plane left whole", int(sum(abs(r4 @ W[:n] - np.round(r4 @ W[:n])) < 1e-6)), "of 6")
        print("   maps of the fourth plane that make turn and line stay (order of the whole map):", [k for k, _ in found])
        for k, G in found:
            print("     order", k, "spectrum goes to itself:", {nm: spectrum(X @ G.T, f) == spectrum(X, f) for nm, f in (("sector, planes, right momentum", fine), ("sector", [z[:2] for z in lab]))})


def moved(roots, d):
    """is d a vector of the lattice (first E8 only)?"""
    n = roots.shape[1]
    q = roots @ d[:n]
    return bool(abs(q - np.round(q)).max() < 1e-6 and abs(d[n:]).max() < 1e-6)


def spectrum(X, tags):
    return collections.Counter((*t, *q) for t, q in zip(tags, np.round(X * 72).astype(int).tolist(), strict=True))


if __name__ == "__main__":
    {"hand": hand, "exchange": exchange}[sys.argv[1]](*sys.argv[2:])
