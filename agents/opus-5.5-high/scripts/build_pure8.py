# ruff: noqa: E501, E741
"""build-pure8: a second operation of order three on the 27 strings of build_pure.py  (report build-pure8.md)

phases : free phases of the pair (1,1,2)/6 and a turn of a third, and what an order-three cut leaves of the hidden E6
turns  : which turns of the E6 lattice commute with (1,1,2)/6 and keep one supersymmetry (all 51840 elements of the Weyl group)
"""
import collections
import itertools
import sys

import numpy as np

C = collections.Counter


def e6():
    e = np.eye(8)
    return np.array([(e[0] + e[7] - e[1:7].sum(0)) / 2, e[0] + e[1]] + [e[i + 1] - e[i] for i in range(4)])


def phases():
    for w in ((0, 1, 2), (1, 2, 0)):
        pl = [(a, b) for a, b in zip((1, 1, 4), w, strict=True)]
        no = {((s * a) % 6, (s * b) % 3) for a, b in pl for s in (1, -1)} | {(0, 0)}
        free = [x for x in itertools.product(range(6), range(3)) if x not in no]
        print("second turn", w, "/3: matter phases", sorted(no - {(0, 0)}), "free", free)
        print("   phases (0, any) and (3, any) free:", all((a, b) in free for a in (0, 3) for b in range(3) if (a, b) != (0, 0)))


def weyl():
    S = e6()
    G = S @ S.T
    gen = []
    for i in range(6):                                                            # in the basis of simple roots, on the coefficients
        M = np.eye(6, dtype=int)
        M[:, i] -= np.round(G[:, i]).astype(int)
        gen.append(M)
    seen, new = {np.eye(6, dtype=int).tobytes()}, [np.eye(6, dtype=int)]
    allm = list(new)
    while new:
        nxt = []
        for m in new:
            for g in gen:
                x = m @ g
                k = x.tobytes()
                if k not in seen:
                    seen.add(k)
                    nxt.append(x)
        allm += nxt
        new = nxt
    return np.array(allm)


def poly(M):
    return tuple(np.round(np.poly(M)).astype(int).tolist())


def angles(M):
    a = np.sort(np.round(np.angle(np.linalg.eigvals(M)) / 2 / np.pi * 6, 3) % 6)
    return tuple(np.round(a).astype(int).tolist())


def turns():
    W = weyl()
    print("elements of the Weyl group", len(W))
    want = tuple(sorted((1, 1, 2, 4, 5, 5)))
    tr = np.trace(W, axis1=1, axis2=2)
    th = next(m for m in W[tr == 1] if angles(m) == want and (np.linalg.matrix_power(m, 6) == np.eye(6)).all())
    for name, H in (("proper", W), ("with minus one (needs a turn on the left)", -W)):
        Z = H[(H @ th == th @ H).all((1, 2))]
        w, U = np.linalg.eig(th.astype(float))
        print(name, ": commute with the turn", len(Z))
        hol = [np.abs(w - np.exp(2j * np.pi * q)) < 1e-6 for q in (1 / 6, 1 / 3)]        # holomorphic: the two planes at 1/6 and the one at -1/3
        c = C()
        for z in Z:
            n = next(k for k in range(1, 40) if (np.linalg.matrix_power(z, k) == np.eye(6)).all())
            A = np.linalg.inv(U) @ z @ U
            two, one = np.linalg.eigvals(A[np.ix_(hol[0], hol[0])]), np.conj(A[np.ix_(hol[1], hol[1])][0, 0])
            susy = abs(two.prod() * one - 1) < 1e-6
            ph = tuple(sorted(np.round(np.angle(two) / 2 / np.pi * 36).astype(int) % 36)), int(np.round(np.angle(one) / 2 / np.pi * 36)) % 36
            c[n, ph, bool(susy)] += 1
        for k, m in sorted(c.items()):
            print("    order", k[0], "turn of the two equal planes and of the third, in 36ths", k[1], "one supersymmetry kept" if k[2] else "breaks it", m)


if __name__ == "__main__":
    print("==", sys.argv[1], flush=True)
    dict(phases=phases, turns=turns)[sys.argv[1]](*sys.argv[2:])
