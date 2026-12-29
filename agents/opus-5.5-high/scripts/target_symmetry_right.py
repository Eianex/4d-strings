# ruff: noqa: E501, E741
r"""Phases of W under the turns of the right E6 lattice that commute with the twist  (task target-symmetry, part 2)

Aut(E6) = Weyl group x {1, -1}; an element of the Weyl group keeps the classes E6*/E6, -1 exchanges them.  For the two twists with one supersymmetry, (1/3, 1/3, 1/3) and (1/6, 1/6, -1/3), list the commutant in the Weyl group and the determinant on the three holomorphic planes: that is the phase of W.
Run: python FILE
"""
from collections import Counter

import numpy as np

C = np.zeros((6, 6), int)
for i in range(6):
    C[i, i] = 2
for i, j in ((0, 1), (1, 2), (2, 3), (3, 4), (2, 5)):
    C[i, j] = C[j, i] = -1
S = []
for i in range(6):                                                     # simple reflections on coordinates in simple roots (columns)
    m = np.eye(6, dtype=int)
    m[i] -= C[i]
    S.append(m)


def group(gens, cap=10**6):
    seen = {np.eye(6, dtype=int).tobytes(): np.eye(6, dtype=int)}
    new = list(seen.values())
    while new:
        out = []
        for g in new:
            for s in gens:
                h = g @ s
                k = h.tobytes()
                if k not in seen:
                    seen[k] = h
                    out.append(h)
        new = out
        assert len(seen) <= cap
    return np.array(list(seen.values()))


def study(W, want):
    """want = holomorphic angles.  First element of the Weyl group with that spectrum, its commutant, the determinants on the holomorphic space."""
    target = [round(2 * sum(np.cos(2 * np.pi * k * v) for v in want), 6) for k in range(1, 4)]
    w = next(g for g in W if all(abs(np.trace(np.linalg.matrix_power(g, k)) - target[k - 1]) < 1e-6 for k in range(1, 4)))
    com = W[(np.einsum("nij,jk->nik", W, w) == np.einsum("ij,njk->nik", w, W)).all((1, 2))]
    B, scalar = [], []                                                 # projectors on the holomorphic space: eigenvalues e(v)
    P = np.zeros((6, 6), complex)
    val, vec = np.linalg.eig(w.astype(float))
    inv = np.linalg.inv(vec)
    keep = [i for i in range(6) if any(abs(val[i] - np.exp(2j * np.pi * v)) < 1e-6 for v in want)]
    assert len(keep) == 3
    P, Q = vec[:, keep], inv[keep]
    for g in com:
        m = Q @ g @ P
        B.append(np.linalg.det(m))
        if np.abs(m - m[0, 0] * np.eye(3)).max() < 1e-6:
            scalar.append(round(float(np.angle(m[0, 0]) / 2 / np.pi) % 1, 3))
    ang = Counter(np.round(np.angle(B) / (2 * np.pi) % 1, 4) % 1)
    return len(com), dict(ang), sorted(scalar)


if __name__ == "__main__":
    W = group(S)
    print("Weyl group", len(W))
    for v in ((1 / 3, 1 / 3, 1 / 3), (1 / 6, 1 / 6, -1 / 3)):
        n, a, sc = study(W, v)
        print("twist", np.round(v, 3), "commutant", n, "phase of W under them (turns: number)", {float(k): m for k, m in sorted(a.items())}, "with -1 as well: add 1/2; alike on the three planes:", sc)
    print("elements of the commutant of the second twist that treat planes 1 and 2 alike: (planes 1 = 2, plane 3) in turns, phase of W, number")
    v = (1 / 6, 1 / 6, -1 / 3)
    tg = [round(2 * sum(np.cos(2 * np.pi * k * a) for a in v), 6) for k in range(1, 4)]
    w = next(g for g in W if all(abs(np.trace(np.linalg.matrix_power(g, k)) - tg[k - 1]) < 1e-6 for k in range(1, 4)))
    com = W[(np.einsum("nij,jk->nik", W, w) == np.einsum("ij,njk->nik", w, W)).all((1, 2))]
    val, vec = np.linalg.eig(w.astype(float))
    inv = np.linalg.inv(vec)
    a, b = np.flatnonzero(np.abs(val - np.exp(1j * np.pi / 3)) < 1e-6), np.flatnonzero(np.abs(val - np.exp(-2j * np.pi / 3)) < 1e-6)
    seen, allv = Counter(), Counter()
    ang = lambda z: round(float(np.angle(z) / 2 / np.pi) % 1, 3) % 1    # noqa: E731
    for g in com:
        A, B = inv[a] @ g @ vec[:, a], (inv[b] @ g @ vec[:, b])[0, 0]
        e = np.linalg.eigvals(A)
        allv[tuple(sorted(map(ang, e))), ang(B)] += 1
        if abs(e[0] - e[1]) < 1e-6:
            seen[ang(e[0]), ang(B), (2 * ang(e[0]) + ang(B)) % 1] += 1
    print(sorted(seen.items()))
    print("all", sorted(allv.items()))
