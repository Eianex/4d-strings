# ruff: noqa: E501, E731, E741, N803, N806
"""build-threeplanes: one generator with three different angles, and a half turn that parts the twin planes (report build-threeplanes.md)

box0          : every shift of order six of one E6 or E8 block: net Q, u, d, L, e of box 0 for the turns (7,1,2)/6 and (7,2,3)/6, by k = 6 V.x
centre        : elements of the Weyl group of the right E6 that commute with the turn, with their angles
"""
import collections
import itertools
import sys

import numpy as np

C = collections.Counter


def places(r, v):
    """(a, b, x, c) with colour and weak force kept by v and the joining root x lost, one of each kind (k, centre)"""
    from nosusy_z3_class import algebra
    whole = lambda z: np.abs(z - np.round(z)) < 1e-4
    G = algebra(r[whole(r @ v)])
    lost = r[~whole(r @ v)]
    for (_, r1), (_, r2) in itertools.permutations([(g[0], g[1]) for g in G], 2):
        pr = next(((p, q) for p in r1[:1] for q in r1 if abs(p @ q + 1) < 1e-6), None)
        if pr is None:
            continue
        a, b = pr
        for c in r2[:1]:
            for x in lost[(np.abs(lost @ a) < 1e-6) & (np.abs(lost @ b + 1) < 1e-6) & (np.abs(lost @ c + 1) < 1e-6)]:
                yield round(float(6 * x @ v)) % 6, np.array([a, b, x, c])


def box0():
    import build_noexo as N
    from build_nolock import KIND
    turns = {"(7,1,-2)/6": np.array([7, 1, -2]) / 6, "(7,2,-3)/6": np.array([7, 2, -3]) / 6}
    spin = np.array([s for s in itertools.product((.5, -.5), repeat=3) if (np.array(s) < 0).sum() % 2 == 1] )
    other = -spin
    for ty in ("E6", "E8"):
        r, lab = N.E.comp(ty)[0], N.E.comp(ty)[4]
        for nm, t in turns.items():
            # the gaugino phase must not be zero (sign); hand: odd number of minus signs or its mirror
            sp = spin if abs((spin @ t) % 1 - .5).min() < 1e-6 else other
            f = C(np.round(6 * (sp @ t)).astype(int) % 6)
            out = collections.defaultdict(C)
            for z in lab:
                v = z[1]
                ph = np.round(6 * (r @ v), 6)
                if np.abs(ph - np.round(ph)).max() > 1e-4:
                    continue
                m = np.array([f[int(q)] for q in (-np.round(ph).astype(int)) % 6])
                for k, S in places(r, v):
                    l = np.round(r @ S.T).astype(int)
                    n = tuple(int(m[(l == w).all(1)].sum() - m[(l == -w).all(1)].sum()) for w in KIND.values())
                    g = int(np.sign(next((q for q in n if q), 1)))
                    out[min(k, 6 - k)][tuple(g * q for q in n)] += 1
            print(ty, nm, "phases of left-handed fermions in box 0 (sixths)", dict(f))
            for k, c in sorted(out.items()):
                eq = {a: n for a, n in c.items() if len(set(a)) == 1}
                print("    k", k, "contents (Q,u,d,L,e)", len(c), "| Q+u+e = 0 in all", all(a[0] + a[1] + a[4] == 0 for a in c), "| Q+u = 0 in all", all(a[0] + a[1] == 0 for a in c), "| all five equal", eq, "| Q = u = e", sorted({a[0] for a in c if a[0] == a[1] == a[4]}))


def centre():
    import build_ten as T10
    _, _, _, _, r6 = T10.lat()
    S = T10.simple(r6, np.random.default_rng(3).normal(size=6))
    refl = [np.eye(6) - np.outer(s, s) for s in S]
    ang = lambda M: tuple(sorted(round(abs(float(np.angle(z))) / 2 / np.pi * 6, 2) for z in np.linalg.eigvals(M))[::2])
    rng, h = np.random.default_rng(1), None
    while h is None:
        M = np.eye(6)
        for j in rng.integers(0, 6, 12):
            M = M @ refl[j]
        if ang(M) == (1., 1., 2.):
            h = M
    # the group acts on the 72 roots: breadth first over W(E6) as permutations
    at = {tuple(np.round(x, 3) + 0.): i for i, x in enumerate(r6)}
    perm = lambda M: np.array([at[tuple(np.round(x, 3) + 0.)] for x in r6 @ M.T])
    gens = [perm(R).astype(np.uint8) for R in refl]
    ph = perm(h)
    seen, front = {bytes(np.arange(72, dtype=np.uint8))}, [np.arange(72, dtype=np.uint8)]
    while front:
        new = []
        for q in front:
            for g in gens:
                z = g[q]
                b = z.tobytes()
                if b not in seen:
                    seen.add(b)
                    new.append(z)
        front = new
    print("order of the group", len(seen))
    pin = np.linalg.pinv(r6)
    out = []
    for b in seen:
        q = np.frombuffer(b, np.uint8).astype(int)
        if (q[ph] == ph[q]).all():
            out.append((pin @ r6[q]).T)
    w, U = np.linalg.eig(h)
    print("commute with the turn:", len(out))
    c = C()
    for M in out:
        a = []
        for z in (1, 2):                                                     # angles on the two eigenspaces of h: 1/6 (two planes), 2/6 (one plane)
            P = U[:, np.abs(w - np.exp(2j * np.pi * z / 6)) < 1e-6]
            e = np.linalg.eigvals(np.linalg.pinv(P) @ M @ P)
            a.append(tuple(sorted(round(float(np.angle(y)) / 2 / np.pi * 6, 2) % 6 for y in e)))
        c[tuple(a)] += 1
    for a, n in sorted(c.items()):
        print("   ", n, "turn of planes 1, 2 (sixths)", a[0], "plane 3", a[1])


if __name__ == "__main__":
    {"box0": box0, "centre": centre}[sys.argv[1]](*sys.argv[2:])
