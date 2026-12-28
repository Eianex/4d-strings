# ruff: noqa: E501, E741
r"""The exact symmetry that turns the three copies: right Z3 turn of the three planes at the E6 point  (task relations-14, part 1)

1. Planes: unitary automorphisms of the E6 lattice (72 roots in C^3) that commute with the turn, by reflections of order 3: order 648, trivial on E6*/E6, so they act on the right movers alone, with any left lattice.  A common turn
   (field i -> R field i with its fermion) keeps the supercurrent, so it is a symmetry of the whole worldsheet theory: every order of perturbation theory.
2. With the points: SU(3)^3 elements that keep the span of the three currents, U_i -> U_i, points -> SU(3) matrix times det^(1/3), W -> det W.  The kernel on the planes is the group of the right translations.
3. Subgroups of the projective group (order 216) up to conjugation, with the way in which the three Q (always the three planes) split.
4. Mixed anomalies with every hidden and visible simple factor of a string.
Run: python relations14_group.py
"""
import itertools
import json
from collections import Counter

import numpy as np
from asym_planes2_tensors import C, generators

W3 = np.exp(2j * np.pi / 3)


def key(m):
    m = np.asarray(m)
    return tuple((np.round(np.r_[m.real.ravel(), m.imag.ravel()], 4) + 0.).tolist())


def pkey(m):
    """Key up to a phase."""
    z = m.ravel()
    z = z[np.flatnonzero(np.abs(z) > 1e-6)[0]]
    return key(m * abs(z) / z)


def close(gens, k=key, limit=60000):
    n = len(gens[0])
    seen, front = {k(np.eye(n)): np.eye(n, dtype=complex)}, [np.eye(n, dtype=complex)]
    while front:
        a = front.pop()
        for g in gens:
            b = a @ g
            q = k(b)
            if q not in seen:
                assert len(seen) < limit
                seen[q] = b
                front.append(b)
    return seen


def e6_roots():
    """72 roots of E6 in C^3: 9 + 9 + ... = sqrt(-3) times units on one axis (18) and (w^a, w^b, w^c) times signs (54); norm 3."""
    s = 1j * 3**.5
    r = [s * u * W3**k * np.eye(3)[i] for i in range(3) for u in (1, -1) for k in range(3)]
    r += [u * np.array([W3**a, W3**b, W3**c]) for a, b, c in itertools.product(range(3), repeat=3) for u in (1, -1)]
    return np.array(r)


def reflection(r):
    """x -> x - (1 - w) <r, x> r / |r|^2."""
    return np.eye(3) - (1 - W3) * np.outer(r, r.conj()) / np.vdot(r, r).real


def lattice_group():
    r = e6_roots()
    gram = 2 * np.real(r.conj() @ r.T) / 3
    assert len(r) == 72 and np.abs(gram - np.round(gram)).max() < 1e-9 and np.linalg.matrix_rank(gram, tol=1e-6) == 6
    G = close([reflection(v) for v in r[::5]])
    S = {key(v) for v in r}
    assert all(key(g @ v) in S for g in G.values() for v in r[:1]) and all(key(reflection(v) @ u) in S for v in r for u in r)
    # E6*/E6 = Z3: x -> x - (1 - w) <r, x> r/|r|^2 moves a vector of the dual by a multiple of r, so the class does not change; checked on the basis of the dual
    R6 = np.c_[r.real, r.imag] * (2 / 3)**.5
    f = R6 @ np.random.default_rng(1).normal(size=6)
    q, f = R6[f > 0], f[f > 0]
    b = q[~((np.abs(q @ q.T - 1) < .01) & (f[None] < f[:, None])).any(1)]    # simple roots
    D = np.linalg.inv(b).T                                             # dual basis
    assert b.shape == (6, 6) and round(np.linalg.det(b @ b.T)) == 3
    ok = True
    for v in r:
        m = reflection(v)
        m6 = np.block([[m.real, -m.imag], [m.imag, m.real]])
        z = (D @ m6.T - D) @ np.linalg.inv(b)
        ok &= np.abs(z - np.round(z)).max() < 1e-6
    return G, bool(ok)


def fields_group():
    """12 x 12: planes (R^-1) + the three kinds of points (SU(3) times det^(1/3))."""
    gens = []
    for g, R in generators().values():
        U = R.conj()                                                   # so that C^i U_i sigma sigma' sigma'' is kept
        d = np.linalg.det(U)
        c = np.exp(1j * np.angle(d) / 3)
        for cand in (U, U.conj(), np.linalg.inv(U), U.T.conj()):
            if np.abs(np.einsum("iabc,ij,ad,be,cf->jdef", C, cand, *g) - C).max() < 1e-9:
                U = cand
                break
        else:
            raise AssertionError
        d = np.linalg.det(U)
        c = np.exp(1j * np.angle(d) / 3)
        M = np.zeros((12, 12), complex)
        M[:3, :3] = U
        for k in range(3):
            M[3 * k + 3:3 * k + 6, 3 * k + 3:3 * k + 6] = c * g[k]
        gens.append(M)
    P = np.diag(np.r_[np.ones(3), W3 * np.ones(9)])                    # the number of points, always 0 mod 3 in a coupling
    return gens, P


def spectrum_type(m):
    e = np.linalg.eigvals(m)
    n = sum(abs(e[i] - e[j]) < 1e-6 for i, j in ((0, 1), (0, 2), (1, 2)))
    return {0: "three different", 1: "2 equal + 1", 3: "scalar"}[n]


def subgroups(G):
    """All subgroups of a small group given by its elements (projective keys), up to conjugation: frozensets of indices."""
    el = list(G.values())
    ix = {k: i for i, k in enumerate(G)}
    n = len(el)
    mul = np.array([[ix[pkey(a @ b)] for b in el] for a in el])
    inv = [int(np.flatnonzero(mul[i] == 0)[0]) for i in range(n)]
    e = ix[pkey(np.eye(3))]
    assert e == 0

    def gen(s):
        S = set(s) | {0}
        front = list(S)
        while front:
            a = front.pop()
            for b in list(s):
                for c in (int(mul[a, b]), int(mul[b, a])):
                    if c not in S:
                        S.add(c)
                        front.append(c)
        return frozenset(S)

    def canon(S):
        return min(tuple(sorted(int(mul[mul[g, s], inv[g]]) for s in S)) for g in range(n))
    level = {canon(frozenset({0}))}
    allc = set(level)
    while level:
        new = set()
        for S in level:
            done = set()
            for g in range(n):
                if g in S or g in done:
                    continue
                T = gen([*S, g])
                done |= T
                new.add(canon(T))
        level = new - allc
        allc |= new
    return el, sorted(allc, key=lambda s: (len(s), s))


def split(ms):
    """How C^3 splits under the matrices (each given up to a phase): commutant of the projective group."""
    A = np.vstack([np.kron(m, np.eye(3)) - np.kron(np.eye(3), m.T) for m in ms])
    dim = 9 - np.linalg.matrix_rank(A, tol=1e-6)
    return {9: "scalar", 5: "2 equal + 1", 3: "three different", 2: "doublet + 1", 1: "triplet"}[dim]


def anomaly(s):
    """b' = 2 h - sum over the triplets of copies of 2 T, for every simple factor: A_G(g) = (arg det g / 2) b'."""
    from asym_planes_lattice import algebra, states
    from asym_planes_anomaly import COXETER
    o = s
    r, k, T = states("A5^4D4", 1, [np.array(v) for v in o["x"]])
    out = []
    P = np.vstack([r[k == 1], T])
    for nm, S in algebra(r[k == 0]):
        a = S[0]
        out.append((nm, round(2 * COXETER[nm[0]](int(nm[1:])) - float(((P @ a)**2 / 2).sum()), 6)))
    return out


if __name__ == "__main__":
    L, ok = lattice_group()
    print("automorphisms of the E6 lattice that commute with the turn:", len(L), " trivial on E6*/E6:", ok, " determinants", Counter(str(complex(np.round(np.linalg.det(m), 3) + 0)) for m in L.values()))
    gens, P = fields_group()
    A = close([m[:3, :3] for m in gens])
    print("on the planes, from the field rules:", len(A), " same table of traces:", Counter(key(np.trace(m)) for m in A.values()) == Counter(key(np.trace(m)) for m in L.values()))
    full = close([*gens, P])
    ker = [m for m in full.values() if np.abs(m[:3, :3] - np.eye(3)).max() < 1e-6]
    print("on planes and points, with the point-number phase:", len(full), " kernel on the planes", len(ker), " its projective action on one point triplet", len({pkey(m[3:6, 3:6]) for m in ker}))
    print("elements by type on the planes:", Counter((spectrum_type(m), str(complex(np.round(np.linalg.det(m), 3) + 0))) for m in A.values()))
    H = close(list(A.values())[1:8] + [m[:3, :3] for m in gens], pkey)
    el, sub = subgroups(H)
    print("projective group", len(H), " subgroups up to conjugation", len(sub))
    tab = [(len(S), split([el[i] for i in S])) for S in sub]
    for t in ("scalar", "2 equal + 1", "three different", "doublet + 1", "triplet"):
        print("  ", t, [n for n, u in tab if u == t])
    from relations13_a17 import FILE
    print("anomaly numbers b' of a 17:", anomaly(json.loads(FILE.read_text())))
