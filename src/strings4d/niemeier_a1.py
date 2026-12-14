"""The 6A + Z6-II heterotic construction with the Niemeier lattice N(A1^24) instead of Leech.

Author: opus-5.5-high (2026-12-07). Note: notes/niemeier-a1-z6ii.md.

N(A1^24) = A1^24 glued by the binary Golay code. M24 permutes its 24 A1 components, so the 6A
permutation acts on it exactly as on Leech, with the same cycle shape 1^2 2^2 3^2 6^2. Unlike
Leech it has roots (the vectors 4 e_i, norm 2, in the scaled coordinates x.x/8). In the
asymmetric orbifold, a d-cycle of A1 components whose direction e_c = sum_{i in c} e_i is
orthogonal to the spacetime plane F gives an untwisted gauge algebra A1 at level d (the
diagonal A1 of d copies of A1 at level 1).
"""

from __future__ import annotations

from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d.leech import ELEMENT_6A, _int_row_reduce, golay_basis, short_vectors
from strings4d.leech_plane import GluedModel, _primitive, fixed_lattice_of


@cache
def niemeier_a1_basis() -> np.ndarray:
    """24 x 24 basis of N(A1^24) in scaled coordinates: 2 * (Golay code) + 4 Z^24."""
    gens = [2 * np.array(row, dtype=np.int64) for row in golay_basis()]
    for i in range(24):
        e = np.zeros(24, dtype=np.int64)
        e[i] = 4
        gens.append(e)
    h, _, r = _int_row_reduce(np.array(gens))
    assert r == 24
    return np.array(h[:24], dtype=object)


def cycles(perm=ELEMENT_6A) -> list[list[int]]:
    seen: set = set()
    out = []
    for i in range(24):
        if i in seen:
            continue
        c, j = [i], perm[i]
        while j != i:
            c.append(j)
            j = perm[j]
        seen |= set(c)
        out.append(c)
    return out


def surviving_cycles(u, w) -> tuple[int, ...]:
    """Lengths of the cycles whose direction e_c is orthogonal to F = span(u, w) (u, w in the
    coordinates of the fixed lattice): the untwisted gauge algebra is the sum of A1 at level d over
    these d-cycles."""
    b8, _ = fixed_lattice_of(niemeier_a1_basis())
    vecs = [sp.Matrix([u]) * sp.Matrix(b8.tolist()), sp.Matrix([w]) * sp.Matrix(b8.tolist())]
    return tuple(sorted(len(c) for c in cycles()
                        if all(sum(x[k] for k in c) == 0 for x in vecs)))


def a2_2_planes() -> dict[tuple[int, ...], list]:
    """Primitive planes F in N^g with N ∩ F = A2(2) (norm-4 pairs with |u.w| = 2), grouped by the
    surviving cycle lengths."""
    _, g8 = fixed_lattice_of(niemeier_a1_basis())
    gq = [[Fraction(int(x)) for x in row] for row in g8.tolist()]
    vs = [tuple(v) for v in short_vectors(gq, 4.5)]
    vs = [v for v in vs if any(v) and (sp.Matrix([v]) * g8 * sp.Matrix(v))[0] == 4]
    out: dict = {}
    for i, u in enumerate(vs):
        for w in vs[i + 1:]:
            if abs((sp.Matrix([u]) * g8 * sp.Matrix(w))[0]) == 2 and _primitive(u, w):
                out.setdefault(surviving_cycles(u, w), []).append((u, w))
    return out


def model(u, w) -> GluedModel:
    return GluedModel(u, w, basis=niemeier_a1_basis())


def roots_of_left_lattice(m: GluedModel) -> list[tuple]:
    """Norm-2 vectors of L = N ∩ F^perp (24 left coordinates), from the roots ±4 e_i of N."""
    out = []
    for i in range(24):
        for s in (4, -4):
            x = [0] * 24
            x[i] = s
            if (m.ku * sp.Matrix(x))[0] == 0 and (m.kw * sp.Matrix(x))[0] == 0:
                out.append(tuple(x))
    return out


# ------------------------------------------------------- symmetries permuting shift cosets

def left_symmetries_fixing_plane(m: GluedModel) -> list[sp.Matrix]:
    """Automorphisms of N(A1^24) that commute with 6A and fix the spacetime plane F pointwise,
    as 24 x 24 signed permutation matrices (x -> x M on row vectors). Such a symmetry acts
    trivially on disc(L) = disc(K) (L = N ∩ F^perp, K = N ∩ F), so it extends by the identity on
    the right lattice to a symmetry of Gamma commuting with g. Candidates: permutations
    commuting with 6A (cycles to cycles of equal length, with rotation offsets) preserving the
    Golay code, times sign changes constant on the 6A cycles (Weyl group of A1^24)."""
    import itertools

    from strings4d.leech import ELEMENT_6A

    rows = [[int(x) for x in row] for row in golay_basis()]
    code = {0}
    for r in rows:
        b = int("".join(map(str, r)), 2)
        code |= {c ^ b for c in code}
    cyc = cycles()
    bylen: dict = {}
    for c in cyc:
        bylen.setdefault(len(c), []).append(c)
    opts = []
    for d, cs in sorted(bylen.items()):
        o = []
        for tgt in (cs, cs[::-1]):
            for offs in itertools.product(range(d), repeat=len(cs)):
                o.append(list(zip(cs, tgt, offs, strict=True)))
        opts.append(o)
    perms = []
    for choice in itertools.product(*opts):
        p = [0] * 24
        for blk in choice:
            for src, tgt, off in blk:
                for i, x in enumerate(src):
                    p[x] = tgt[(i + off) % len(src)]
        if all(int("".join(str(r[q]) for q in _inverse(p)), 2) in code for r in rows):
            assert all(p[ELEMENT_6A[i]] == ELEMENT_6A[p[i]] for i in range(24))
            perms.append(p)
    cidx = {i: k for k, c in enumerate(cyc) for i in c}
    ku, kw = [int(x) for x in m.ku], [int(x) for x in m.kw]
    out = []
    for p in perms:
        for signs in itertools.product((1, -1), repeat=len(cyc)):
            s = [signs[cidx[i]] for i in range(24)]
            mat = sp.zeros(24)
            for i in range(24):
                mat[i, p[i]] = s[i]
            if list(sp.Matrix([ku]) * mat) == ku and list(sp.Matrix([kw]) * mat) == kw:
                out.append(mat)
    return out


def _inverse(p: list[int]) -> list[int]:
    q = [0] * len(p)
    for i, j in enumerate(p):
        q[j] = i
    return q


def chiral_coset_orbits(m: GluedModel) -> list[list[tuple]]:
    """Orbits of the chiral shift cosets (g sector not ± paired) under
    left_symmetries_fixing_plane and h -> -h (the symmetry -1 of Gamma). Isomorphic models."""
    from collections import Counter

    from strings4d.z6ii_chirality import g_sector_charges, invariant_basis, shift_cosets

    b1, _ = invariant_basis(m, 1)
    chiral = {}
    for k, a in shift_cosets(m).items():
        ch = Counter(tuple(q) for q in g_sector_charges(m, a))
        if ch != Counter({tuple(-x for x in q): n for q, n in ch.items()}):
            chiral[k] = a
    gens = [sp.diag(s, sp.eye(6)) for s in left_symmetries_fixing_plane(m)] + [-sp.eye(30)]

    def key(h):
        return tuple(x % 1 for x in h * m.form * b1.T)

    orbits, seen = [], set()
    for k in chiral:
        if k in seen:
            continue
        orb, todo = {k}, [k]
        while todo:
            h = sp.Matrix([chiral[todo.pop()]]) * b1 / 6
            for gmat in gens:
                k2 = key(h * gmat)
                assert k2 in chiral
                if k2 not in orb:
                    orb.add(k2)
                    todo.append(k2)
        seen |= orb
        orbits.append(sorted(chiral[x] for x in orb))
    return orbits
