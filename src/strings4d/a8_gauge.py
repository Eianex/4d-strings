"""Untwisted gauge algebra of N(A8^3) heterotic models with a lift sigma_h g-hat.

Author: astra (2026-12-11). Note: notes/niemeier-a8.md.

The roots of L = N ∩ F^perp are e_i - e_j inside blocks of coordinates on which the spacetime
plane F is constant. g permutes these blocks; a block orbit B0 -> ... -> B(m-1) -> B0 has a return
permutation tau on B0. The invariant subalgebra of the lifted automorphism on the sum of the gl(B)
is the fixed algebra of a monomial matrix M = tau D on gl(B0): the sum of gl(n_mu) over the
eigenvalues mu of M, embedded diagonally in m copies (affine level m). The cycle phases of M are
fixed (up to a common factor) by the intrinsic orbit phases of g-hat' on the root states:
g-hat'^l e_a = chi_l(a) exp(2 pi i l h.a) e_a for an orbit of length l.
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd

import numpy as np
import sympy as sp


def _lcm(a: int, b: int) -> int:
    return a * b // gcd(a, b)


def _frac(x) -> Fraction:
    x = sp.Rational(x)
    return Fraction(int(x.p), int(x.q))


def root_vector(m, i: int, j: int) -> np.ndarray:
    """e_i - e_j (R^27 indices in one block) in the Gamma basis of the glued model m."""
    from strings4d.niemeier_a8_model import ORTHO
    v = sp.zeros(1, 27)
    v[i], v[j] = 1, -1
    x = v * ORTHO.T * (ORTHO * ORTHO.T).inv()
    c = sp.Matrix([list(x) + [0] * 6]) * m.form * m.coords.T * m.gram.inv()
    assert all(t.is_integer for t in c)
    return np.array([int(t) for t in c], dtype=np.int64)


def gauge_algebra(m, perm, lift, h=None, blockdata=None):
    """([(n, level, mu)] for the simple factors su(n), n >= 2, total dimension of the invariant
    root-plus-Cartan algebra of the gl blocks, number of invariant root orbits).
    perm: R^27 coordinate permutation of g (i -> perm[i]); lift: StandardLift of
    m.action_in_basis(1); h: shift (row of Gamma coefficients) or None. If blockdata is a list,
    (block orbit, return cycles, cycle phases p_C relative to the first cycle) is appended to it."""
    from strings4d.niemeier_a8_model import to_orthonormal
    u, w = to_orthonormal(m.ku), to_orthonormal(m.kw)
    blocks = defaultdict(list)
    for i in range(27):
        blocks[(i // 9, u[i], w[i])].append(i)
    blocks = [tuple(b) for b in blocks.values()]
    bof = {i: b for b in blocks for i in b}
    a = np.array([[int(x) for x in row] for row in m.action_in_basis(1).tolist()], dtype=np.int64)
    hg = None if h is None else h * m.gram

    def phase(i, j):
        r = root_vector(m, i, j)
        orb = 1
        x = r @ a
        while not np.array_equal(x, r):
            x = x @ a
            orb += 1
        ph = Fraction(lift.power_sign(r, orb), 2)
        if hg is not None:
            ph += orb * _frac((hg * sp.Matrix(r.tolist()))[0])
        return ph % 1

    factors, dim, inv_orbits = [], 0, 0
    done = set()
    for b in blocks:
        if b in done:
            continue
        orbit = [b]
        while bof[perm[orbit[-1][0]]] != b:
            orbit.append(bof[perm[orbit[-1][0]]])
        done.update(orbit)
        mlen = len(orbit)

        def tau(i, mlen=mlen):
            for _ in range(mlen):
                i = perm[i]
            return i
        cycles, seen = [], set()
        for i in b:
            if i in seen:
                continue
            c = [i]
            while tau(c[-1]) != i:
                c.append(tau(c[-1]))
            seen.update(c)
            cycles.append(c)
        lens = [len(c) for c in cycles]
        # constraints between cycles
        cons = {}
        for x, y in itertools.combinations(range(len(cycles)), 2):
            cons[x, y] = phase(cycles[x][0], cycles[y][0])
        for c in cycles:
            for k in range(1, len(c)):
                assert phase(c[0], c[k]) == 0
        cand = [[Fraction(0)]]
        for y in range(1, len(cycles)):
            q = _lcm(lens[0], lens[y]) // lens[y]
            phi = cons[0, y]
            cand.append([((-phi) + t) / q % 1 for t in range(q)])
        sols = []
        for ps in itertools.product(*cand):
            if all((_lcm(lens[x], lens[y]) // lens[x] * ps[x]
                    - _lcm(lens[x], lens[y]) // lens[y] * ps[y] - cons[x, y]) % 1 == 0
                   for x, y in cons):
                sols.append(ps)
        assert sols
        spectra = set()
        for ps in sols:
            mu = Counter()
            for p, c in zip(ps, lens, strict=True):
                for t in range(c):
                    mu[(p + t) / c % 1] += 1
            spectra.add(tuple(sorted(Counter(mu.values()).items())))
        assert len(spectra) == 1, spectra
        ps = sols[0]
        if blockdata is not None:
            blockdata.append((orbit, cycles, ps))
        mu = Counter()
        for p, c in zip(ps, lens, strict=True):
            for t in range(c):
                mu[(p + t) / c % 1] += 1
        for val, n in mu.items():
            dim += n * n
            if n > 1:
                factors.append((n, mlen, val))
        # invariant root orbits inside this block orbit (for the dimension cross-check)
        rseen = set()
        for i, j in itertools.permutations(b, 2):
            if (i, j) in rseen:
                continue
            x, y, ln = i, j, 0
            while True:
                rseen.add((x, y))
                x, y, ln = tau(x), tau(y), ln + 1
                if (x, y) == (i, j):
                    break
            inv_orbits += phase(i, j) == 0
    return sorted(factors, key=lambda f: (-f[0], f[1])), dim, inv_orbits
