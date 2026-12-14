"""Explicit lifts of lattice automorphisms to the twisted group algebra (lattice vertex algebra).

Author: astra (2026-12-11). Used by notes/niemeier-a8.md.

For an even lattice with integer Gram matrix G in a basis, the bilinear cocycle
eps(a, b) = (-1)^(a U b^T), U = strict upper triangle of G + diag(G)/2, satisfies
eps(a, b) eps(b, a) = (-1)^(a.b) and eps(a, a) = (-1)^(a.a/2). An automorphism with integer
matrix A (rows: a -> a A) lifts to e_a -> eta(a) e_(aA) with
eta(a + b) = eta(a) eta(b) eps(aA, bA) / eps(a, b). Writing eta = (-1)^q, q is a quadratic form
mod 2 with polar form Q = A U A^T - U (alternating mod 2). A lift is *standard* when eta = 1 on
the fixed sublattice (Lepowsky; Bakalov-Kac; van Ekeren-Moeller-Scheithauer, arXiv:1507.08142).

The k-th power of the lift multiplies e_a, a in the g^k-fixed sublattice, by
chi_k(a) = prod_(j<k) eta(a A^j), a character of that sublattice. A twisted sector of
sigma_h g-hat^k then has momenta in pi_k(Gamma) + k h + v_k, where chi_k = exp(2 pi i v_k . a).
"""

from __future__ import annotations

import numpy as np
import sympy as sp

from strings4d.leech import _int_row_reduce


def _mod2_solve(m: np.ndarray, rhs: np.ndarray) -> np.ndarray | None:
    """A solution x of m x = rhs over F2 (m: r x n), or None."""
    m = m.copy() % 2
    rhs = rhs.copy() % 2
    r, n = m.shape
    piv = []
    row = 0
    for col in range(n):
        hit = next((i for i in range(row, r) if m[i, col]), None)
        if hit is None:
            continue
        m[[row, hit]] = m[[hit, row]]
        rhs[[row, hit]] = rhs[[hit, row]]
        for i in range(r):
            if i != row and m[i, col]:
                m[i] ^= m[row]
                rhs[i] ^= rhs[row]
        piv.append(col)
        row += 1
        if row == r:
            break
    if any(rhs[row:]):
        return None
    x = np.zeros(n, dtype=np.int64)
    for i, col in enumerate(piv):
        x[col] = rhs[i]
    return x


def integer_kernel(m: sp.Matrix) -> sp.Matrix:
    """Rows spanning the saturated integer left kernel {x : x m = 0} of an integer matrix."""
    mm = np.array([[int(x) for x in row] for row in m.tolist()], dtype=object)
    _, u, r = _int_row_reduce(mm)
    return sp.Matrix(u[r:])


class StandardLift:
    """Standard lift of the automorphism with integer matrix `a` (a -> a A) of the even lattice
    with Gram `g` (both in one basis)."""

    def __init__(self, a: sp.Matrix, g: sp.Matrix):
        self.a = np.array([[int(x) for x in row] for row in a.tolist()], dtype=np.int64)
        self.gi = np.array([[int(x) for x in row] for row in g.tolist()], dtype=np.int64)
        n = self.gi.shape[0]
        self.n = n
        u = np.triu(self.gi, 1) + np.diag(np.diag(self.gi) // 2)
        q = (self.a @ u @ self.a.T - u) % 2
        assert np.all((q + q.T) % 2 == 0) and np.all(np.diag(q) % 2 == 0)
        self.x = np.triu(q, 1)
        fixed = integer_kernel(a - sp.eye(n))
        k = np.array([[int(x) for x in row] for row in fixed.tolist()], dtype=np.int64)
        target = np.array([int(r @ self.x @ r) % 2 for r in k], dtype=np.int64)
        lin = _mod2_solve(k, target)
        assert lin is not None
        self.l = lin
        self.fixed = fixed

    def q(self, v) -> int:
        """eta(v) = (-1)^q(v) for integer coordinate vector v."""
        v = np.asarray(v, dtype=np.int64)
        return int(v @ self.x @ v + self.l @ v) % 2

    def check_cocycle(self, vs) -> bool:
        u = np.triu(self.gi, 1) + np.diag(np.diag(self.gi) // 2)
        for a in vs:
            for b in vs:
                a_, b_ = np.asarray(a), np.asarray(b)
                lhs = (self.q(a_ + b_) - self.q(a_) - self.q(b_)) % 2
                rhs = int((a_ @ self.a) @ u @ (b_ @ self.a) - a_ @ u @ b_) % 2
                if lhs != rhs:
                    return False
        return True

    def power_sign(self, v, k: int) -> int:
        """chi_k(v) as 0/1 (exponent of -1) for v fixed by A^k."""
        v = np.asarray(v, dtype=np.int64)
        s = 0
        w = v.copy()
        for _ in range(k):
            s += self.q(w)
            w = w @ self.a
        assert np.array_equal(w, v)
        return s % 2

    def power_character(self, k: int) -> tuple[sp.Matrix, list[int]]:
        """(basis rows of the A^k-fixed sublattice, chi_k on that basis as 0/1)."""
        ak = sp.Matrix(self.a.tolist()) ** k
        fk = integer_kernel(ak - sp.eye(self.n))
        return fk, [self.power_sign([int(x) for x in row], k) for row in fk.tolist()]
