"""Selection rules G, S, R, P of the Z3 x Z6 models as one abelian group (task z3xz6-yukawas).

Every chiral component gets a label: the charge in integer coordinates (rank 14), the sector
(mod 6, mod 3) and the class of (R, P_R) modulo the nine vectors (e_i, -a), a in S_i, of each plane.
A monomial that passes the rules has label sum = w, the class of (1,1,1; 0); the converse can
fail only in P (finite number of picture changes), N, NA and R_i >= 1. Lattice-allowed is therefore
the safe side for "this term is absent", rule-allowed for "this term can be present".
"""

import numpy as np
import sympy as sp
import z3xz6_check_spectrum as z
from sympy.matrices.normalforms import smith_normal_decomp


def smith(rows):
    """(d, v): v unimodular (columns) with span(rows) @ v = span of d_i e_i."""
    b = sp.Matrix(z.row_basis(rows).tolist())
    s, _, v = smith_normal_decomp(b, domain=sp.ZZ)
    d = [abs(int(s[i, i])) if i < min(s.shape) else 0 for i in range(s.shape[1])]
    return d, np.array(v.tolist(), dtype=object)


class Labels:
    """free: (n, 14) integers; tors: (n, k) integers modulo mods; wt: class of W."""

    def __init__(self, fields):
        q = np.array([x.charge for x in fields.f], dtype=np.int64)
        basis = z.row_basis(q)                              # lattice spanned by all the charges
        g = np.linalg.pinv(np.array(basis, float))
        c = q @ g
        self.free = np.round(c).astype(np.int64)
        assert np.abs(c - self.free).max() < 1e-6 and self.free.shape[1] == 14
        self.basis = basis
        rp = np.array([[*x.r, *x.pr] for x in fields.f], dtype=np.int64)     # units 1/3
        k = [[3 * (j == i) for j in range(3)] + (-a).tolist()
             for i, s in enumerate(fields.s) for a in s]
        d, v = smith(k)
        self.k_index = d
        w = np.array([3, 3, 3, 0, 0, 0, 0, 0, 0], dtype=object) @ v
        x = rp.astype(object) @ v
        cols, mods, wt = [], [], []
        for j, m in enumerate(d):
            if m != 1:
                cols.append(x[:, j] % m if m else x[:, j])
                mods.append(m)
                wt.append(w[j] % m if m else w[j])
        n = np.array([f.n for f in fields.f], dtype=object)
        self.tors = np.column_stack([n % [6, 3], *cols]).astype(np.int64)
        self.mods, self.wt = [6, 3, *mods], np.array([0, 0, *wt], dtype=np.int64)
        self.r = rp[:, :3]
        self.gram = np.array(basis, float) @ np.kron(np.eye(4), z.C) @ np.array(basis, float).T

    def total(self, idx):
        i = list(idx)
        t = self.tors[i].sum(0) - self.wt
        return self.free[i].sum(0), np.array([a % m if m else a for a, m in
                                              zip(t, self.mods, strict=True)])

    def ok(self, idx):
        """Lattice-allowed, with R_i >= 1."""
        a, b = self.total(idx)
        return not a.any() and not b.any() and (self.r[list(idx)].sum(0) >= 3).all()
