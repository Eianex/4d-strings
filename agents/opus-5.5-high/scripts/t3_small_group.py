# ruff: noqa: E501, E741
"""Finite gauge elements that a D-flat point of T3 keeps (task t3-small).

At a point with D = 0 the stabiliser of the complexified group is the complexification of the one of the compact group.  When every generator is broken it is finite.  An element g of it with
g z = z acts on the conditions: F(z) = F(g z) = g^-T F(z), so the components of F that g moves are zero to every order, for every coefficient.  If g is not in the maximal torus the charges do not see it.
find: Gauss-Newton on the compact group for |g z - z|^2 from fixed starting elements; returns the distinct elements as matrices on the neutral fields.
"""

import numpy as np
from scipy.linalg import expm


class Compact:
    def __init__(self, base):
        g = base.gen
        n = sum(1 for x in g if not np.abs(x - np.diag(np.diag(x))).max() > 1e-12)
        diag, roots = g[:n], g[n:]
        half = len(roots) // 2
        self.gen = [x.astype(complex) for x in diag]
        for a, b in zip(roots[:half], roots[half:], strict=True):
            assert np.abs(a.T - b).max() < 1e-9
            self.gen += [(a + b) / 2, (a - b) / 2j]
        self.gen = np.array(self.gen)

    def element(self, x):
        return expm(1j * np.tensordot(x, self.gen, 1))

    def find(self, z, starts=40, seed=0, tol=1e-10):
        """z on all neutral fields, |z| = 1.  Elements of the stabiliser reached from the starts."""
        rng, out = np.random.default_rng(seed), [np.eye(len(z), dtype=complex)]
        hits = 0
        for _ in range(starts):
            g = self.element(rng.normal(size=len(self.gen)) * 2.5)
            y = g @ z
            for _ in range(200):
                r = y - z
                if np.linalg.norm(r) < tol:
                    break
                j = 1j * np.einsum("aij,j->ia", self.gen, y)
                a = np.r_[j.real, j.imag]
                h = a.T @ a + 1e-3 * min(1, np.linalg.norm(r)) * np.eye(len(self.gen))
                x = np.linalg.solve(h, -a.T @ np.r_[r.real, r.imag])
                x *= min(1, 1.0 / max(np.abs(x).max(), 1e-12))
                e = self.element(x)
                g, y = e @ g, e @ y
            if np.linalg.norm(y - z) < tol:
                hits += 1
                if all(np.abs(g - q).max() > 1e-6 for q in out):
                    out.append(g)
        return out, hits
