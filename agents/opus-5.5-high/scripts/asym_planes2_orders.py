# ruff: noqa: E501, E741
r"""Which monomials are different from zero when every vev sits in single copies: exact right-moving rule  (task asym-planes-2, part 6)

A point of class g and copy a has right momentum = weight a of the g-th SU(3).  dX^i = sum over a of the exponentials with weights (a, a + i, a + 2 i).  A term of W with F fields carries F - 3 of them.
Term allowed  <=>  sum of the left charges = 0,  sum of the plane indices + (number of points / 3 - 1) (1, 1, 1) = sum of the indices i of the currents,  sum of the weights of the points = sum of the weights of the currents.
That is an integer program: the least number of vevs is found by minimising it.  "Allowed" = no symmetry of the free right movers forbids it; the value of the correlator is known for 3 and 4 fields only.
Check: the programme reproduces the zeros of eps, of C and of the unique 6-field tensor.
"""
import itertools

import numpy as np
from asym_planes2_tensors import EPS, C
from scipy.optimize import Bounds, LinearConstraint, milp


class Orders:
    """on: list of (left charge, class, copy); class -1 = plane."""

    def __init__(self, on, top=8):
        self.on, self.top, self.memo = on, top, {}
        q = np.array([v[0] for v in on]) if len(on) else np.zeros((0, 1))
        self.dim = q.shape[1]
        _, sv, vt = np.linalg.svd(q, full_matrices=False)
        self.B = vt[sv > 1e-6]
        n = len(on)
        A = np.zeros((len(self.B) + 9 + 3, n + 9 + 3))                 # columns: vevs, currents (i, a), free t_g
        A[:len(self.B), :n] = (q @ self.B.T).T
        o = len(self.B)
        for j, (_, g, a) in enumerate(on):
            if g < 0:
                A[o + 9 + a, j] = 1
            else:
                A[o + 3 * g + a, j] = 1
                A[o + 9:o + 12, j] = 1 / 3
        for i, a in itertools.product(range(3), repeat=2):
            for g in range(3):
                A[o + 3 * g + (a + g * i) % 3, n + 3 * i + a] -= 1
            A[o + 9 + i, n + 3 * i + a] -= 1
        for g in range(3):
            A[o + 3 * g:o + 3 * g + 3, n + 9 + g] = -1
        self.A, self.n, self.o = A, n, o

    def __call__(self, ext):
        """Least number of vevs for the external fields [(left charge, class, copy)], None if more than `top`."""
        p = sum(v[0] for v in ext)
        key = (tuple(np.round(p, 4) + 0.), tuple(sorted(v[1:] for v in ext)))
        if key in self.memo:
            return self.memo[key]
        self.memo[key] = None
        if np.abs(p - (p @ self.B.T) @ self.B).max() > 1e-6:
            return None
        b = np.zeros(self.A.shape[0])
        b[:self.o] = p @ self.B.T
        for _, g, a in ext:
            if g < 0:
                b[self.o + 9 + a] += 1
            else:
                b[self.o + 3 * g + a] += 1
                b[self.o + 9:self.o + 12] += 1 / 3
        b[self.o + 9:self.o + 12] -= 1
        n = self.n
        c = np.r_[np.ones(n), np.zeros(12)]
        hi = np.r_[np.full(n, self.top), np.full(9, self.top + len(ext)), np.full(3, 2. * self.top + 6)]
        lo = np.r_[np.zeros(n + 9), np.full(3, -2. * self.top - 6)]
        r = milp(c, constraints=[LinearConstraint(self.A, -b - 1e-6, -b + 1e-6), LinearConstraint(c[None], 0, self.top)], integrality=np.ones(n + 12), bounds=Bounds(lo, hi), options={"time_limit": 20})
        if r.status == 0:
            self.memo[key] = int(round(r.fun))
        elif r.status == 1:
            self.memo[key] = -1                                        # not decided in time
        return self.memo[key]


def six():
    """Zeros of the unique UUUTTT tensor: S(U) p(T) - p(U) S(T), S = sum of cubes, p = product."""
    K = np.zeros((3,) * 6)
    for u in itertools.product(range(3), repeat=3):
        for t in itertools.product(range(3), repeat=3):
            su, st = len(set(u)) == 1, len(set(t)) == 1
            pu, pt = len(set(u)) == 3, len(set(t)) == 3
            K[u + t] = su * pt - pu * st
    return K


def check():
    z = np.zeros(1)
    o = Orders([(z, 0, 0)], 0)
    def f(cl, F):
        return all((o([(z, g, int(a)) for g, a in zip(cl, ix, strict=True)]) == 0) == (abs(F[ix]) > .1) for ix in itertools.product(range(3), repeat=len(cl)))
    return {"UUU": f((-1, -1, -1), EPS), "TTT": f((1, 1, 1), EPS), "TTT different": f((0, 1, 2), np.zeros((3, 3, 3))), "UTTT": f((-1, 0, 1, 2), C), "UUUTTT": f((-1, -1, -1, 0, 0, 0), six())}


if __name__ == "__main__":
    print(check())
