# ruff: noqa: E501, E741, E731, UP031, B007
"""D = F = 0 at small vevs for one R-symmetric set S of T1 or T2 (task t2-vacuum).

W restricted to one field outside S: every monomial S^(n-1) x allowed by the exact rules up to degree N (meet in the middle on the charges).
The coefficient of the cubic terms is a phase (exact modulus 1); those of higher degree are unknown: here one fixed choice, modulus 1 and phases from the
golden ratio, with no search over them.  The unknowns are the vevs of S; Newton (Gauss-Newton with minimal steps) on all D and F, then the rank of the
Jacobian, which says whether higher terms and other coefficients can be absorbed.
"""

import itertools
import json
import sys
import time
from collections import defaultdict
from functools import cache
from pathlib import Path

import numpy as np
from t2_vacuum import A2, Model, d4_grade, hnf, member
from t2_vacuum_point import algebra, alive

G1, G3 = d4_grade(1), d4_grade(3)


@cache
def reach(k1, k3):
    """Sums of k1 grade-one and k3 grade-three roots of D4."""
    if k1 < 0 or k3 < 0:
        return frozenset()
    if k1 == k3 == 0:
        return frozenset({(0, 0, 0, 0)})
    prev, g = (reach(k1 - 1, k3), G1) if k1 else (reach(k1, k3 - 1), G3)
    return frozenset(tuple(a + b for a, b in zip(p, r[3:], strict=True)) for p in prev for r in g)


def a2_ok(need, k):
    """Is need (3 sixths) a sum of exactly k of the three A2 roots?"""
    x, y, z = need
    if x + y + z or x % 6 or y % 6 or k < 0:
        return False
    # need = a(-1,1,0) + b(0,-1,1) + c(1,0,-1), a + b + c = k
    x, y = x // 6, y // 6
    # c - a = x, a - b = y
    t = k - x + y
    return t % 3 == 0 and t // 3 >= 0 and t // 3 + x >= 0 and t // 3 - y >= 0


def right(h, r):
    """Exact H and right-momentum rule for total h (sixths, 3) and r (sixths, 7)."""
    if any(x % 6 or x < 6 for x in h):
        return False
    k = [x // 6 - 1 for x in h]
    return a2_ok([-x for x in r[:3]], k[1]) and tuple(-x for x in r[3:]) in reach(k[0], k[2])


assert A2[0] == (-6, 6, 0, 0, 0, 0, 0)


def terms(m, S, xs, nmax):
    """{x: [sorted tuples of S fields]} with 2 to nmax fields."""
    S = sorted(S)
    v = np.array([m.v[i] for i in S], dtype=np.int64)
    rng = [int(z) for z in (np.arange(1, 33) * 7919) ** 3 % 1000003]
    code = v[:, :22] @ np.array(rng[:22], dtype=np.int64)
    halves = {n: list(itertools.combinations_with_replacement(range(len(S)), n)) for n in range(1, (nmax + 1) // 2 + 1)}
    tab = {n: defaultdict(list) for n in halves}
    for n, l in halves.items():
        c = code[np.array(l)].sum(1)
        for a, b in zip(c.tolist(), l, strict=True):
            tab[n][a].append(b)
    out = defaultdict(set)
    for n in range(2, nmax + 1):
        a, b = n // 2, n - n // 2
        for x in xs:
            q = np.array(m.v[x], dtype=np.int64)
            t = -int(q[:22] @ np.array(rng[:22], dtype=np.int64))
            for ca, la in tab[a].items():
                lb = tab[b].get(t - ca)
                if not lb:
                    continue
                for p in la:
                    for s in lb:
                        if p[-1] <= s[0]:
                            u = (*p, *s)
                            tot = q + v[list(u)].sum(0)
                            if not tot[:22].any() and right(tot[22:25].tolist(), tuple(tot[25:].tolist())):
                                out[x].add(tuple(S[i] for i in u))
    return {x: sorted(z, key=lambda y: (len(y), y)) for x, z in out.items()}


def sources(m, S):
    h = hnf([m.v[i] for i in S] + m.R)
    return [x for x in m.ne if member(h, [a - b for a, b in zip(m.W, m.v[x], strict=True)])], member(h, m.W)


class System:
    def __init__(self, m, S, nmax):
        self.m, self.S = m, sorted(alive(m, sorted(S)))
        self.xs, self.w = sources(m, self.S)
        self.tm = terms(m, self.S, self.xs, nmax)
        self.pos = {i: a for a, i in enumerate(self.S)}
        idx = list(m.ne)
        p = [idx.index(i) for i in self.S]
        _, mat, _ = algebra(m, idx)
        car = m.q[self.S] @ np.linalg.cholesky(m.gi)
        vv = np.linalg.svd(car, full_matrices=False)
        k = int((vv[1] > 1e-8).sum())
        gen = [np.diag(car @ vv[2][a]) for a in range(k)]
        self.k = k
        for e in mat.values():
            f = e[np.ix_(p, p)]
            if e[:, p].any():
                gen += [(f + f.T) / 2 ** 0.5, (f - f.T) * 1j / 2 ** 0.5]
        self.gen = np.array(gen)
        self.full = [e for e in mat.values() if e[:, p].any()]
        # flat lists of monomials with fixed phases
        n = 0
        self.mon = []
        for x in self.xs:
            l = []
            for u in self.tm.get(x, []):
                n += 1
                l.append((np.array([self.pos[i] for i in u]), np.exp(2j * np.pi * (n * 0.6180339887498949 % 1)) if len(u) > 2 else 1.0))
            self.mon.append(l)

    def f(self, z, jac=False):
        n = len(z)
        val = np.zeros(len(self.xs), complex)
        jf = np.zeros((len(self.xs), n), complex)
        for a, l in enumerate(self.mon):
            for u, c in l:
                val[a] += c * np.prod(z[u])
                if jac:
                    for b in range(len(u)):
                        jf[a, u[b]] += c * np.prod(np.delete(z[u], b))
        return val, jf

    def residual(self, z, jac=True):
        gz = self.gen @ z
        d = (z.conj() @ gz.T).real
        v, jf = self.f(z, jac)
        r = np.r_[d, v.real, v.imag]
        if not jac:
            return r, None
        jd = np.c_[2 * gz.real, 2 * gz.imag]  # d/dRe, d/dIm of z* G z
        j = np.r_[jd, np.c_[jf.real, -jf.imag], np.c_[jf.imag, jf.real]]
        return r, j


def newton(s, z, it=400, tol=1e-13, scale=None):
    for _ in range(it):
        r, j = s.residual(z)
        if np.abs(r).max() < tol:
            break
        w = 1 / np.maximum(np.linalg.norm(j, axis=1), 1e-30)
        dx = np.linalg.lstsq(j * w[:, None], -r * w, rcond=1e-12)[0]
        n = len(z)
        dz = dx[:n] + 1j * dx[n:]
        t = min(1.0, 0.3 * np.abs(z).max() / max(np.abs(dz).max(), 1e-300))
        z = z + t * dz
    return z, np.abs(s.residual(z, False)[0]).max()


if __name__ == "__main__":
    m = Model(sys.argv[1])
    S = json.loads(Path(sys.argv[2]).read_text())
    t0 = time.time()
    s = System(m, S, int(sys.argv[3]))
    print("S", len(S), "alive", len(s.S), "F sources", len(s.xs), "W in the lattice", s.w, "D generators", len(s.gen), round(time.time() - t0), "s")
    for x in s.xs:
        print(x, m.t[x], {n: sum(len(u) + 1 == n for u in s.tm.get(x, [])) for n in range(3, int(sys.argv[3]) + 2)}, [u for u in s.tm.get(x, [])][:2])
