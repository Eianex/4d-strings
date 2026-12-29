# ruff: noqa: E501, E741
"""Which terms of W are allowed in M32, term by term (task m32-vacuum).

Rule for a term of n fields: the left momenta add to zero, the H momenta add to 1 + (n_1, n_2, n_3) with n_a >= 0 picture changes in
plane a, and minus the sum of the right momenta is a sum of n_1 + n_2 roots of height 1 mod 6 and n_3 roots of height -2 mod 6.
Necessary rule: for n > 4 the coefficient is not computed.
"""

import itertools
import pickle
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import m30_engine as eng
import numpy as np
from m32_engine import build, coordinates, match, stored_parities

ROOTS = eng.short(eng.S6, np.zeros(6), 2 + 1e-7)
ROOTS = ROOTS[np.abs((ROOTS**2).sum(1) - 2) < 1e-6]
HT = np.round(ROOTS @ eng.RHO).astype(int)
INV = np.linalg.inv(eng.S6)
T3, B3 = (1, 0), (-1, 0)
SPECIES = {
    "Q": (("3", 2, 1), T3, 1), "Qd": (("3", 2, 1), T3, -1), "u": (("3b", 1, -4), B3, 0), "d": (("3b", 1, 2), B3, 0), "e": (("1", 1, 6), (0, 0), 0),
    "L": (("1", 2, -3), (0, 0), -1), "Hd": (("1", 2, -3), (0, 0), 1), "Hu": (("1", 2, 3), (0, 0), -1), "Hu+": (("1", 2, 3), (0, 0), 1),
    "~Q": (("3b", 2, -1), B3, -1), "~u": (("3", 1, 4), T3, 0), "~d": (("3", 1, -2), T3, 0), "~e": (("1", 1, -6), (0, 0), 0), "N": (("1", 1, 0), (0, 0), 0)}


def key(x):
    return tuple(np.round(np.asarray(x) * 36).astype(int).tolist())


@lru_cache(None)
def reach(n12, n3):
    """Sums (keys) of n12 roots of height 1 mod 6 and n3 roots of height -2 mod 6."""
    a, b = ROOTS[(HT - 1) % 6 == 0], ROOTS[(HT + 2) % 6 == 0]
    if n12 + n3 == 0:
        return {key(np.zeros(6)): np.zeros(6)}
    prev, add = (reach(n12 - 1, n3), a) if n12 else (reach(n12, n3 - 1), b)
    out = {}
    for x in prev.values():
        for r in add:
            out[key(x + r)] = x + r
    return out


class Terms:
    """Monomials of the fields `on` up to degree top, by their left momentum."""

    def __init__(self, s, on, top):
        self.s, self.on, self.top = s, list(on), top
        P, q, H = s.P[self.on], s.q[self.on], s.H[self.on]
        self.by = [defaultdict(list) for _ in range(top + 1)]
        self.by[0][key(np.zeros(33))].append(())
        for n in range(1, top + 1):
            C = np.array(list(itertools.combinations_with_replacement(range(len(self.on)), n)))
            K = np.round(P[C].sum(1) * 36).astype(int)
            for c, k in zip(C.tolist(), K.tolist(), strict=True):
                self.by[n][tuple(k)].append(tuple(c))
        self.P, self.q, self.H = P, q, H

    def ok(self, q, H):
        n = H - 1
        m = np.round(n).astype(int)
        return bool((m >= 0).all()) and np.abs(n - m).max() < 1e-6 and key(-q) in reach(int(m[0] + m[1]), int(m[2]))

    def coupled(self, F, lo=0):
        """{degree: [monomials of on (field numbers)]} allowed with the extra fields F."""
        F = list(F)
        k = key(-self.s.P[F].sum(0))
        q0, h0 = self.s.q[F].sum(0), self.s.H[F].sum(0)
        out = {}
        for n in range(max(lo, 3 - len(F)), self.top + 1):
            t = [tuple(self.on[i] for i in c) for c in self.by[n].get(k, []) if self.ok(q0 + self.q[list(c)].sum(0), h0 + self.H[list(c)].sum(0))]
            if t:
                out[n] = t
        return out

    def table(self, A, B):
        """Least degree for every pair (-1: none up to top)."""
        return np.array([[min(self.coupled((a, b)), default=-1) for b in B] for a in A]).reshape(len(A), len(B))


def load(path="/tmp/m32-vacuum/s.pkl"):
    """(string, [odd fields of the two kinds of parity], perm from the stored numbering)."""
    if Path(path).exists():
        return pickle.loads(Path(path).read_bytes())
    s = build()
    M, X = coordinates(s, s.r)
    perm, _ = match(s, M)
    odd = []
    for z, *_ in stored_parities():
        o = np.zeros(len(perm), bool)
        o[perm] = (X @ np.array(z) % 2).astype(bool)
        odd.append(o)
    Path(path).parent.mkdir(exist_ok=True)
    Path(path).write_bytes(pickle.dumps((s, odd, perm)))
    return s, odd, perm


def kept(s):
    """Roots of the hidden SU(3) with T = 5 and of SU(4)."""
    f = [r for r in s.hidden if len(r) == 12 or (len(r) == 6 and round((s.P @ r[0]).round() @ (s.P @ r[0]).round()) == 20)]
    assert len(f) == 2, [(len(r), ((s.P @ r[0])**2).sum()) for r in s.hidden]
    return f


def fields(s, name):
    return s.comp(*SPECIES[name])


def neutral(s, odd, par=0):
    """Neutral fields of one parity, singlets of the kept SU(3) x SU(4)."""
    K = np.vstack(kept(s))
    return [i for i in fields(s, "N") if odd[i] == par and np.abs(K @ s.P[i]).max() < 1e-6]
