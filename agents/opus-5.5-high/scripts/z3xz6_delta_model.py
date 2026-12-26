# ruff: noqa: E501
"""Z3 x Z6 models of z3xz6_index.py with an extra shift delta of any order (task z3xz6-delta).

The quotient by delta comes first: L -> L' = {x in L: x.delta integer} + Z delta, I -> I'. Then h and
s are shifts of I' and nothing else changes. `Frame(type)` holds the invariant lattice number `type`
of data/e6_z6i_class.json (case, order and delta stored there), `Model` is the index on it.
Class vector w of L'*/L' = Z3: 4 x the generator of the 3-part of I'*/I'.
"""

import json
from functools import lru_cache
from pathlib import Path

import e6_z6i_index as zi
import e6_z6i_scan as sc
import e6_z6i_types as ty
import numpy as np
import z3xz6_index as zx

DATA = Path(__file__).parents[1] / "data"
TYPES = json.loads((DATA / "e6_z6i_class.json").read_text(encoding="utf8"))["invariant lattices"]


class Frame:
    def __init__(self, number, case=None):
        t = TYPES[number]
        case = case or min(
            (c for c in "AB" if t[f"case {c}"]), key=lambda c: t[f"case {c}"][1] + (c == "B") / 2
        )
        self.case, p, c = t[f"case {case}"]
        self.number, self.p = number, p
        self.set(p, c)
        assert self.key == (t["det"], t["norm 4"], t["roots"]), (self.key, t)

    def set(self, p, c):
        sp = sc.space(self.case)
        self.lat = lat = sc.Lattice(sp, np.array(c), p)
        self.b, self.g = lat.b, np.round(lat.g).astype(int)
        self.delta, self.m = lat.delta.reshape(4, 6), lat.m
        self.key, self.refl = ty.invariants(self.g.astype(float))
        self.simple = ty.invariants(self.g.astype(float), True)[1]
        inv = np.linalg.inv(self.g)
        self.rad = next(
            np.round(3 * x).astype(int) % 3
            for x in inv * 256
            if np.abs(3 * x - np.round(3 * x)).max() < 1e-4 and (np.round(3 * x) % 3).any()
        )
        self.w = 4 * (self.rad @ self.b) / 3
        self.eb = sc.euclid(sc.proj(self.b))  # basis, orthonormal coordinates
        self.name = f"{self.case}#{self.number}p{p}"
        BASES[self.name] = self.eb

    def shift(self, c, h2=None):
        """c.b/3 (+ h2.b/2), ambient."""
        x = np.asarray(c) @ self.b / 3
        return x if h2 is None else x + np.asarray(h2) @ self.b / 2


BASES = {}
_basis = zx.basis


@lru_cache(None)
def basis(case):
    return BASES[case] if case in BASES else _basis(case)


zx.basis = basis


class Model(zx.Model):
    """zx.Model on the lattice of a Frame; h, s ambient (24)."""

    def __init__(self, fr, h, s, kappa=0):
        self.fr, self.case, self.h, self.s = fr, fr.name, zx.vec(h), zx.vec(s)
        self.d, self.m = (fr.delta, fr.m) if fr.m > 1 else (None, 1)
        self.H, self.S = 4 * self.h, 4 * self.s
        ip = [
            3 * np.einsum("bi,ij,bj->", a, zi.C, b)
            for a, b in ((self.H, self.H), (self.H, self.S), (self.S, self.S))
        ]
        self.ip = [round(x) for x in ip]
        assert np.abs(np.array(ip) - self.ip).max() < 1e-5, ("mixed level matching", ip)
        assert self.ip[0] % 2 == self.ip[2] % 2 == self.ip[1] % 2 == 0, self.ip
        self.tab = zx.tables(*self.ip, kappa % 3)
        self.r1 = zx.vec(fr.w)

    def zi(self, h):
        return zi.Model(self.fr.case, h, self.d, self.m)

    def points(self, kind, shift):
        a = {"U": 0, "1": 1, "2": 2, "3": 3}[kind]
        mod = self.zi(shift / max(a, 1))
        out = [mod.sector(a, k) for k in range(self.m)]
        return np.vstack([x[0] for x in out]), np.concatenate([x[2] for x in out])

    def vectors(self):
        self.case = self.fr.case  # the parent builds zi.Model(self.case, ...)
        try:
            return super().vectors()
        finally:
            self.case = self.fr.name

    def extra_susy(self):
        self.case = self.fr.case
        try:
            return super().extra_susy()
        finally:
            self.case = self.fr.name


_gs = zx.gs


def gs(case, q, n):
    """Green-Schwarz defect along a random direction of the invariant lattice."""
    if case not in BASES:
        return _gs(case, q, n)
    v = np.random.default_rng(3).normal(size=14) @ BASES[case]
    y = q @ (v / np.linalg.norm(v))
    return abs(n @ y**3 - n @ y / 4) / max(1, n.sum())


zx.gs = gs
