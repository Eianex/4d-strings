"""Chiral fields and exact selection rules of A6 and B10 (task z3xz6-check, part 2).

In the basis of z3xz6_check_spectrum.py every generator but nu acts by a phase on each momentum, so
every massless state has one right-moving momentum P_R. All rules are then conservation laws of a
free-boson correlator on the sphere:
  G  sum of the 14 charges = 0 (nu-even part of P_L);
  N  if no field is twisted by nu, the nu-odd parts add up to 0 for some choice P_L or nu P_L;
  S  twisted sectors add up to 0 (quantum symmetry Z6 x Z3);
  R  with R = - r of the scalar (sum of R = 1 for a chiral field), order n: sum R = (1, 1, 1) + m,
     m_i >= 0, sum m = n - 3: the n - 3 picture changes each act with one plane i;
  P  sum P_R + (m_i vectors of S_i) = 0, S_i the roots of the right E6 in the current dbar X_i.
Nothing else is assumed. A term that passes may still have coefficient zero.
"""

import itertools
from collections import defaultdict
from functools import lru_cache

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_spectrum as z

Q = np.array([0.5, -0.5, -0.5, -0.5])


class Field:
    __slots__ = ("charge", "copy", "lab", "n", "odd", "pr", "q18", "r")


class Fields:
    def __init__(self, name):
        kap, lift = ct.CHOICE[name]
        self.name, self.m = name, z.build(name, kap, lift)
        det = []
        self.ch, _ = self.m.spectrum(det)
        nu = z.lattice(self.m.case)[3]
        rows = []
        seen = set()
        for n, pl, pr, r, x in det:
            if abs(r[0] + 0.5) > 1e-9:
                continue
            mir = pl @ nu
            key = min(tuple(np.round(6 * pl)), tuple(np.round(6 * mir)))
            key = (n, key, tuple(np.round(18 * pr)), tuple(np.round(6 * r)))
            if key in seen:
                assert x == 0.5
                continue
            seen.add(key)
            f = Field()
            f.n = n
            f.charge = tuple(np.round(pl + mir).astype(np.int64).tolist())
            f.odd = tuple(np.round(6 * (pl - mir)).astype(np.int64).tolist())
            f.pr = np.round(3 * pr).astype(np.int64)
            assert np.abs(3 * pr - f.pr).max() < 1e-6, pr
            b = -(r + Q)
            f.r = b
            rows.append(f)
        # gauginos have r = (-1/2)^4: their scalar would have R = (0, 1, 1, 1)
        self.f = [f for f in rows if np.abs(f.r[1:]).sum() < 1.5]
        assert len(rows) - len(self.f) == sum(
            k for c in self.ch.values() for (_, r), k in c.items() if r[0] == 1
        )
        fr = ct.frame(name)
        e = ct.embed([f.charge for f in self.f])
        lab = ct.labels(e, fr)
        for f, q, w in zip(self.f, e, lab, strict=True):
            assert abs(f.r[0]) < 1e-9 and abs(f.r.sum() - 1) < 1e-9 and f.r.min() > -1e-9
            f.r = np.round(3 * f.r[1:]).astype(int)
            f.q18, f.lab = q, tuple(int(a) for a in w)
        self.roots()

    def roots(self):
        """S_i: roots a with a.V + r_i integer for both generators; units 3 x root coordinates."""
        rt = z.roots()
        v = self.m.vr
        self.s = []
        for i in range(1, 4):
            ok = np.ones(len(rt), bool)
            for g in range(2):
                x = rt @ z.C @ v[g] + self.m.r[g][i]
                ok &= np.abs(x - np.round(x)) < 1e-9
            self.s.append(3 * rt[ok])
        assert [len(s) for s in self.s] == [9, 9, 9]

        @lru_cache(None)
        def reach(m):
            if not any(m):
                return frozenset({(0,) * 6})
            i = next(k for k in range(3) if m[k])
            low = reach(tuple(a - (k == i) for k, a in enumerate(m)))
            return frozenset(
                tuple(a + b for a, b in zip(x, y, strict=True))
                for x in low
                for y in self.s[i].tolist()
            )

        self.reach = reach

    def allowed(self, idx, why=False):
        """The rules on the monomial of the fields idx (with repetition)."""
        fs = [self.f[i] for i in idx]
        n = len(fs)
        if np.sum([f.charge for f in fs], 0).any():
            return "G" if why else False
        if sum(f.n[0] for f in fs) % 6 or sum(f.n[1] for f in fs) % 3:
            return "S" if why else False
        m = np.sum([f.r for f in fs], 0) - 3
        if (m % 3).any() or m.min() < 0 or m.sum() != 3 * (n - 3):
            return "R" if why else False
        p = -np.sum([f.pr for f in fs], 0)
        if tuple(p.tolist()) not in self.reach(tuple((m // 3).tolist())):
            return "P" if why else False
        if not any(f.n[0] % 2 for f in fs) and not self.odd_sum(fs):
            return "N" if why else False
        return "" if why else True

    @staticmethod
    def odd_sum(fs):
        o = [np.array(f.odd) for f in fs if any(f.odd)]
        if not o:
            return True
        for s in itertools.product((1, -1), repeat=len(o) - 1):
            if not np.tensordot((1, *s), o, 1).any():
                return True
        return False

    def types(self):
        """{(l1, l2, 2T, 6Y): [indices of the highest-weight components]}."""
        out = defaultdict(list)
        for i, f in enumerate(self.f):
            out[f.lab].append(i)
        return out

    def singlets(self):
        return [i for i, f in enumerate(self.f) if f.lab == (0, 0, 0, 0)]
