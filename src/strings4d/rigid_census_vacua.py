"""Standard-Model vacua of the new three-family models of the rigid Z6-II lattice census.

Author: opus-5.5-high (subagent), 2026-12-15. Note: notes/rigid-census-vacua.md.

A census model (notes/rigid-lattice-census.md) is a plane (u, w) of a Niemeier lattice and a
central shift a/6. This module turns it into the exact data used by strings4d.rigid_wl_three
(Gram inverse, roots, massless left-handed weights), with the twist label and H-momentum of every
field and its lattice vertex for astra's block rule, and adds the exact tools of the vacuum
stage for models without an anomalous U(1):

- the net Standard-Model content of a hypercharge, and the electric charges of every multiplet;
- exact positive D-flat weights of a support (sum w_i s_i = 0, w_i > 0);
- the degree-bounded list of gauge-invariant F-term sources psi * prod phi^n and vev-only
  monomials prod phi^n (exact charge sums), with the selection rules applied.

Everything is exact (fractions.Fraction); floats appear only inside the lattice enumeration of
rigid_lattice_census.spectrum_fast, whose output is exact, and in an LP that is then checked
exactly.
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

import strings4d.rigid_lattice_census as C
import strings4d.rigid_wl_three as T


def _fr(x) -> Fr:
    r = sp.Rational(x)
    return Fr(int(r.p), int(r.q))


class CModel(T.Model):
    """rigid_wl_three.Model that also accepts D and E factors (their simple roots, unordered,
    where rigid_wl_three needs only the set)."""

    def chain(self, comp):
        try:
            return super().chain(comp)
        except AssertionError:
            g = tuple(Fr(7 ** i % 101 + i) for i in range(self.n))
            pos = [r for r in comp if sum(a * b for a, b in zip(r, g, strict=True)) > 0]
            ps = set(pos)
            return [r for r in pos
                    if not any(tuple(a - b for a, b in zip(r, x, strict=True)) in ps for x in pos)]


class CensusModel:
    """Exact data of one census model: M (CModel), the field labels (twist t, H-momentum r),
    the trace L of all charges (anomalous U(1) iff L != 0) and the selection rules."""

    def __init__(self, name: str, u, w, a):
        from strings4d.rigid_wilson_lines import invariant_data
        self.name, self.a = name, tuple(a)
        u, w = np.array(u), np.array(w)
        self.m = C.background(name, u, w)
        self.b1, self.g1 = invariant_data(self.m)
        _, rq = C.i_root_charges(name, self.m, u, w)
        gi = self.g1.inv()
        self.spectrum = C.spectrum_fast(self.m, list(a))
        fields, self.twist, self.hmom = [], {}, {}
        for (q, t, r), n in self.spectrum.items():
            qq = tuple(_fr(x) for x in q)
            fields += [qq] * n
            self.twist[qq] = t
            self.hmom[qq] = tuple(_fr(x) for x in r)
        self.M = CModel([[_fr(gi[i, j]) for j in range(22)] for i in range(22)],
                        [tuple(Fr(int(x)) for x in r) for r in rq.tolist()], fields)
        self.fset = set(fields)
        self.rs = set(self.M.roots)
        self.L = tuple(sum(q[i] for q in fields) for i in range(22))
        self._vert: dict = {}

    def vertices(self) -> dict:
        """{charge: lattice vertex} for the block rule (strings4d.class_v_sources)."""
        from strings4d.niemeier_a5d4_cubic import PhaseVertices
        if not self._vert:
            left = self.b1[:, :24]
            ph = PhaseVertices(self.m, sp.Matrix([self.a]) * left / 6)
            for k in range(1, 6):
                for v in ph.matter_vertices(k):
                    q = sp.Matrix([v.left]) * self.m.form[:24, :24] * left.T
                    self._vert[tuple(_fr(x) for x in q)] = v
        return self._vert

    def rules(self, fields, block: bool = True) -> str:
        """'twist', 'H' (cubic only), 'block' or 'pass': necessary conditions for a non-zero
        coupling of the product of the given fields (as in notes/rigid-wl-sm-vacua.md §1).
        With block=False astra's block rule is skipped (it needs the lattice vertices)."""
        from strings4d.class_v_sources import factor_allowed
        if sum(self.twist[q] for q in fields) % 6:
            return "twist"
        if len(fields) == 3:
            h = tuple(map(sum, zip(*(self.hmom[q] for q in fields), strict=True)))
            if h != (1, 1, 1):
                return "H"
        if block and len(fields) >= 3 and \
                not factor_allowed([self.vertices()[q] for q in fields]):
            return "block"
        return "pass"

    def conflict_free(self, S) -> bool:
        """No two vevs in one multiplet of the full gauge group (charges differing by a root,
        same twist label and H-momentum): then the off-diagonal D-terms vanish."""
        return not any(tuple(x - y for x, y in zip(a_, b_, strict=True)) in self.rs
                       and self.twist[a_] == self.twist[b_] and self.hmom[a_] == self.hmom[b_]
                       for a_, b_ in itertools.combinations(S, 2))

    def singlets(self, emb, y):
        """Sorted distinct SU(3) x SU(2) singlet weights with hypercharge 0 (vev candidates)."""
        M = self.M
        return sorted({q for q in M.fields
                       if all(M.ip(q, v) == 0 for v in emb) and M.ip(q, y) == 0})


# ------------------------------------------------------------------ Standard-Model content

NAMES = {(0, 0, 0): "(1,1)", (0, 0, 1): "(1,2)", (1, 0, 0): "(3,1)", (0, 1, 0): "(3b,1)",
         (1, 0, 1): "(3,2)", (0, 1, 1): "(3b,2)"}


def net_families(M, emb, y) -> dict:
    """Net SU(3) x SU(2) x U(1)_Y content {canonical (rho, Y): m} (rigid_wl_three.canon)."""
    groups: dict = defaultdict(Counter)
    for q in M.fields:
        groups[M.ip(q, y)][tuple(int(M.ip(q, v)) for v in emb)] += 1
    net: Counter = Counter()
    for yy, wts in groups.items():
        for rho, m in T.decompose(wts).items():
            k, mm = T.canon(rho, yy, m)
            if k is not None:
                net[k] += mm
    return {k: m for k, m in net.items() if m}


def multiplets(M, emb, y) -> Counter:
    """{(name, Y): number of multiplets} over all massless fields (highest weights; every irrep
    here is minuscule, so a weight with non-negative labels is a highest weight)."""
    out: Counter = Counter()
    for q in M.fields:
        lab = tuple(int(M.ip(q, v)) for v in emb)
        if min(lab) >= 0:
            out[NAMES[lab], M.ip(q, y)] += 1
    return out


def fractional(name: str, y: Fr) -> bool:
    """True if the multiplet has electric charges Q = T3 + Y outside the Standard-Model pattern
    (colour singlets: Q integer; 3: Q + 1/3 integer; 3bar: Q - 1/3 integer)."""
    q = y + (Fr(1, 2) if name.endswith("2)") else 0)
    if name.startswith("(1"):
        return q.denominator != 1
    return (q - Fr(1, 3) if name.startswith("(3b") else q + Fr(1, 3)).denominator != 1


# ------------------------------------------------------------------ D-flatness and F-terms


def kernel(S) -> list:
    """Rational basis of {n : sum n_i s_i = 0} (s_i as raw 22-vectors)."""
    return T.nullspace([list(col) for col in zip(*S, strict=True)], len(S))


def positive_weights(S):
    """Exact w > 0 with sum w_i s_i = 0 (an LP interior point of the kernel cone, then exact
    rounding), scaled to coprime integers; None if there is none."""
    from math import gcd, lcm

    from scipy.optimize import linprog
    kb = kernel(S)
    if not kb:
        return None
    lp = linprog(np.zeros(len(kb)), A_ub=-np.array([[float(k[i]) for k in kb]
                                                    for i in range(len(S))]),
                 b_ub=-np.ones(len(S)), bounds=[(None, None)] * len(kb), method="highs")
    if lp.status != 0:
        return None
    for den in (1, 6, 60, 840, 10 ** 4, 10 ** 6, None):
        t = [Fr(x).limit_denominator(den) if den else Fr(x) for x in lp.x]
        w = [sum(tk * k[i] for tk, k in zip(t, kb, strict=True)) for i in range(len(S))]
        if all(x > 0 for x in w):
            m = lcm(*[x.denominator for x in w])
            g = 0
            for x in w:
                g = gcd(g, int(x * m))
            return [int(x * m) // g for x in w]
    return None


def sources(model: CensusModel, S, dmax: int, block: bool = True):
    """Every gauge-invariant term psi * prod phi^n (psi a field not in S, 2 <= |n| <= dmax - 1)
    and prod phi^n (1 <= |n| <= dmax) at the vevs S, exactly (charge sums), with its rule.
    Bilinears psi * phi are left out (no mass terms for massless string states). Returns
    [(kind, degree, psi or None, multiset of vev indices, rule)]."""
    k = len(S)
    half: dict = defaultdict(list)
    for d in range(dmax // 2 + 1):
        for ms in itertools.combinations_with_replacement(range(k), d):
            half[tuple(sum(S[i][j] for i in ms) for j in range(22))].append(ms)

    def monomials(target, maxdeg):
        out = set()
        for v1, l1 in half.items():
            l2 = half.get(tuple(a - b for a, b in zip(target, v1, strict=True)))
            for m1 in l1 if l2 else ():
                for m2 in l2:
                    if len(m1) + len(m2) <= maxdeg:
                        out.add(tuple(sorted(m1 + m2)))
        return out

    out = []
    for ms in monomials(tuple(0 for _ in range(22)), dmax):
        if ms:
            out.append(("vev-only", len(ms), None, ms, model.rules([S[i] for i in ms], block)))
    sset = set(S)
    for q in sorted(model.fset - sset):
        for ms in monomials(tuple(-x for x in q), dmax - 1):
            if len(ms) >= 2:
                out.append(("psi", len(ms) + 1, q, ms,
                            model.rules([q] + [S[i] for i in ms], block)))
    return out
