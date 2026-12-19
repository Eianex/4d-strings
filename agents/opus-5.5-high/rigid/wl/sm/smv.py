# ruff: noqa  (scratch)
"""Shared loader for the SM-vacua work: model, embedding, Y, D-alive candidates, the old supports,
the selection rules (twist, H at cubic order, astra's block rule) and exact source enumeration.
Reads ../spectra.pkl and the ../three/*.pkl caches (not committed)."""
import sys, pickle, itertools
from collections import Counter
from fractions import Fraction as Fr
from math import lcm
from pathlib import Path

THREE_DIR = Path(__file__).resolve().parent.parent / 'three'
sys.path.insert(0, str(THREE_DIR))
from common import *                                   # noqa
import sympy as sp
from strings4d.class_v_sources import factor_allowed
from strings4d.niemeier_a5d4_cubic import PhaseVertices

HERE = Path(__file__).resolve().parent


class Vac:
    def __init__(self, mi, which=0):
        self.mi = mi
        dyn, a = THREE[mi]
        self.a = a
        M, d = load(dyn, a)
        self.M, self.d = M, d
        self.chains, self.embs = M.embeddings()
        self.L = tuple(sum(q[i] for q in M.fields) for i in range(22))
        self.anom = any(self.L)
        self.twist = {tuple(fr(x) for x in q): t for (q, t, r), n in d['fields'].items()}
        self.hmom = {tuple(fr(x) for x in q): tuple(fr(x) for x in r) for (q, t, r), n in d['fields'].items()}
        assert len(self.twist) == len(M.fields) == len(set(M.fields))
        self.fset = set(M.fields)
        self.rs = set(M.roots)
        if mi == 12:
            self.e = self.embs[0, 4]
            self.Y = pickle.load(open(THREE_DIR / 'hl.pkl', 'rb'))['Y']
            self.S0 = list(pickle.load(open(THREE_DIR / 'hl_final.pkl', 'rb'))['S'])
        elif mi == 13:
            r = pickle.load(open(THREE_DIR / 'g13.pkl', 'rb'))[0]
            self.e, self.Y = self.embs[r['emb']], r['Y']
            self.S0 = list(pickle.load(open(THREE_DIR / 'v13_final.pkl', 'rb'))['S'])
        elif mi == 14:
            r = pickle.load(open(THREE_DIR / 'g14.pkl', 'rb'))[which]
            self.e, self.Y = self.embs[1, 2], r['Y']
            self.S0 = list(r['S'])
        self.singlets = sorted({q for q in M.fields if all(M.ip(q, v) == 0 for v in self.e)})
        self.cands = [q for q in self.singlets if M.ip(q, self.Y) == 0]
        self._vert = {}

    def vertices(self):
        if not self._vert:
            m = W.model('A8^3', self.d['u'], self.d['w'])
            b1, g1 = W.invariant_data(m)
            left = b1[:, :24]
            ph = PhaseVertices(m, sp.Matrix([self.a]) * left / 6)
            for k in range(1, 6):
                for v in ph.matter_vertices(k):
                    self._vert[tuple(fr(x) for x in sp.Matrix([v.left]) * m.form[:24, :24] * left.T)] = v
            assert set(self._vert) == self.fset
        return self._vert

    def rules(self, fields):
        """'twist', 'H' (cubic only), 'block' or 'pass' (necessary conditions only)."""
        if sum(self.twist[q] for q in fields) % 6:
            return 'twist'
        if len(fields) == 3 and tuple(map(sum, zip(*(self.hmom[q] for q in fields)))) != (1, 1, 1):
            return 'H'
        if len(fields) >= 3 and not factor_allowed([self.vertices()[q] for q in fields]):
            return 'block'
        return 'pass'

    def sm(self, q):
        M = self.M
        return (int(M.ip(q, self.e[0])), int(M.ip(q, self.e[1])), int(M.ip(q, self.e[2])), M.ip(q, self.Y))

    def stab(self, S):
        return T.stabiliser(self.M, self.e, S)

    def conflict_free(self, S):
        return not any(tuple(x - y for x, y in zip(a_, b_)) in self.rs and self.twist[a_] == self.twist[b_]
                       and self.hmom[a_] == self.hmom[b_] for a_, b_ in itertools.combinations(S, 2))


def kernel(S):
    """Rational basis of {n : sum n_i s_i = 0} (s_i as raw 22-vectors)."""
    return T.nullspace([list(col) for col in zip(*S)], len(S))


class Solver:
    """Exact left inverse of the 22 x k matrix with columns S (S linearly independent)."""

    def __init__(self, S):
        self.S = S
        k = len(S)
        rows, basis = [], []
        for j in range(22):
            r = [s[j] for s in S]
            if T.rank(basis + [r], k) > len(basis):
                basis.append(r); rows.append(j)
            if len(rows) == k:
                break
        assert len(rows) == k
        self.rows = rows
        self.inv = T._inverse(basis)

    def __call__(self, target):
        b = [target[j] for j in self.rows]
        n = [sum(a * x for a, x in zip(row, b)) for row in self.inv]
        if all(sum(n[i] * self.S[i][j] for i in range(len(n))) == target[j] for j in range(22)):
            return n
        return None


def solve_unique(S, target):
    return Solver(S)(target)


def sources_all_orders(V, S, extra=()):
    """Kernel-0 support: every term psi * prod phi^n (psi any field not in S, n >= 0 integer) that is
    gauge invariant, to all orders (the representation is unique). Returns list of
    (psi, n, rule)."""
    assert not kernel(S)
    out = []
    Sset = set(S)
    sol = Solver(S)
    for q in V.M.fields:
        if q in Sset:
            continue
        n = sol(tuple(-x for x in q))
        if n is None or any(x < 0 or x.denominator != 1 for x in n):
            continue
        term = [q] + [s for s, k in zip(S, n) for _ in range(int(k))]
        out.append((q, tuple(int(k) for k in n), V.rules(term)))
    return out


# ------------------------------------------------------------------ spectrum and couplings

NAMES = {(0, 0, 0): '1', (0, 0, 1): '(1,2)', (1, 0, 0): '(3,1)', (0, 1, 0): '(3b,1)',
         (1, 0, 1): '(3,2)', (0, 1, 1): '(3b,2)'}


class Vacuum:
    """A vacuum: model V and support S. Multiplets (by highest weight), exact term solver
    (all orders when S is linearly independent; up to degree dmax otherwise), selection rules."""

    def __init__(self, V, S, dmax=8):
        self.V, self.S, M = V, list(S), V.M
        self.M = M
        self.Sset = set(S)
        self.ker = kernel(self.S)
        ub = [r for r in M.roots if all(M.ip(r, q) == 0 for q in S)]
        self.ub_simple = [s for c in M.factors(ub) for s in M.chain(c)] if ub else []
        self.resid_basis = self.ub_simple + [V.Y]
        self.gram = [[M.ip(a, b) for b in self.S] for a in self.S]
        if not self.ker:
            self.ginv = T._inverse(self.gram)
        self.dmax = dmax
        self._sums = None
        # multiplets: highest-weight components (labels >= 0); all reps minuscule
        self.mult = []
        for q in M.fields:
            lab = V.sm(q)
            if lab[0] >= 0 and lab[1] >= 0 and lab[2] >= 0:
                assert lab[:3] in NAMES, lab
                self.mult.append(q)

    def key(self, t):
        return tuple(self.M.ip(t, s) for s in self.S)

    def residual_ok(self, t, n):
        """t + sum n s must be an integral combination of the unbroken simple roots (y part 0)."""
        r = tuple(a + sum(k * s[i] for k, s in zip(n, self.S)) for i, a in enumerate(t))
        sol = T.solve_affine([(tuple(b[i] for b in self.resid_basis), r[i]) for i in range(22)],
                             len(self.resid_basis))
        assert sol is not None and not sol[1]
        c = sol[0]
        return c[-1] == 0 and all(x.denominator == 1 for x in c[:-1])

    def solutions(self, t):
        """All n >= 0 (integers) with t + sum n s in the unbroken Cartan span: all orders when the
        support is independent, else total degree <= dmax."""
        kt = self.key(t)
        if not self.ker:
            n = [-sum(a * b for a, b in zip(row, kt)) for row in self.ginv]
            if all(x >= 0 and x.denominator == 1 for x in n):
                n = tuple(int(x) for x in n)
                return [n] if self.residual_ok(t, n) else []
            return []
        if self._sums is None:
            self._sums = {}
            for k in range(self.dmax // 2 + 1):
                for ms in itertools.combinations_with_replacement(range(len(self.S)), k):
                    v = tuple(map(sum, zip(*(self.gram[i] for i in ms)))) if ms else (0,) * len(self.S)
                    self._sums.setdefault(v, []).append(ms)
        out = set()
        tg = tuple(-x for x in kt)
        for v, lst in self._sums.items():
            w2 = tuple(a - b for a, b in zip(tg, v))
            if w2 in self._sums:
                for m1 in lst:
                    for m2 in self._sums[w2]:
                        if len(m1) + len(m2) <= self.dmax:
                            ms = tuple(sorted(m1 + m2))
                            n = tuple(ms.count(i) for i in range(len(self.S)))
                            out.add(n)
        return sorted((n for n in out if self.residual_ok(t, n)), key=sum)

    def term(self, fields, min_vevs=0):
        """Lowest-degree allowed completion of the product of fields by vevs:
        (total degree, n, rule) for the first n passing the rules, else (None, first n, rule)."""
        t = tuple(map(sum, zip(*fields)))
        first = None
        for n in self.solutions(t):
            if sum(n) < min_vevs:
                continue
            full = list(fields) + [s for s, k in zip(self.S, n) for _ in range(k)]
            r = self.V.rules(full)
            if r == 'pass':
                return len(fields) + sum(n), n, r
            if first is None:
                first = (None, n, r)
        return first if first else (None, None, 'gauge')
