# ruff: noqa  (scratch)
"""Shared loader for the census SM-vacuum work: a census model as an exact rigid_wl_three.Model,
its regular three-family embeddings, twist / H-momentum labels and lattice vertices (block rule).
Reads the census pickles (not committed) from $CENSUS_PKL."""
import ast, os, pickle, itertools
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np
import sympy as sp
import strings4d.rigid_lattice_census as C
import strings4d.rigid_wl_three as T
from strings4d.rigid_wilson_lines import invariant_data
from strings4d.class_v_sources import factor_allowed
from strings4d.niemeier_a5d4_cubic import PhaseVertices

PKL = Path(os.environ.get('CENSUS_PKL', '/tmp/census_pkl'))
HERE = Path(__file__).resolve().parent

MODELS = {  # tag: (lattice, plane index (1-based), shift a)
    'A72D52_25': ('A7^2D5^2', 25, (0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 0, 3, 3, 0, 2, 0, 0, 0, 0, 0, 1, 0)),
    'A54D4_24': ('A5^4D4', 24, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 4, 3, 0, 3, 0, 0, 0, 0, 0, 0, 0)),
    'A64_2': ('A6^4', 2, (0, 0, 0, 0, 0, 0, 3, 0, 3, 0, 3, 0, 0, 2, 4, 3, 0, 0, 0, 0, 0, 0)),
    'A11D7E6_28': ('A11D7E6', 28, (0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 3, 2, 4, 2, 2, 0, 0, 0, 0, 0, 0)),
    'A54D4_23': ('A5^4D4', 23, (0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 4, 2, 0, 3, 0, 0, 0, 0, 0, 0, 0)),
    'A38_9': ('A3^8', 9, (0, 0, 0, 2, 4, 1, 2, 0, 0, 2, 0, 2, 2, 1, 4, 0, 0, 0, 0, 0, 0, 0)),
    'A11D7E6_28b': ('A11D7E6', 28, (0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 3, 0, 0, 2, 2, 0, 0, 0, 0, 0, 0)),
}


def fr(x):
    r = sp.Rational(x)
    return Fr(int(r.p), int(r.q))


class CModel(T.Model):
    def chain(self, comp):
        try:
            return super().chain(comp)
        except AssertionError:      # D or E factor: simple roots, unordered
            g = tuple(Fr((7) ** i % 101 + i) for i in range(self.n))
            pos = [r for r in comp if sum(a * b for a, b in zip(r, g)) > 0]
            ps = set(pos)
            return [r for r in pos if not any(tuple(a - b for a, b in zip(r, x)) in ps for x in pos)]


class Census:
    def __init__(self, name, pi, a, rec=None):
        tag = name.replace('^', '')
        self.name, self.pi, self.a = name, pi, tuple(a)
        p = pickle.load(open(PKL / f'census_{tag}.pkl', 'rb'))['planes'][pi - 1]
        self.plane = p
        if rec is None:
            rec = pickle.load(open(PKL / f'models_{tag}.pkl', 'rb'))[(pi - 1, self.a)]
        self.rec = rec
        u, w = np.array(p['u']), np.array(p['w'])
        self.m = C.background(name, u, w)
        self.b1, self.g1 = invariant_data(self.m)
        _, rq = C.i_root_charges(name, self.m, u, w)
        gi = self.g1.inv()
        roots = [tuple(Fr(int(x)) for x in r) for r in rq.tolist()]
        fields = []
        self.twist, self.hmom = {}, {}
        for (q, t, r), n in rec['fields'].items():
            qq = tuple(fr(x) for x in q)
            fields += [qq] * n
            self.twist[qq] = t
            self.hmom[qq] = tuple(fr(x) for x in r)
        self.M = CModel([[fr(gi[i, j]) for j in range(22)] for i in range(22)], roots, fields)
        self.fset = set(fields)
        self.multi = len(fields) != len(self.fset)
        self.rs = set(roots)
        self.L = tuple(sum(q[i] for q in fields) for i in range(22))
        self.anom = any(self.L)
        three = rec['three']
        if isinstance(three, str):
            three = ast.literal_eval(three)
        embs = [(tuple(Fr(x) for x in e[2]), tuple(Fr(x) for x in e[3]), tuple(Fr(x) for x in e[4][0]))
                for e in three if e[0] == 'regular']
        # Weyl classes: colour = an A2 of an A_n factor, weak = a root of a factor (orthogonal);
        # W of an A_n factor is transitive on these, so the class is (colour factor, weak factor)
        fac = self.M.factors()
        fi = lambda r: next(i for i, c in enumerate(fac) if r in c)
        self.emb_class, self.embs = [], []
        for e in embs:
            k = (fi(e[0]), fi(e[2]))
            if k not in self.emb_class:
                self.emb_class.append(k)
                self.embs.append(e)
        self._vert = {}

    def vertices(self):
        if not self._vert:
            left = self.b1[:, :24]
            ph = PhaseVertices(self.m, sp.Matrix([self.a]) * left / 6)
            for k in range(1, 6):
                for v in ph.matter_vertices(k):
                    self._vert[tuple(fr(x) for x in sp.Matrix([v.left]) * self.m.form[:24, :24] * left.T)] = v
        return self._vert

    def rules(self, fields, block=True):
        if sum(self.twist[q] for q in fields) % 6:
            return 'twist'
        if len(fields) == 3 and tuple(map(sum, zip(*(self.hmom[q] for q in fields)))) != (1, 1, 1):
            return 'H'
        if len(fields) >= 3 and block:
            V = self.vertices()
            if not all(q in V for q in fields):
                return 'novertex'
            if not factor_allowed([V[q] for q in fields]):
                return 'block'
        return 'pass'

    def conflict_free(self, S):
        return not any(tuple(x - y for x, y in zip(a_, b_)) in self.rs and self.twist[a_] == self.twist[b_]
                       and self.hmom[a_] == self.hmom[b_] for a_, b_ in itertools.combinations(S, 2))
