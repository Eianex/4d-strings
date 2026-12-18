"""Exact all-order weight/sector/R membership, including nonpointed cones.

Numerical LP proposes a positive cycle and separator. All certificates
are verified rationally; no exclusion relies on LP optimality.
"""

from math import floor, lcm

import numpy as np
import sympy as sp
from opus_model_b_pointed_cone import compositions
from opus_model_b_yukawa import F, add, dot
from scipy.optimize import linprog
from sympy.matrices.normalforms import hermite_normal_form


class Semigroup:
    def __init__(self, st, v, phases, r_rule=True, twist=True):
        self.st, self.v = st, tuple(v)
        m = sp.Matrix([st[i][1] for i in v]).T
        den = lcm(*(x.denominator for _, w, _ in st for x in w))
        self.w = w = [tuple(int(den*x) for x in a) for _, a, _ in st]
        self.sec = [a for a, _, _ in st]
        assert all((3*a).denominator == 1 for a in phases)
        self.ph = [int(3*a) for a in phases]
        self.r_rule, self.twist = r_rule, twist
        cycle = sp.zeros(len(v), 1)
        # Discover all variables in a nonnegative gauge relation. A sum of
        # exact nonnegative relations makes one positive on their union.
        for j in range(len(v)):
            if cycle[j] > 0:
                continue
            bounds = [(1, None) if i == j else (0, None) for i in range(len(v))]
            fit = linprog(np.ones(len(v)), A_eq=np.array(m, float),
                          b_eq=np.zeros(28), bounds=bounds, method="highs")
            if fit.success:
                c = sp.Matrix([F(float(a)).limit_denominator(10000) for a in fit.x])
                if min(c) < 0 or c[j] <= 0 or m*c != sp.zeros(28, 1):
                    raise ValueError("could not certify cycle")
                cycle += c
        cidx = [j for j in range(len(v)) if cycle[j] > 0]
        pidx = [j for j in range(len(v)) if cycle[j] == 0]
        self.cidx, self.pidx = cidx, pidx
        self.cycle = cycle*sp.ilcm(*(a.q for a in cycle)) if len(cycle) > 1 else cycle
        # A rational functional which vanishes on all cycle columns and
        # is strictly positive on all remaining columns proves this partition.
        if pidx:
            fit = linprog(np.zeros(28), A_ub=-np.array(m[:, pidx].T, float),
                          b_ub=-np.ones(len(pidx)),
                          A_eq=np.array(m[:, cidx].T, float) if cidx else None,
                          b_eq=np.zeros(len(cidx)) if cidx else None,
                          bounds=[(None, None)]*28, method="highs")
            if not fit.success:
                raise ValueError("could not certify quotient separator")
            y = tuple(F(float(x)).limit_denominator(10000) for x in fit.x)
            margin = min(dot(y, st[v[j]][1]) for j in pidx)
            if margin <= 0 or any(dot(y, st[v[j]][1]) for j in cidx):
                raise ValueError("invalid quotient separator")
            self.bound = [-dot(y, a)/margin for _, a, _ in st]
        else:
            self.bound = [F(0)]*len(st)
        # Projection annihilates the real span of all cycle columns.
        mc = m[:, cidx]
        ns = mc.T.nullspace()
        proj = sp.Matrix.hstack(*ns).T if ns else sp.zeros(0, 28)
        mp = proj*m[:, pidx]
        tg = proj*sp.Matrix([[-sp.Rational(x) for x in a] for _, a, _ in st]).T
        self.piv = piv = list(mp.rref()[1])
        self.free = free = [j for j in range(len(pidx)) if j not in piv]
        base = mp[:, piv]
        rows = list(base.T.rref()[1])
        inv = base[rows, :].inv()
        sol = inv*tg[rows, :]
        res = base*sol-tg
        trans = inv*mp[rows, free]
        self.den = scale = lcm(*(int(z.q) for z in sol), *(int(z.q) for z in trans))
        self.coords = [tuple(int(sol[i,j]*scale) for i in range(len(piv)))
                       for j in range(len(st))]
        self.freecols = [tuple(int(z*scale) for z in trans[:, j]) for j in range(len(free))]
        self.residual = [tuple(res[:, j]) for j in range(len(st))]
        # Integer column lattice of the cycling fields, augmented with
        # sector/R modulus columns. A solution over Z can be made
        # nonnegative by adding a positive integer cycle times 6.
        def col(i):
            return (*w[i], *([self.sec[i]] if twist else []),
                    *([self.ph[i]] if r_rule else []))
        self.cols = [col(i) for i in range(len(st))]
        sz = len(self.cols[0])
        columns = [self.cols[v[j]] for j in cidx]
        if twist:
            columns.append(tuple(6 if k == 28 else 0 for k in range(sz)))
        if r_rule:
            columns.append(tuple(3 if k == sz-1 else 0 for k in range(sz)))
        lattice = sp.Matrix(columns).T if columns else sp.zeros(sz,0)
        h = hermite_normal_form(lattice)
        self.h = h
        self.hrows = hr = list(h.T.rref()[1])
        self.hinv = h[hr,:].inv()

    def exists(self, fixed):
        if any(add(*(self.residual[i] for i in fixed))):
            return False
        bound = floor(sum(self.bound[i] for i in fixed))
        if bound < 0:
            return False
        rhs = add(*(self.coords[i] for i in fixed))
        target = list(-a for a in add(*(self.cols[i] for i in fixed)))
        if self.r_rule:
            target[-1] += 2
        for fs in compositions(bound, len(self.free)):
            pp = tuple(rhs[a]-sum(c[a]*x for c,x in zip(self.freecols, fs, strict=True))
                       for a in range(len(self.piv)))
            if any(x<0 or x%self.den for x in pp):
                continue
            n = [0]*len(self.pidx)
            for a,j in zip(pp,self.piv,strict=True):
                n[j] = a//self.den
            for a,j in zip(fs,self.free,strict=True):
                n[j] = a
            assert sum(n) <= bound
            t = sp.Matrix([z-sum(nj*self.cols[self.v[k]][a]
                                 for nj,k in zip(n,self.pidx,strict=True))
                           for a,z in enumerate(target)])
            x = self.hinv*t[self.hrows,:]
            if all(a.is_integer for a in x) and self.h*x == t:
                return True
        return False


def verify(data, s):
    from opus_model_b_strict_vac import VEVS
    from opus_model_b_yukawa import S

    from strings4d import front_a8 as a8

    st = list(data)
    ph = [a8._fr((dot(data[x][:3], S[:3])-(x[2][1]+s[1])/3) % 1) for x in st]
    # Pointed support of nullity two: reproduce the exact gauge-only and R tests.
    v = tuple(sorted((*VEVS, 9)))
    for rr, tw in ((True, True), (False, False)):
        g = Semigroup(st, v, ph, rr, tw)
        assert not g.cidx
        assert len(g.free) == 2
        assert not any(g.exists((j,)) for j in range(len(st)))
    # Nonpointed example from the top search. The primitive gauge cycle
    # already passes twist and R at degree 7; all its derivatives possible.
    v = (50, 147, 233, 250, 306, 320, 328)
    g = Semigroup(st, v, ph)
    assert g.cidx == list(range(7))
    assert g.cycle == sp.ones(7, 1)
    assert sum(st[i][0] for i in v) % 6 == 0
    assert sum(ph[i] for i in v) % 1 == F(2, 3)
    assert {j for j in range(len(st)) if g.exists((j,))} == {33, *v}

    # Mixed cycling/pointed synthetic example, exact modular membership:
    # cycling fields +/- first coordinate have phase zero; pointed field
    # has second coordinate +1. Target fixes exactly two pointed factors.
    def weight(x, y):
        return (F(x), F(y), *((F(0),)*26))
    toy = [(0, weight(1,0), ()), (0, weight(-1,0), ()),
           (0, weight(0,1), ()), (0, weight(-1,-2), ()),
           (0, weight(-1,-2), ()), (0, weight(-1,1), ())]
    g = Semigroup(toy, (0,1,2), (F(0),F(0),F(1,3),F(0),F(1,3),F(0)))
    assert g.cidx == [0,1] and g.pidx == [2]
    assert g.exists((3,))  # 2 pointed factors give R=2.
    assert not g.exists((4,))  # Same gauge target, wrong R; cycles cannot fix.
    assert not g.exists((5,))  # Pointed charge cannot be compensated.
    print("Exact pointed, cycling and mixed quotient controls passed.")


if __name__ == "__main__":
    from opus_model_b_yukawa import f5, f6, lift
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal", a5, d)
    data, s = lift(orb, f5.fa.spectrum(orb), a5, d)
    verify(data, s)
