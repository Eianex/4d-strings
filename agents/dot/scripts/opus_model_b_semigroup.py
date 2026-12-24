"""Exact all-order weight/sector/R membership, including nonpointed cones.

Numerical LP proposes a positive cycle and separator. All certificates
are verified rationally; no exclusion relies on LP optimality.
"""

from math import floor, gcd, lcm

import numpy as np
import sympy as sp
from opus_model_b_pointed_cone import compositions
from opus_model_b_yukawa import F, add, dot
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp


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
        self.lattice = lattice
        self.smith = None
        h = hermite_normal_form(lattice)
        self.h = h
        self.hrows = hr = list(h.T.rref()[1])
        self.hinv = h[hr,:].inv()

    def completions(self, fixed, witness=False):
        """Yield projected solutions, or full exact witness exponents."""
        if any(add(*(self.residual[i] for i in fixed))):
            return
        bound = floor(sum(self.bound[i] for i in fixed))
        if bound < 0:
            return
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
                if not witness:
                    yield True
                    continue
                # Smith decomposition D = U A V provides integral
                # coefficients in the ORIGINAL cycling columns.
                if self.smith is None:
                    d, u, v = smith_normal_decomp(self.lattice, domain=sp.ZZ)
                    assert d == u*self.lattice*v
                    self.smith = d,u,v
                d,u,v = self.smith
                ut = u*t
                z = sp.zeros(self.lattice.cols, 1)
                for j in range(min(d.rows, d.cols)):
                    if d[j,j]:
                        z[j] = ut[j]/d[j,j]
                assert d*z == ut and all(a.is_integer for a in z)
                x = v*z
                assert self.lattice*x == t
                # Multiply by the order of the certified cycle in the
                # finite sector/R group, then shift as little as possible.
                sec = sum(int(self.cycle[j])*self.sec[self.v[j]] for j in self.cidx)
                ph = sum(int(self.cycle[j])*self.ph[self.v[j]] for j in self.cidx)
                cycle_order = lcm(6//gcd(6,sec) if self.twist else 1,
                                  3//gcd(3,ph) if self.r_rule else 1)
                cyc = [int(cycle_order*self.cycle[j]) for j in self.cidx]
                shift = max([(-int(x[j])+c-1)//c for j,c in enumerate(cyc)],default=0)
                full = [0]*len(self.v)
                for j,a in zip(self.pidx,n,strict=True):
                    full[j] = a
                for j,p in enumerate(self.cidx):
                    full[p] = int(x[j])+shift*cyc[j]
                assert min(full) >= 0
                total = add(*(self.w[i] for i in fixed),
                            *(tuple(a*x for x in self.w[i])
                              for i,a in zip(self.v,full,strict=True)))
                assert not any(total)
                if self.twist:
                    assert (sum(self.sec[i] for i in fixed)+sum(
                        a*self.sec[i] for i,a in zip(self.v,full,strict=True)))%6 == 0
                if self.r_rule:
                    assert (sum(self.ph[i] for i in fixed)+sum(
                        a*self.ph[i] for i,a in zip(self.v,full,strict=True)))%3 == 2
                yield tuple(full)

    def exists(self, fixed):
        return next(self.completions(fixed), False)

    def witness(self, fixed):
        return next(self.completions(fixed, witness=True), None)

    def short_source(self, candidates=None, time_limit=5):
        """Propose a short F monomial, validating it exactly.

        HNF decides existence. MILP is only a way to shrink a witness;
        solver optimality is never used as a certificate.
        """
        js = list(candidates) if candidates is not None else [
            j for j in range(len(self.st)) if self.exists((j,))]
        if not js:
            return None
        m, n = len(self.v), len(js)
        sz = len(self.cols[0])
        mods = []
        if self.twist:
            mods.append(tuple(6 if k == 28 else 0 for k in range(sz)))
        if self.r_rule:
            mods.append(tuple(3 if k == sz-1 else 0 for k in range(sz)))
        columns = [self.cols[i] for i in (*self.v,*js)] + mods
        c = np.r_[np.ones(m), np.zeros(n+len(mods))]
        a = np.array(columns,float).T
        a = np.r_[a,[np.r_[np.zeros(m),np.ones(n),np.zeros(len(mods))]]]
        rhs = np.zeros(sz+1)
        if self.r_rule:
            rhs[sz-1] = 2
        rhs[-1] = 1
        bounds = Bounds(np.r_[np.zeros(m+n),np.full(len(mods),-np.inf)],
                        np.r_[np.full(m,np.inf),np.ones(n),np.full(len(mods),np.inf)])
        res = milp(c,integrality=np.ones(m+n+len(mods)), bounds=bounds,
                   constraints=LinearConstraint(a,rhs,rhs),
                   options={"time_limit":time_limit})
        if res.x is not None:
            v = tuple(int(round(x)) for x in res.x)
            if min(v[:m+n]) >= 0 and sum(v[m:m+n]) == 1:
                target = tuple(int(x) for x in rhs[:-1])
                check = tuple(sum(a*b for a,b in zip(row,v,strict=True))
                              for row in zip(*columns,strict=True))
                if check == target:
                    return js[v[m:m+n].index(1)], v[:m]
        # Exact construction remains available even if the numerical
        # optimizer times out or returns an invalid floating witness.
        candidates = [(self.witness((j,)),j) for j in js]
        valid = [(mi,j) for mi,j in candidates if mi is not None]
        if not valid:
            return None
        mi,j = min(valid,key=lambda z: (sum(a>0 for a in z[0]),sum(z[0])))
        return j,mi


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
    assert g.witness((33,)) == (1,1,0,1,0,0,0)
    assert g.witness((50,)) == (0,1,1,1,1,1,1)
    # A long Smith solution is reduced to a short checked witness.
    v = (9,50,95,127,142,146,194,201,229,233,260,301,324,329)
    g = Semigroup(st,v,ph)
    j,mi = g.short_source()
    ix = (j,*(i for i,n in zip(v,mi,strict=True) for _ in range(n)))
    assert not any(add(*(st[i][1] for i in ix)))
    assert sum(st[i][0] for i in ix)%6 == 0
    assert sum(ph[i] for i in ix)%1 == F(2,3)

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
