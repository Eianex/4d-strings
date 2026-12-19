"""Model B: all-orders masses on the strict gauge-flat support and an exact quartic."""

from collections import Counter
from itertools import combinations, product
from math import ceil, floor, lcm

import sympy as sp
from opus_model_b_higher import Search, current_norms
from opus_model_b_strict_vac import KERNEL, VEVS
from opus_model_b_yukawa import F, S, add, dot, f5, f6, lift

from strings4d import front_a8 as a8


class Cone:
    def __init__(self, st, v):
        self.st, self.v = st, v
        m, k = a8._kernel_vector(v, st)
        assert k == list(KERNEL)
        self.k, self.piv = k, list(m.rref()[1])
        base = m[:, self.piv]
        rows = list(base.T.rref()[1])
        tg = sp.Matrix([[-sp.Rational(x) for x in w] for _, w, _ in st]).T
        sol = base[rows, :].inv()*tg[rows, :]
        res = base*sol-tg
        self.coords = [tuple(a8._fr(sol[i, j]) for i in range(len(self.piv)))
                       for j in range(len(st))]
        self.residual = [tuple(res[:, j]) for j in range(len(st))]

    def terms(self, fixed):
        if any(add(*(self.residual[i] for i in fixed))):
            return ()
        x = [F(0)]*len(self.v)
        for p, a in zip(self.piv, add(*(self.coords[i] for i in fixed)), strict=True):
            x[p] = a
        if any(y == 0 and z < 0 for z, y in zip(x, self.k, strict=True)):
            return ()
        lo = max(-z/y for z, y in zip(x, self.k, strict=True) if y > 0)
        hi = min(-z/y for z, y in zip(x, self.k, strict=True) if y < 0)
        if lo > hi:
            return ()
        den = lcm(*(z.denominator for z in x))
        out = []
        for t in range(ceil(lo*den), floor(hi*den)+1):
            mi = [z+F(t, den)*y for z, y in zip(x, self.k, strict=True)]
            if any(z < 0 or z.denominator != 1 for z in mi):
                continue
            ix = (*fixed, *(i for i, n in zip(self.v, mi, strict=True) for _ in range(int(n))))
            if len(ix) >= 3 and sum(self.st[i][0] for i in ix) % 6 == 0:
                out.append(ix)
        return tuple(out)


def rank(graph, a, b):
    match = {}

    def aug(i, seen):
        for j in b:
            if (i, j) not in graph or j in seen:
                continue
            seen.add(j)
            if j not in match or aug(match[j], seen):
                match[j] = i
                return True
        return False

    return sum(aug(i, set()) for i in a)


def mass_quartic(q):
    ix = (8, 287, 50, 233)
    assert q.norm_min(ix) == F(7, 3)
    pairs = list(combinations(range(4), 2))
    left = sp.Matrix([q.wv[i] for i in ix])
    left = left*left.T*sp.Rational(36, q.qden**2)
    lg = tuple(left[i, j] for i, j in pairs)
    assert lg == (-30, -12, -30, -30, -12, -30)
    fix = (0, 1, 2)
    block, = [b for b in q.blocks(ix)
              if all(k == int(j not in fix) for j, (_, _, k) in enumerate(b))]
    assert q.gram(ix, block, fix) == lg
    assert block[3] == ((1, 0, 0), (0, 0, 0, 0, 0, 6, 6), 1)
    assert current_norms()[0, 1][0, 0, 1, 1] == sp.Rational(1, 2)
    # At z=0,1,inf: |z|^(-5/3)|1-z|^(-2/3).
    a, b = 1+F(left[0, 3], 36), 1+F(left[1, 3], 36)
    assert (a, b) == (F(1, 6), F(2, 3))
    assert a > 0 and b > 0 and a+b < 1
    # Unique nonzero block, positive convergent complex beta integral.
    return ix


def verify(data, s):
    st = list(data)
    q = Search(data, s, f6.a5_of(f6.MODEL_B[0]))
    ph = [a8._fr((dot(data[x][:3], S[:3])-(x[2][1]+s[1])/3) % 1) for x in st]
    cone = Cone(st, VEVS)

    def states(name):
        return a8.states_with(st, ph, a8.LAB[name])

    def representative(name):
        a = states(name)
        k0 = a8.sm_component(st[a[0]][1])
        return [i for i in a if a8.sm_component(st[i][1]) == k0], k0

    def screen(ix):
        if sum(ph[i] for i in ix) % 1 != a8.PHI_W:
            return "R"
        return q.screen(tuple(sorted(q.types[i] for i in ix)))

    expected = {"Q": (4, 1, 1, 0), "u": (7, 4, 0, 0), "d": (17, 14, 8, 5),
                "e": (14, 11, 4, 0), "Hd": (10, 7, 4, 4)}
    for name in expected:
        a, k0 = representative(name)
        label = a8.LAB[name]
        lb = (-label[0], label[1], -label[2])
        b = a8.states_with(st, ph, lb, comp=a8.neg_component(k0))
        graph, cubic, raw = {}, {}, Counter()
        for i, j in product(a, b):
            for ix in cone.terms(tuple(sorted((i, j)))):
                ss = screen(ix)
                raw[len(ix), ss] += 1
                if ss == "allowed":
                    graph[i, j] = min(graph.get((i, j), len(ix)), len(ix))
                    if len(ix) == 3:
                        cubic[i, j] = 3
        assert (len(a), len(b), rank(graph, a, b), rank(cubic, a, b)) == expected[name]
        if name == "Q":
            assert a == [23, 26, 36, 287] and b == [8]
            assert raw == {(4, "allowed"): 1}
            assert cone.terms((8, 287)) == (mass_quartic(q),)
            assert graph == {(287, 8): 4}
        print(name, expected[name], raw)
    # Full gauge+sector enumeration for every Yukawa of one colour/isospin
    # representative; no use of structural-rank assumptions for the up veto.
    for kinds in (("Q", "u", "Hu"), ("Q", "d", "Hd"), ("L", "e", "Hd")):
        a, _ = representative(kinds[0])
        b, c = states(kinds[1]), states(kinds[2])
        raw, allowed, family = Counter(), Counter(), Counter()
        for i, j, h in product(a, b, c):
            if len({i, j, h}) < 3:
                continue
            cp = [a8.sm_component(st[x][1]) for x in (i, j, h)]
            if any(sum(t[0][q] for t in cp) for q in range(3)) or sum(t[1] for t in cp):
                continue
            for ix in cone.terms(tuple(sorted((i, j, h)))):
                ss = screen(ix)
                raw[len(ix), ss] += 1
                family[st[i][0], len(ix), ss] += 1
                if ss == "allowed":
                    allowed[len(ix)] += 1
        if kinds == ("Q", "u", "Hu"):
            assert family == {(5, 3, "allowed"): 3, (5, 5, "allowed"): 3}
        if kinds == ("Q", "d", "Hd"):
            assert allowed == {3: 4, 5: 8, 6: 1, 8: 1}
        print(kinds, raw, allowed, family)


def check():
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal", a5, d)
    data, s = lift(orb, f5.fa.spectrum(orb), a5, d)
    verify(data, s)


if __name__ == "__main__":
    check()
