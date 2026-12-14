"""SU(11) representations and residual charge indices in the two A24 FI vacua."""
import unittest
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement
from math import gcd, lcm

from sympy import Matrix

from test_mixed_six_a24_alt_fi import SUP6, alt_spectrum, ell
from test_mixed_six_a24_one_cycle_fi import SUP, func, spectrum, vsum
from test_mixed_six_a24_one_cycle_locus import F
from test_mixed_six_a24_projected_index import V_R, dot

N = 11
ZERO = (0,) * N
FUND = {(0,) * i + (60,) + (0,) * (N-i-1) for i in range(N)}
ANTI = {tuple(60-x for x in w) for w in FUND}
ROOTS = {tuple(60+u-v for u,v in zip(a,b, strict=False)) for a in FUND for b in FUND if a != b}


def neg(t):
    return tuple(-x for x in t)


def normalized_weight(q):
    v = q[1:12]
    return tuple(a-min(v) for a in v)


def abelian_annihilator(support):
    d = len(support[0])
    simple_roots = Matrix(N-1, d, lambda i,j: int(j == i+1) - int(j == i+2))
    basis = Matrix.vstack(Matrix(support), simple_roots).nullspace()
    cols = []
    for col in basis:
        col *= lcm(*(x.q for x in col))
        cols.append(col/gcd(*(int(x) for x in col)))
    return Matrix.hstack(*cols)


@cache
def census(alternate):
    support, ds = (SUP6, alt_spectrum()) if alternate else (tuple(SUP), spectrum())
    basis = abelian_annihilator(support)
    weights = defaultdict(Counter)
    roots = Counter()
    by_sector = {}
    for k, row in ds.items():
        local = Counter()
        for q,n in row.items():
            t = tuple(Matrix([q])*basis)
            w = normalized_weight(q)
            if w in ROOTS:
                assert k == 0 and not any(t)
                roots[w] += n
                continue
            assert w == ZERO or w in FUND or w in ANTI, (k,q,n)
            if w != ZERO or any(t):
                weights[t][w] += n
            local["fund" if w in FUND else "anti" if w in ANTI else "singlet"] += n
        by_sector[k] = local
    assert roots == Counter({w:1 for w in ROOTS})
    reps = defaultdict(Counter)
    for t, row in weights.items():
        for label, orbit in (("fund", FUND), ("anti", ANTI), ("singlet", {ZERO})):
            values = {row[w] for w in orbit}
            assert len(values) == 1, (t,label,values)
            (n,) = values
            if n:
                reps[label][t] = n
    return reps, basis, by_sector


def net_multiplets(reps):
    return {a: sum(max(0,n-reps[b][neg(t)]) for t,n in reps[a].items())
            for a,b in (("fund","anti"),("anti","fund"),("singlet","singlet"))}


def colored_mass_rows(alternate):
    support, ds, linear = (SUP6, alt_spectrum(), ell) if alternate else (SUP, spectrum(), func)
    w = min(FUND)
    dual = tuple(60-x for x in w)
    left, right = [{(k,q): n for k,row in ds.items() for q,n in row.items()
                    if normalized_weight(q) == form} for form in (w,dual)]
    bound = max(linear(q)+linear(p) for _,q in left for _,p in right)
    costs = tuple(-linear(q) for q in support)
    assert min(costs) > 0

    def powers(c, i):
        if i == len(costs):
            yield ()
        else:
            for j in range(c//costs[i]+1):
                for rest in powers(c-j*costs[i], i+1):
                    yield (j,*rest)

    edges = {}
    for d in powers(bound, 0):
        k_vev = sum(d)
        if not k_vev:  # bare mass is zero at the exact starting CFT
            continue
        v = vsum(d, support)
        for k,q in left:
            p = tuple(-x-y for x,y in zip(q, v, strict=False))
            target = (-k-k_vev)%6,p
            if target in right:
                edges[(k,q), target] = d
    return edges, left, right, bound


class TestA24FIRepresentations(unittest.TestCase):
    def test_only_one_color_adjoint_and_identify_its_polarization(self):
        for v in (False, True):
            census(v)
        # On the untwisted SU(11) roots the left phase is zero.
        # The only R state at fixed negative helicity is the gaugino,
        # since every internal complex plane has nonintegral twist.
        spins = tuple((F(-1,2),*(F(s,2) for s in w))
                      for w in ((-1,-1,-1),(-1,1,1),(1,-1,1),(1,1,-1)))
        self.assertEqual([r for r in spins if dot(r,V_R)%1 == 0], [spins[0]])

    def test_full_colored_census_and_residual_chirality(self):
        for alternate, gross, net in ((False,14,(6,6,78)),(True,10,(7,7,29))):
            reps,basis,_ = census(alternate)
            self.assertEqual(basis.cols, 2+alternate)
            self.assertEqual(tuple(reps[a].total() for a in ("fund","anti")), (gross,gross))
            self.assertEqual(tuple(net_multiplets(reps).values()), net)

    def test_at_most_two_colored_masses_along_either_fi_support(self):
        for alternate, exponents in (
            (False, {(0,0,1,0,0), (1,0,1,0,0)}),
            (True, {(0,0,0,1,0,1), (0,0,0,1,1,0)}),
        ):
            edges, left, right, bound = colored_mass_rows(alternate)
            self.assertEqual(bound, 424992)
            self.assertEqual(len(edges), 2)
            self.assertEqual(set(edges.values()), exponents)
            self.assertEqual(sum(min(left[a],right[b]) for a,b in edges), 2)
            # Distinct possible edges; each block has rank at most one.
            self.assertEqual(len({a for a,_ in edges}), 2)
            self.assertEqual(len({b for _,b in edges}), 2)

    def test_projected_local_anomalies_vanish_on_unbroken_algebra(self):
        for alternate in (False,True):
            reps,basis,_ = census(alternate)
            colored = [(t,n) for a in ("fund","anti") for t,n in reps[a].items()]
            weighted = [(t,N*n) for t,n in colored] + list(reps["singlet"].items())
            for j in range(basis.cols):
                self.assertEqual(sum(n*t[j] for t,n in colored), 0)  # SU(11)^2 U(1)
                self.assertEqual(sum(n*t[j] for t,n in weighted), 0)  # gravity^2 U(1)
            for i,j,k in combinations_with_replacement(range(basis.cols),3):
                self.assertEqual(sum(n*t[i]*t[j]*t[k] for t,n in weighted), 0)


if __name__ == "__main__":
    unittest.main()
