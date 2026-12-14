"""Chiral representation index and possible masses at the elliptic FI vacuum."""
import unittest
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement, product

from sympy import Matrix
from sympy import Rational as R

from test_mixed_six_a24_fi_representations import (
    ANTI,
    FUND,
    ZERO,
    abelian_annihilator,
    neg,
    normalized_weight,
)
from test_mixed_six_a24_phi6_elliptic_fi import (
    SHIFT,
    SUPPORT,
    TR,
    V_R,
    B,
    F,
    G,
    census,
    ch,
    charge,
    chiral,
    dot,
    ell,
    short_fields,
    untwisted,
    vsum,
)


@cache
def spectrum():
    """One helicity; neutral Cartan and adjoint vectors omitted."""
    g, *_ = chiral()
    spins = {R(dot(r, V_R) % 1) for r in product((F(-1, 2), F(1, 2)), repeat=4)
             if r[0] < 0 and sum(r) % 2 == 0 and dot(r, V_R) % 1}
    ds = {k: Counter() for k in range(6)}
    for t in untwisted():
        p = Matrix(t)
        if g*p == p and (B.T*G*p)[0] == 0:
            pm = (sum(p[i]*SHIFT[i] for i in range(25))/6) % 1
            if pm in spins:
                ds[0][charge(p)] += 1
    # In the elliptic A2, g has two opposite eigenvalues on each
    # pair of roots exchanged by its linear action.
    root_phases = {12: (R(1,6),), -12: (R(5,6),),
                   6: (R(1,3), R(5,6)), -6: (R(2,3), R(1,6))}
    for q, phases in root_phases.items():
        n = len(spins.intersection(phases))
        if n:
            ds[0][(0,)*17+(q,)] += n
    for q, _, _, m in census(1).values():
        ds[1][q] += m
    for q, orb, _, m in census(2).values():
        if orb > 1:
            ds[2][q] += R(m, orb)
            ds[4][neg(q)] += R(m, orb)
    for q, orb, _, m in census(3).values():
        if orb > 1:
            ds[3][q] += R(m, orb)
    for k in (2, 3):
        for q, s in short_fields(k):
            if s == 1:
                ds[k][q] += 1
            elif k == 2:
                ds[4][neg(q)] += 1
    assert all(R(m).q == 1 for row in ds.values() for m in row.values())
    return ds


def center(q):
    return (q[0], sum(q[1:12]), *q[12:])


def residual(q):
    x, y = Matrix([center(q)]) * Matrix([
        [0,11], [0,9], [0,-11], [0,11], [0,11], [1,-44], [1,0], [0,220],
    ]) / 60
    return x, (y+11*x)/2


@cache
def representations():
    reps = defaultdict(Counter)
    weights = defaultdict(Counter)
    for k, row in spectrum().items():
        for q, m in row.items():
            w, t = normalized_weight(q), residual(q)
            assert all(x.q == 1 for x in t)
            if w == ZERO:
                name, mod = "singlet", 0
            elif w in FUND:
                name, mod = "fund", -1
            else:
                assert w in ANTI, (k,q,m)
                name, mod = "anti", 1
            assert t[1] % 11 == mod % 11
            if w == ZERO and not any(t):
                continue
            weights[k,name,t][w] += m
    by_sector = {}
    for (k,name,t), row in weights.items():
        wset = {"fund":FUND, "anti":ANTI, "singlet":{ZERO}}[name]
        (m,) = {row[w] for w in wset}
        reps[name][t] += m
        by_sector.setdefault(k,Counter())[name] += m
    return reps, by_sector


def powers(c, costs):
    if not costs:
        yield ()
    else:
        for j in range(c//costs[0]+1):
            for t in powers(c-j*costs[0], costs[1:]):
                yield (j,*t)


def colored_mass_rows():
    w = min(FUND)
    dual = tuple(60-x for x in w)
    left,right = ({(k,q): m for k,row in spectrum().items() for q,m in row.items()
                   if normalized_weight(q)==form} for form in (w,dual))
    bound = sum(max(ell(q) for _,q in side) for side in (left,right))
    costs = tuple(-ell(q) for q in SUPPORT)
    assert min(costs)>0
    edges = defaultdict(list)
    for d in powers(bound, costs):
        k=sum(d)
        if not k:
            continue
        v=vsum(d,SUPPORT)
        for j,q in left:
            target=((-k-j)%6,tuple(-a-b for a,b in zip(q,v, strict=False)))
            if target in right:
                edges[(j,q),target].append(d)
    return edges,left,right,bound


def singlet_mass_graph():
    left, right = [
        {(k,q): m for k,row in spectrum().items() for q,m in row.items()
         if normalized_weight(q)==ZERO and check(residual(q))}
        for check in (lambda t: t>(0,0), lambda t: t<(0,0))
    ]
    bound = sum(max(ell(q) for _,q in side) for side in (left,right))
    costs = tuple(-ell(q) for q in SUPPORT)
    assert min(costs)>0
    edges = defaultdict(list)
    for d in powers(bound,costs):
        k=sum(d)
        if not k:
            continue
        v=vsum(d,SUPPORT)
        for j,q in left:
            target=((-k-j)%6,tuple(-a-b for a,b in zip(q,v, strict=False)))
            if target in right:
                edges[(j,q),target].append(d)
    return edges,left,right,bound


def matching_bound(edges,left,right):
    # Split each charge/sector label into as many copies as it has fields.
    adj=defaultdict(list)
    for a,b in edges:
        for i in range(left[a]):
            adj[a,i].extend((b,j) for j in range(right[b]))
    matching={}
    def augment(a,seen):
        for b in adj[a]:
            if b in seen:
                continue
            seen.add(b)
            if b not in matching or augment(matching[b],seen):
                matching[b]=a
                return True
        return False

    for a in adj:
        augment(a,set())
    return len(matching)


class TestA24EllipticLight(unittest.TestCase):
    def test_trace_and_projected_representation_census(self):
        ds = spectrum()
        self.assertEqual(tuple(sum(row.values()) for row in ds.values()),(29,185,27,133,49,0))
        pars = [(q,m) for row in ds.values() for q,m in row.items()]
        self.assertEqual(vsum(tuple(m for q,m in pars),tuple(q for q,m in pars)),(*ch(TR),-240))
        self.assertEqual(abelian_annihilator(SUPPORT).cols,2)
        self.assertTrue(all(residual(q)==(0,0) for q in SUPPORT))
        a,b = zip(*(residual(q) for q,m in pars), strict=False)
        self.assertEqual(Matrix([a,b]).rank(),2)
        reps, _ = representations()
        names = ("fund","anti","singlet")
        self.assertEqual([sum(reps[n].values()) for n in names], [10,10,174])
        net = [sum(max(0,m-reps[b][neg(t)]) for t,m in reps[a].items())
               for a,b in zip(names,("anti","fund","singlet"), strict=False)]
        self.assertEqual(net,[4,4,40])
        total = Counter()
        primitive = Counter()
        basis = Matrix.hstack(*Matrix(SUPPORT).nullspace())
        for k,row in ds.items():
            for q,m in row.items():
                t=tuple(Matrix([q])*basis)
                if any(t):
                    total[t] += m
                    if k==1:
                        primitive[t] += m
        self.assertEqual(sum(total.values()),394)
        self.assertEqual(len(total),136)
        self.assertEqual(sum(max(0,m-total[neg(t)]) for t,m in total.items()),128)
        self.assertEqual(sum(max(0,m-total[neg(t)]) for t,m in primitive.items()),44)

    def test_local_anomalies_in_unbroken_algebra(self):
        reps,_=representations()
        self.assertEqual(sum(reps["fund"].values()),sum(reps["anti"].values()))
        colored=[(t,m) for n in ("fund","anti") for t,m in reps[n].items()]
        all_weights=[(t,11*m) for t,m in colored]+list(reps["singlet"].items())
        for j in range(2):
            self.assertEqual(sum(m*t[j] for t,m in colored),0)
            self.assertEqual(sum(m*t[j] for t,m in all_weights),0)
        for i,j,k in combinations_with_replacement(range(2),3):
            self.assertEqual(sum(m*t[i]*t[j]*t[k] for t,m in all_weights),0)


    def test_colored_mass_rank_upper_bound(self):
        edges,left,right,bound=colored_mass_rows()
        self.assertEqual(bound,424992)
        self.assertEqual((sum(left.values()),sum(right.values())),(10,10))
        self.assertEqual(len(edges),6)
        self.assertEqual(matching_bound(edges,left,right),5)

    def test_singlet_mass_rank_upper_bound(self):
        edges,left,right,bound=singlet_mass_graph()
        self.assertEqual(bound,512064)
        self.assertEqual(len(edges),30)
        self.assertEqual(sum(left.values())+sum(right.values()),174)
        rank=matching_bound(edges,left,right)
        self.assertEqual(rank,21)
        self.assertEqual(sum(left.values())+sum(right.values())-2*rank,132)
