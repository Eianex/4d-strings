# ruff: noqa: E501, E741, B007, B905
"""Physical 6-3-2 control with the order-three right action central in SU(3)."""

from collections import Counter
from functools import cache
from itertools import product
from unittest import TestCase

from test_mixed_six_e6_hidden_cartan import E6DUAL, energy72, low_shell, minus_sum
from test_mixed_six_e6_iv_full_shift import A2DUAL, mod1, unshifted_root_coeff
from test_mixed_six_peer_controls import E6, Q, _apply, _dot, _mul, _unit, _weyl

A2 = ((2,-1),(-1,2))
TS = ((-3,1,1,1,1,-3), (0,0), (0,0), (1,-3,1,1,1,1), (2,2,2,-6,2,2))
DS = (E6DUAL,A2DUAL,A2DUAL,E6DUAL,E6DUAL)
GS = (E6,A2,A2,E6,E6,E6)
MIN = ((14,8,18), (0,0,0), (0,0,0), (22,16,18), (24,24,0))
R = (1,)*6
V = (Q(1,6),Q(1,6),Q(-1,3))
H = ((Q(-1,3),Q(-1,3),Q(1,6)), (Q(-1,6),Q(-1,6),Q(-1,6)), (Q(1,2),Q(1,2),0))
Z = (0,)*6
D = (0,0)


def decompose_three_a2(x):
    u = _unit(6)
    high = (1,2,2,3,2,1)
    subsystems = ((u[0],u[2]), (u[4],u[5]), (u[1],tuple(-v for v in high)))
    form = _apply(x,E6)
    return tuple(_apply(tuple(_dot(r,form) for r in ab),A2DUAL) for ab in subsystems)


def classes():
    omega = E6DUAL[0]
    x0 = decompose_three_a2(_unit(6)[3])
    x1 = decompose_three_a2(omega)
    assert mod1(x0[0]) == mod1(x1[0]) == (Q(2,3),Q(1,3))
    # Root extension of A2^3, followed by the two Niemeier words.
    gens = [(Z,*x0[1:],Z,Z,omega),
            (omega,D,D,omega,omega,Z),
            (Z,*x1[1:],omega,tuple(2*q for q in omega),omega)]
    return [tuple(tuple(sum(v[i]*gens[i][j][k] for i in range(3)) % 1
                        for k in range(len(gens[0][j]))) for j in range(6))
            for v in product(range(3),repeat=3)]


def graph():
    return {row[:-1]:row[-1] for row in classes()}


def residue(z,t,d,k):
    return mod1(unshifted_root_coeff(z,t,d,k))


def left_floor(k, glue):
    base = [b[k-1] for b in MIN]
    extra = 72 - sum(base)
    options = [
        [(z,energy72(z,d),residue(z,t,d,k)) for z in low_shell(t,d,k,b+extra)]
        for t,d,b in zip(TS,DS,base,strict=True)
    ]
    assert [min(w for _,w,_ in opts) for opts in options] == base
    out = {}

    def add(key, acc, weight, i):
        if i == len(base):
            if weight == 72 and key in glue:
                out[acc] = glue[key]
            return
        bound = 72 - sum(base[i+1:])
        for z,w,res in options[i]:
            if weight+w <= bound:
                add(key+(res,),acc+(z,),weight+w,i+1)
    add((),(),0,0)
    return out


def right_floor(k):
    lim = (18,24,18)[k-1]
    out = {}
    for z in low_shell(R,E6DUAL,k,lim):
        assert energy72(z,E6DUAL) == lim
        out.setdefault(residue(z,R,E6DUAL,k),[]).append(z)
    return out


def phase(k,left,right):
    l = sum(_dot(z,_apply(t,d)) for z,t,d in zip(left,TS,DS,strict=True))/36
    r = _dot(right,_apply(R,E6DUAL))/36
    return (l-r-_dot(H[k-1],V)+Q(k,3)) % 1


WITNESS = (
    (((-3,1,1,1,1,-3),D,D,(-5,3,1,1,1,-5),(-4,2,2,0,2,-4)),
     ((0,2,2,-4,2,0),D,D,(2,-6,-4,8,-4,2),(4,-2,-2,0,-2,4)),
     ((3,-3,-3,3,-3,3),D,D,(3,3,3,-9,3,3),Z)),
    ((1,-5,1,1,1,1),(2,2,-4,2,-4,2),(-3,3,3,-3,3,-3)),
)


@cache
def census():
    L = [left_floor(k,graph()) for k in (1,2,3)]
    A = [right_floor(k) for k in (1,2,3)]
    totals = Counter()
    witnesses = []
    for a,b in product(L[0],L[1]):
        d = tuple(minus_sum(x,y) for x,y in zip(a,b,strict=True))
        if d not in L[2]:
            continue
        for x,y in product(A[0].get(L[0][a],()),A[1].get(L[1][b],())):
            z = minus_sum(x,y)
            if z not in A[2].get(L[2][d],()):
                continue
            ps = tuple(phase(k,l,r) for k,(l,r) in enumerate(zip((a,b,d),(x,y,z),strict=True),1))
            totals[ps] += 1
            if ps == (0,0,0):
                witnesses.append(((a,b,d),(x,y,z)))
    return totals,witnesses


class CentralThree(TestCase):
    def test_graph_is_maximal_even_and_shift_has_order_six(self):
        rows = classes()
        self.assertEqual(len(set(rows)),27)
        self.assertEqual(len(graph()),27)
        self.assertEqual(len(set(graph().values())),3)
        for row in rows:
            norms = [_dot(a,_apply(a,g)) for a,g in zip(row,GS,strict=True)]
            self.assertEqual((sum(norms[:-1])-norms[-1]) % 2,0)
        tleft = sum(energy72(v,d) for v,d in zip(TS,DS,strict=True))/36
        tr = energy72(R,E6DUAL)/36
        self.assertEqual((tleft,tr,_dot(V,V)),(Q(5,3),Q(13,6),Q(1,6)))
        for v,d in zip((*TS,R),(*DS,E6DUAL),strict=True):
            self.assertTrue(all(x % 1 == 0 for x in _apply(v,d)))
        self.assertEqual(3*(tleft-tr-_dot(V,V)),-2)
        self.assertEqual(tuple(sum(x) for x in zip(*H)),(0,0,0))

    def test_right_e6_coxeter_squared_has_central_order_three(self):
        w = _weyl(tuple(range(6)))
        r = _mul(w,w)
        m = _unit(6)
        traces = []
        for k in range(6):
            m = _mul(m,r)
            traces.append(sum(row[i] for i,row in enumerate(m)))
        self.assertEqual(m,_unit(6))
        self.assertEqual(traces,[1,-3,-2,-3,1,6])
        self.assertEqual(tuple(2*v % 1 for v in V),(Q(1,3),)*3)
        self.assertEqual(tuple(3*v % 1 for v in V),(Q(1,2),Q(1,2),0))

    def test_a_pure_oscillator_profile_has_a_projected_neutral_triple(self):
        count, witnesses = census()
        self.assertEqual(count,{(0,0,0):72})
        self.assertIn(WITNESS,witnesses)
        for k,(l,r,h,w) in enumerate(zip(*WITNESS,H,(Q(3,8),Q(3,8),Q(1,2)),strict=True),1):
            self.assertEqual(energy72(l[3],E6DUAL),(34,40,54)[k-1])
            self.assertEqual(energy72(r,E6DUAL)/72+_dot(h,h)/2,w)
