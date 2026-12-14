"""Refinement of the central-three matter F filter by the transported current."""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, permutations, product
from unittest import TestCase

from test_mixed_six_e6_central_three import E6DUAL, H, Q, V
from test_mixed_six_e6_central_three_fi import h_floor, root_shell
from test_mixed_six_e6_central_three_mixed_support import (
    add,
    available_derivatives,
    fields,
    flatten,
    picture_roots,
    support,
    untwisted,
)
from test_mixed_six_peer_controls import E6, _apply, _dot, _rank, _unit

BETA = (-6,6,6,-6,6,-6)
PRINCIPAL = (1,7,4)
GRADE4 = {
    (0,0,-6,0,6,-6): 1,
    (-6,0,6,0,-6,0): 1,
    (-6,-6,6,0,0,6): 1,
    (0,6,-6,0,0,6): -1,
    BETA: 0,
    (6,-6,0,0,6,-6): 1,
    (6,6,0,0,-6,0): 1,
}

GRADE7 = {
    (-6,-6,0,6,-6,6): 1,
    (-6,6,0,0,0,-6): 1,
    (6,0,0,-6,0,6): 3,
    (6,-6,-6,6,0,-6): -1,
    (-6,0,0,0,6,0): 1,
    (6,0,-6,6,-6,6): 1,
    (0,0,6,0,0,-6): 1,
}


def root_coeff(z):
    p = tuple(x/6 for x in _apply(z,E6DUAL))
    assert all(x.denominator==1 for x in p)
    return tuple(int(x) for x in p)


def height(z):
    return sum(root_coeff(z)) % 12


def principal_multisets(n):
    s = support()
    (ii,k,l,r,g), = available_derivatives(n)  # noqa: E741
    target = tuple(-x for x in add(r,*(s[i][2] for i in ii)))
    counts = [list(combinations_with_replacement(
        [p for p in picture_roots(h%6) if height(p)==h],int(a))) for h,a in zip(PRINCIPAL,g,strict=True)]  # noqa: E501
    return [parts for parts in product(*counts) if add(*sum(parts,()))==target]


def pair(q,r):
    return _dot(q,_apply(r,E6DUAL))/36


def root_cocycle(a,b):
    # Integral even E6 lattice cocycle, in simple-root coordinates.
    j = sum(a[i]*b[k]*E6[i][k] for i in range(6) for k in range(i)) + _dot(a,b)
    return (-1 if j%2 else 1)


class CentralThreePicture(TestCase):
    def test_three_principal_currents_and_absent_beta(self):
        z_roots = root_shell(E6DUAL)
        roots = {root_coeff(z) for z in z_roots}
        theta = max(roots,key=sum)
        cyclic = set(_unit(6))|{tuple(-x for x in theta)}
        c1 = {z:1 for z in z_roots if height(z)==1}
        for grade, vec in ((1,c1),(4,GRADE4),(7,GRADE7)):
            coeff = {root_coeff(z):n for z,n in vec.items()}
            self.assertEqual(set(coeff),{r for r in roots if sum(r)%12==grade})
            cols, rows = sorted(coeff), sorted(r for r in roots if sum(r)%12==grade+1)
            mat = [[sum(root_cocycle(a,b) for a in cyclic if add(a,b)==s)
                    for b in cols] for s in rows]
            self.assertEqual(_rank(mat),6)
            self.assertEqual([_dot(row,tuple(coeff[b] for b in cols)) for row in mat],[0]*len(rows))
        self.assertEqual(GRADE4[BETA],0)

    def test_seven_point_cocycle_cancels_for_every_position_factor(self):
        parts, = principal_multisets(7)
        self.assertEqual(tuple(map(len,parts)),(2,2,0))
        roots = sum(parts,())
        planes = (0,0,1,1)
        s = support()
        (ii,k,l,r,_), = available_derivatives(7)  # noqa: E741
        momenta = [s[i][2] for i in ii]+[r]
        self.assertTrue(all(len({pair(a,p) for a in roots})==1 for p in momenta))
        for j in (1,2,3):
            h, = h_floor(j,1)[1]
            self.assertEqual(h[0],h[1])
        self.assertTrue(all(h[0]==h[1] for h in H))
        g = [[pair(a,b)+int(planes[i]==planes[j])
              for j,b in enumerate(roots)] for i,a in enumerate(roots)]
        self.assertEqual([g[i][i] for i in range(4)],[3]*4)
        self.assertTrue(all(sorted(g[i][j] for j in range(4) if j!=i)==[0,1,1] for i in range(4)))
        # Every combined root/fermion term is odd. A transposition of
        # adjacent factors has cocycle ratio (-1)^(gram+1).
        by_position = defaultdict(int)
        counts = defaultdict(int)
        for p in permutations(range(4)):
            key = tuple(g[p[i]][p[j]] for i,j in combinations(range(4),2))
            parity = sum(g[p[i]][p[j]]+1 for i,j in combinations(range(4),2) if p[i]>p[j])
            by_position[key] += (-1)**int(parity)
            counts[key] += 1
        self.assertEqual(sorted(counts.values()),[8,8,8])
        self.assertEqual(set(by_position.values()),{0})

    def test_eight_point_candidate_needs_the_absent_current_component(self):
        parts, = principal_multisets(8)
        self.assertEqual(tuple(map(len,parts)),(2,2,1))
        self.assertEqual(parts[2],(BETA,))
        self.assertFalse(GRADE4[BETA])


PIVOTS = (0,1,2,3,4,5,10,11,12,13,14,16)


def inverse(m):
    n = len(m)
    aug = [list(map(Q,v))+list(e) for v,e in zip(m,_unit(n),strict=True)]
    for j in range(n):
        i = next(i for i in range(j,n) if aug[i][j])
        aug[j],aug[i] = aug[i],aug[j]
        aug[j] = [v/aug[j][j] for v in aug[j]]
        for k,r in enumerate(aug):
            if k!=j:
                aug[k] = [a-r[j]*b for a,b in zip(r,aug[j],strict=True)]
    return [r[n:] for r in aug]


def all_left_channels():
    s = support()
    ps = [flatten(p) for k,p,r in s]
    im = inverse([tuple(p[j] for p in ps) for j in PIVOTS])
    ns = {k:tuple(h+Q(1,2) for h in h_floor(k,1)[1][0]) for k in (1,2,3)}
    fin = [(k,flatten(p),r,ns[k]) for k in (1,2,3) for p,r in fields(k)]
    fin.extend((0,flatten(p),(0,)*6,tuple(int(i==j) for j in range(3)))
               for p,a in untwisted() for i,v in enumerate(V) if a==v%1)
    for k,left,right,h in fin:
        x = tuple(_dot(row,tuple(-left[j] for j in PIVOTS)) for row in im)
        if any(v<0 or v%1 for v in x) or (k+sum(v*s[i][0] for i,v in enumerate(x)))%6:
            continue
        if tuple(_dot(col,x) for col in zip(*ps,strict=True))!=tuple(-u for u in left):
            continue
        ii = tuple(i for i,v in enumerate(x) for _ in range(int(v)))
        gh = tuple(a+b-1 for a,b in zip(h,add(*(ns[s[i][0]] for i in ii)),strict=True))
        target = tuple(-u for u in add(right,*(s[i][2] for i in ii)))
        yield len(ii)+1,k,ii,right,gh,target


def actual_current_partitions(gh,target):
    if min(gh)<0 or any(v%1 for v in gh):
        return 0
    pools = []
    for h,n in zip(PRINCIPAL,gh,strict=True):
        rs = [p for p in picture_roots(h%6) if height(p)==h and (h!=4 or GRADE4[p])]
        pools.append([add(*xs) if xs else (0,)*6 for xs in combinations_with_replacement(rs,int(n))])  # noqa: E501
    pc = Counter(pools[2])
    return sum(pc[tuple(t-u-v for t,u,v in zip(target,a,b,strict=True))] for a in pools[0] for b in pools[1])  # noqa: E501


class CentralThreeFiniteF(TestCase):
    def test_injective_left_charges_reduce_all_degrees_to_eleven_channels(self):
        slots = list(all_left_channels())
        self.assertEqual(sorted(n for n,k,ii,r,g,t in slots),[3,3,4,5,5,7,8,12,12,12,12])
        left_and_right = sorted((n,actual_current_partitions(g,t)) for n,k,ii,r,g,t in slots)
        self.assertEqual(left_and_right,[(3,0),(3,0),(4,0),(5,0),(5,0),(7,1),(8,0),
                                        (12,0),(12,0),(12,4),(12,36)])
