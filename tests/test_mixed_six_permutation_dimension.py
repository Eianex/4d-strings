"""Finite permutation actions, central-charge bounds and protected counts."""

import unittest
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

from test_mixed_six_gepner_nine import GROUP, A, B, E, R, T, Z, centered, cl, comp, cycles, inv, mul

IDX={g:i for i,g in enumerate(GROUP)}


def generated(*gs):
    h={E}
    frontier=[E]
    for g in frontier:
        for x in gs:
            y=mul(g,x)
            if y not in h:
                h.add(y)
                frontier.append(y)
    return frozenset(h)


def subgroup_key(h):
    return tuple(sorted(IDX[g] for g in h))


def subgroup_reps():
    todo=[generated()]
    seen=set(todo)
    for h in todo:
        for x in GROUP:
            k=generated(*h,x)
            if k not in seen:
                todo.append(k)
                seen.add(k)
    reps={min((frozenset(mul(mul(x,g),inv(x)) for g in h) for x in GROUP),
              key=subgroup_key) for h in todo}
    return sorted(reps,key=subgroup_key)


def action_on_cosets(h):
    def representative(g):
        return min(mul(g,t) for t in h)
    reps=sorted({representative(g) for g in GROUP})
    index={x:i for i,x in enumerate(reps)}
    return {g:tuple(index[representative(mul(g,x))] for x in reps) for g in GROUP}


def union(*acts):
    out={g:[] for g in GROUP}
    offset=0
    for act in acts:
        for g in GROUP:
            out[g].extend(i+offset for i in act[g])
        offset+=len(act[E])
    return {g:tuple(p) for g,p in out.items()}


def shape(p):
    return tuple(sorted(map(len,cycles(p))))


def spectrum(act):
    total=Counter()
    for g,a in product(sorted({min(cl(g)) for g in GROUP}),range(3)):
        cs=cycles(act[g])
        fixed=[c for c in cs if a*len(c)%3==0]
        n=len(fixed)
        d=9-n
        ages=[(F(a,3)+F(i,len(c)))%1 for c in cs for i in range(len(c))]
        sl,sr=sum(ages),sum((-t)%1 for t in ages)
        operators=[]
        lookup={i:(k,s) for k,c in enumerate(fixed) for s,i in enumerate(c)}
        cent=centered(g)
        for h,b in product(cent,range(3)):
            hits=[lookup[act[h][c[0]]] for c in fixed]
            im=tuple(k for k,_ in hits)
            exps=tuple((b-a*s)%3 for _,s in hits)
            sign=(-1)**(n-len(cycles(im)))
            operators.append((im,exps,sign))
        for m in range(n+1):
            count=[0,0,0]
            for im,exps,sgn in operators:
                for xs in combinations(range(n),m):
                    if tuple(sorted(im[x] for x in xs))==xs:
                        count[(sum(exps)+sum(exps[x] for x in xs))%3]+=sgn
            den=3*len(cent)
            assert count[1]==count[2] and (count[0]-count[2])%den==0
            dim=(count[0]-count[2])//den
            shift=F(m-d,3)
            if dim:
                total[sl+shift,sr+shift]+=dim
    return total


class TestPermutationDimension(unittest.TestCase):
    def test_dimensional_bound_and_ground_saturation(self):
        for d in range(4,11):
            self.assertEqual(15-F(3*d,2)>=8,d==4)
        c=lambda k:F(3*k,k+2)  # noqa: E731
        for n,k,l in product((2,4,6),range(1,12),range(1,12)):  # noqa: E741
            floor=(5*c(k)+(n-1)*c(l))/6
            self.assertGreaterEqual(floor,1)
            self.assertEqual(floor==1,(n,k,l)==(2,1,1))
        self.assertEqual(15-F(3*4,2)-8*c(1),1)

    def test_exhaustive_faithful_actions(self):
        hs=subgroup_reps()
        reps=[action_on_cosets(h) for h in hs]
        self.assertEqual(len(reps),9)
        valid=[]
        def go(i,action,parts):
            n=len(action[E])
            if n==9:
                if len({action[g] for g in GROUP})!=18 or shape(action[R])!=(1,2,6):
                    return
                if any((n-len(cycles(action[g])))%2 for g in GROUP):
                    return
                valid.append((sorted(parts),shape(action[B]),shape(action[A])))
                return
            for j in range(i,len(reps)):
                s=len(reps[j][E])
                if n+s<=9:
                    go(j,union(action,reps[j]),parts+[s])
        go(0,{g:() for g in GROUP},[])
        self.assertEqual(sorted(valid),[
            ([1,2,6],(1,1,1,1,1,1,3),(1,2,2,2,2)),
            ([3,6],(1,1,1,3,3),(1,2,2,2,2)),
            ([3,6],(3,3,3),(1,2,2,2,2))])

    def test_all_three_full_b_ledgers(self):
        natural=action_on_cosets(generated(A,Z))
        diag=action_on_cosets(generated(mul(T,Z)))
        horiz=action_on_cosets(generated(T))
        sign=action_on_cosets(generated(T,Z))
        trivial=action_on_cosets(frozenset(GROUP))
        corners={(0,0):1,(0,3):1,(3,0):1,(3,3):1}
        for action,kahler,complexes in ((union(diag,sign,trivial),1,49),
                                          (union(diag,natural),1,25),
                                          (union(horiz,natural),3,27)):
            for g,h in product(GROUP,repeat=2):
                self.assertEqual(action[mul(g,h)],comp(action[g],action[h]))
            table=spectrum(action)
            exp=corners|{(1,1):complexes,(2,2):complexes,(1,2):kahler,(2,1):kahler}
            self.assertEqual(table,exp)
