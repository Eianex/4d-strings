"""Peel even Wilson directions by norm-four reflections; compare affine trace data."""
from collections import Counter, defaultdict
from functools import cache
from itertools import product

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import cyclic_restriction, setup
from opus_b46_even_full_inventory import all_labels, ints
from opus_b46_multi_even import (
    base_data,
    geometry,
    phase_matrices,
    spaces,
    span,
    symmetries,
)
from opus_b46_wilson_odd_even import a21


def canonical(P):
    assert all(v.is_Integer for v in 2*P)
    return a21._hnf_rows((2*P).applyfunc(int))/2


def residue(P):
    """The F2 span of 2 times the half-integral shifted lattice."""
    _,_,o,G,_,_,_,_=setup(0)
    # All classes must belong to I/2I; express by small exact lookup.
    ib=ints(o.I.basis)
    table={tuple(v):x for x,v in zip(product(range(2),repeat=6),
                                    np.array(list(product(range(2),repeat=6)))@ib%2,strict=True)}
    assert len(table)==64
    rows=[table[tuple(row)] for row in ints(2*P)%2]
    # Generate the span without enumerating 2^28 combinations.
    seen={(0,)*6}
    for x in rows:
        if x not in seen:
            seen|={tuple((np.array(u)+np.array(x))%2) for u in list(seen)}
    return frozenset(seen)


def peel(P):
    m,_,o,G,co,M,_,_=setup(0)
    S=sp.eye(28)
    history=[]
    current=P
    while True:
        W=residue(current)
        r=(len(W)).bit_length()-1
        assert len(W)==2**r
        if r==0:
            x=(0,)*6
            assert current==sp.eye(28)
            break
        # A nonzero class supported only on abelian line has a norm-four
        # representative; for rank >=2 one exists by Grassmann's formula.
        # Rank1 can also be peeled when supported on exactly one line.
        choices=[v for v in sorted(W) if any(v) and
                 all(v[j]==0 for j in (1,2,3,4))]
        if r==1 and not choices:
            v=next(v for v in W if any(v))
            if v==(0,0,0,1,0,0):
                choices=[v]
            else:
                x=v
                break
        assert choices
        b=sp.Matrix([choices[0]])*o.I.basis
        assert (b*G*b.T)[0]==4
        # The selected colour roots have support (1,4) and the weak
        # root charge is -e2; reflection fixes their ambient vectors.
        assert all(choices[0][j]==0 for j in (1,2,4))
        Q=sp.eye(28)-G*b.T*b/2
        assert Q*Q==sp.eye(28)
        assert Q*o.gram_l*Q.T==o.gram_l and Q*o.gram_r*Q.T==o.gram_r
        assert Q*o.A==o.A*Q
        K=co*sp.diag(m.element**3,sp.eye(6))*M
        assert Q*K==K*Q
        current=canonical(current*Q)
        assert len(residue(current))==len(W)//2
        S=S*Q
        history.append(choices[0])
    target=a21.wilson_basis(G,sp.Matrix([x])*o.I.basis/2,2)
    assert canonical(target)==current
    assert all(v.is_Integer for v in P*S*target.inv())
    assert abs((P*S*target.inv()).det())==1
    return x,S,history


@cache
def peeled(X,cf):
    P=geometry(X,cf)[0]
    assert residue(P)==span(X)
    return peel(P)


@cache
def phase_map(x,S_tuple):
    S=sp.Matrix(28,28,S_tuple)
    mat=sp.diag(S,S)*cyclic_restriction(x)/6
    D=int(sp.ilcm(*[v.q for v in mat]))
    assert 24%D==0
    return ints(24*mat)


def compare():
    _,_,o,G,_,_,_,_=setup(0)
    AA,cos,ib0n,family=base_data()
    keys=defaultdict(list)
    old=all_labels(True)
    # Old key is x, phase in units 1/12, colour; use units 1/24.
    oldkeys={(x,tuple(2*v for v in phase),col) for x,phase,col in old}
    old_n=len(oldkeys)
    print('single-line keys',old_n,flush=True)
    types=Counter()
    for X in spaces():
        B=sp.Matrix(X)*o.I.basis
        r=len(X)
        for C in phase_matrices(B,G):
            cf=tuple(int(v) for v in C)
            P,R,res,lat,det=geometry(X,cf)
            x,S,hist=peeled(X,cf)
            types[r,len(hist),int(det)]+=1
            mat=phase_map(x,tuple(S))
            hmat=np.hstack((ib0n,3*ib0n))@res
            val,ids,back,nn=np.unique((AA@hmat)%12,axis=0,return_index=True,
                                       return_inverse=True,return_counts=True)
            assert np.array_equal(cos,cos[ids][back])
            rn=ints(R)
            counts=Counter()
            for ii,n in zip(ids,nn,strict=True):
                a=AA[ii]
                h6=a@ib0n
                for tk,tt in product(product(range(2),repeat=r),repeat=2):
                    th6=h6+6*np.array(tt)@rn
                    kh6=3*h6+6*np.array(tk)@rn
                    ph=tuple(int(v) for v in np.r_[th6,kh6]@mat%24)
                    k=(x,ph,1)
                    keys[k].append((X,cf,tuple(int(v) for v in a),tk,tt,int(n)))
                    counts[k in oldkeys]+=int(n)
            print('peeled',r,'to',x,'steps',len(hist),'old/new label weights',counts,flush=True)
    print('peel types',types,flush=True)
    print('all canonical keys',len(keys),'old',len(keys.keys()&oldkeys),
          'new',len(keys.keys()-oldkeys),
          'label weight',sum(v[-1] for labs in keys.values() for v in labs),
          flush=True)
    assert len(keys)==256 and len(keys.keys()&oldkeys)==224
    assert types=={(2,1,432):9,(2,2,1728):5,(3,2,432):6,(3,3,1728):2}
    return keys,oldkeys,old


def orbit_reduce(keys,oldkeys):
    _,_,o,G,_,_,_,_=setup(0)
    _,_,ib0n,_=base_data()
    maps=[]
    for R,U,cmap in symmetries():
        # Stabilizer of colour and chosen weak root pair.
        q=tuple(int(v) for v in sp.Matrix([[0,0,-1,0,0,0]])*U)
        if cmap[1]!=1 or q not in ((0,0,-1,0,0,0),(0,0,1,0,0,0)):
            continue
        maps.append((R,o.I.basis*R*G*o.I.basis.T*o.I.Ginv))
    print('stabilizer maps',len(maps),flush=True)
    todo=set(keys)
    cls=[]
    # Precompute exact maps from each peeled lattice to the transformed
    # canonical single-shift class and corresponding phase matrix.
    @cache
    def map_geo(X,cf,j):
        x,S,_=peeled(X,cf)
        R,U=maps[j]
        y=tuple(int(v)%2 for v in sp.Matrix([x])*U)
        return y,phase_map(y,tuple(S*R))

    adj=defaultdict(set)
    for k0,lbs in keys.items():
        X,cf,a,tk,tt,n=lbs[0]
        rn=ints(geometry(X,cf)[1])
        h6=np.array(a)@ib0n
        th6=h6+6*np.array(tt)@rn
        kh6=3*h6+6*np.array(tk)@rn
        u=np.r_[th6,kh6]
        for j in range(len(maps)):
            y,mat=map_geo(X,cf,j)
            k1=(y,tuple(int(v) for v in u@mat%24),1)
            if k1 in keys:
                adj[k0].add(k1)
                adj[k1].add(k0)
    while todo:
        k0=next(iter(todo))
        stack=[k0]
        comp={k0}
        while stack:
            for k1 in adj[stack.pop()]:
                if k1 not in comp:
                    comp.add(k1)
                    stack.append(k1)
        todo-=comp
        cs=sorted(lb for k1 in comp for lb in keys[k1])
        cls.append((len(comp),bool(comp&oldkeys),cs))
    cls.sort(key=lambda c:(c[1],c[2][0]))
    print('classes',len(cls),Counter((n,old) for n,old,cs in cls),flush=True)
    for n,old,cs in cls:
        print('rep',cs[0],'keys',n,'old',old,'weight',sum(x[-1] for x in cs),flush=True)
    return cls


def decode(lb):
    """For a peeled trivial lattice, read h and the extra half-shift of k."""
    X,cf,a,tk,tt,n=lb
    _,_,o,G,_,_,ib0,_=setup(0)
    AA,cos,ib0n,_=base_data()
    table={tuple(row):tuple(int(v) for v in aa)
           for aa,row in zip(AA,AA@ib0n%6,strict=True)}
    itab={tuple(row):x for x,row in zip(product(range(2),repeat=6),
                                       np.array(list(product(range(2),repeat=6)))
                                       @ints(o.I.basis)%2,strict=True)}
    x,S,_=peeled(X,cf)
    assert not any(x)
    R=geometry(X,cf)[1]
    th6=(sp.Matrix([a])*ib0+6*sp.Matrix([tt])*R)*S
    kh6=(3*sp.Matrix([a])*ib0+6*sp.Matrix([tk])*R)*S
    assert all(v.is_Integer for v in th6)
    a1=table[tuple(int(v)%6 for v in th6)]
    h6=sp.Matrix([a1])*ib0
    assert all(v%6==0 for v in th6-h6)
    d2=(kh6-3*h6)/3
    assert all(v.is_Integer for v in d2)
    xdelta=itab[tuple(int(v)%2 for v in d2)]
    assert all(v%2==0 for v in d2-sp.Matrix([xdelta])*o.I.basis)
    return a1,xdelta


def peeled_single(old_labels):
    """Previous single-line census in the same peeled geometric frames."""
    from opus_b46_even_equivalence import tau_for
    _,_,o,G,_,_,_,_=setup(0)
    _,_,ib0n,_=base_data()
    maps={}
    out={}
    for (x,_ph,col),lbs in old_labels.items():
        if col!=1 or any(x[j] for j in (1,2,4)):
            continue
        if x not in maps:
            p=a21.wilson_basis(G,sp.Matrix([x])*o.I.basis/2,2)
            y,S,_=peel(canonical(p))
            mat=phase_map(y,tuple(S))
            tau6=6*ints(tau_for(0,x)).ravel() if any(x) else np.zeros(28,dtype=np.int64)
            maps[x]=y,mat,tau6
        y,mat,tau6=maps[x]
        nc,a,_,_,kt,tt,n=lbs[0]
        h6=np.array(a)@ib0n
        th6=h6+tt*tau6
        kh6=3*h6+kt*tau6
        out[y,tuple(int(v) for v in np.r_[th6,kh6]@mat%24),1]=lbs[0]
    return out


if __name__=='__main__':
    keys,oldkeys,old_labels=compare()
    canonical_old=peeled_single(old_labels)
    assert set(keys)==set(canonical_old)
    print('all 256 multi keys occur in peeled single-line census',flush=True)
    cls=orbit_reduce(keys,oldkeys)
    assert len(cls)==12
    assert Counter((n,old) for n,old,cs in cls)=={
        (24,True):9,(24,False):1,(8,True):1,(8,False):1}
    new=[decode(cs[0]) for n,old,cs in cls if not old]
    assert new==[((2,1,5,4,2,1),(0,0,0,1,0,0)),
                 ((0,4,0,2,0,3),(0,0,0,1,0,0))]
    print('decoded two apparent new classes',new,flush=True)
