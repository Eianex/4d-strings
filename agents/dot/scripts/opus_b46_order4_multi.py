"""Groups of exponent four: one primitive Z4 and independent Z2 lines."""
from collections import Counter, defaultdict, deque
from functools import cache
from itertools import combinations, product

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import cyclic_restriction, setup
from opus_b46_even_full_inventory import ints
from opus_b46_multi_even import base_data, span
from opus_b46_multi_reduce import canonical, peel
from opus_b46_order4 import geometry, reflect, shifts4
from opus_b46_wilson_odd_even import a21, fixed


def group4():
    # W[2] contains the double of the primitive generator and at most
    # two independent directions. Work in Z4^3 inside original I.
    V=[tuple(int(i==j) for i in range(6)) for j in (0,3,5)]
    vs=sorted(span(V)-{(0,)*6})
    seen=set()
    counts=Counter()
    for x,_,_ in shifts4():
        d=tuple(v%2 for v in x)
        for r in (1,2):
            for Y in combinations(vs,r):
                if len(span((d,*Y)))!=2**(r+1):
                    continue
                W=frozenset(tuple(v) for v in
                            np.array(list(product(range(4),*[range(2)]*r)))
                            @ np.array((x,*[tuple(2*z for z in y) for y in Y]))%4)
                if W in seen:
                    continue
                seen.add(W)
                counts[r]+=1
                yield x,Y
    assert counts=={1:18,2:3}
    print('exponent4 group types Z4 x Z2^r',counts,flush=True)


def matrices(x,Y):
    _,_,o,G,_,_,_,_=setup(0)
    B=sp.Matrix([x,*Y])*o.I.basis
    n=(4,*[2]*len(Y))
    A=sp.diag(*[sp.Rational(1,v) for v in n])*B
    ga=A*G*A.T
    r=len(n)
    pairs=list(combinations(range(r),2))
    choices=[]
    for i,j in pairs:
        assert (4*ga[i,j]).is_Integer
        vs=[]
        for c in range(0,4,4//n[i]):
            d=(int(4*ga[i,j])-c)%4
            if d%(4//n[j])==0:
                vs.append((c,d))
        assert len(vs)==2
        choices.append(vs)
    for cv in product(*choices):
        C=sp.diag(*[int(2*ga[i,i])%4 for i in range(r)])
        assert all((n[i]*C[i,i])%4==0 for i in range(r))
        for (i,j),(c,d) in zip(pairs,cv,strict=True):
            C[i,j],C[j,i]=c,d
        yield B,A,n,C


def right_inverse(J,n):
    r=len(n)
    zero=(0,)*r
    J=np.array(J,dtype=np.int64)
    nn=np.array(n,dtype=np.int64)
    tab={zero:np.zeros(28,dtype=np.int64)}
    queue=deque([zero])
    eye=np.eye(28,dtype=np.int64)
    while queue:
        v=queue.popleft()
        for i in range(28):
            z=tuple((np.array(v)+J[:,i])%nn)
            if z not in tab:
                tab[z]=tab[v]+eye[i]
                queue.append(z)
    assert len(tab)==int(np.prod(nn))
    R=sp.Matrix([tab[tuple(int(i==j) for i in range(r))].tolist() for j in range(r)])
    assert np.array_equal(J@ints(R.T)%nn[:,None],np.eye(r,dtype=int))
    return R


def fold(B,A,n,C,G):
    J=ints(B*G)%np.array(n)[:,None]
    R=right_inverse(J,n)
    ker=sp.eye(28)-sp.Matrix(J.T.tolist())*R
    assert np.all(ints(B*G*ker.T)%np.array(n)[:,None]==0)
    old=sp.Matrix.vstack(ker,sp.diag(*n)*R)
    lifts=A-C.T*sp.diag(*[sp.Rational(v,4) for v in n])*R
    rows=old.col_join(lifts)
    assert all(v.is_Integer for v in 4*rows)
    P=a21._hnf_rows((4*rows).applyfunc(int))/4
    gram=P*G*P.T
    assert abs(gram.det())==1 and all(v.is_Integer for v in gram)
    assert all(gram[i,i]%2==0 for i in range(28))
    return P,R


def canonical4(P):
    assert all(v.is_Integer for v in 4*P)
    return a21._hnf_rows((4*P).applyfunc(int))/4


@cache
def geometry_multi(x,Y,cf):
    m,_,o,G,co,M,_,_=setup(0)
    B=sp.Matrix([x,*Y])*o.I.basis
    n=(4,*[2]*len(Y))
    A=sp.diag(*[sp.Rational(1,v) for v in n])*B
    C=sp.Matrix(len(n),len(n),cf)
    P,R=fold(B,A,n,C,G)
    T=P*o.A*P.inv()
    K=P*co*sp.diag(m.element**3,sp.eye(6))*M*P.inv()
    assert all(v.is_Integer for v in T) and all(v.is_Integer for v in K)
    cols=[]
    for j,e in product(range(6),range(2)):
        if j or e:
            L=fixed(T**j*K**e)*P
            D=G*L.T
            cols.append((j*D).col_join(e*D))
    res=ints(4*sp.Matrix.hstack(*cols))
    return P,R,res,B,n


@cache
def class_lookup():
    _,_,o,G,_,_,_,_=setup(0)
    # Any residue of a commuting exponent-four fold lies in I/4I for
    # the reduction here; test directly, don't assume a class is fixed.
    xs=list(product(range(4),repeat=6))
    return {tuple(v):x for x,v in zip(xs,np.array(xs)@ints(o.I.basis)%4,strict=True)}


def residue4(P):
    tab=class_lookup()
    rows=[tab[tuple(v)] for v in ints(4*P)%4]
    seen={(0,)*6}
    for x in rows:
        if x not in seen:
            seen={tuple((np.array(u)+k*np.array(x))%4) for u in seen for k in range(4)}
    return frozenset(seen)


def peel4(P):
    _,_,o,G,_,_,_,_=setup(0)
    S=sp.eye(28)
    hist=[]
    cur=P
    while True:
        W=residue4(cur)
        if all(all(v%2==0 for v in x) for x in W):
            z,T,hs=peel(canonical(cur))
            return z,S*T,hist+hs
        if len(W)==4:
            x=min(v for v in W if any(z%2 for z in v))
            target=geometry(x)[0]
            assert canonical4(cur)==canonical4(target)
            z,T=reflect(x)
            return z,S*T,hist+[x]
        # An order-two abelian direction gives a norm-four reflection.
        choices=[v for v in sorted(W) if any(v) and all(z%2==0 for z in v)
                 and all(v[j]==0 for j in (1,2,3,4))]
        assert choices
        b=sp.Matrix([[v//2 for v in choices[0]]])*o.I.basis
        assert (b*G*b.T)[0]==4
        Q=sp.eye(28)-G*b.T*b/2
        assert Q*Q==sp.eye(28) and Q*o.A==o.A*Q
        assert Q*o.gram_l*Q.T==o.gram_l and Q*o.gram_r*Q.T==o.gram_r
        cur=canonical4(cur*Q)
        assert len(residue4(cur))==len(W)//2
        S=S*Q
        hist.append(choices[0])


def compare(prior):
    _,_,o,G,_,_,ib0,_=setup(0)
    AA,cos,ib0n,_=base_data()
    out=defaultdict(list)
    stat=Counter()
    for x,Y in group4():
        for B,_A,n,C in matrices(x,Y):
            cf=tuple(int(v) for v in C)
            P,R,res,B,n=geometry_multi(x,Y,cf)
            z,S,hist=peel4(P)
            target=a21.wilson_basis(G,sp.Matrix([z])*o.I.basis/2,2)
            assert all(v.is_Integer for v in P*S*target.inv())
            assert abs((P*S*target.inv()).det())==1
            qmat=ints(192*sp.diag(S,S)*cyclic_restriction(z)/6)
            hmat=np.hstack((ib0n,3*ib0n))@res
            hh=(AA@ints(ib0*G*B.row(0).T)).ravel()
            assert np.all(hh%2==0)
            parity=hh//2%2
            vals,ids,back,nn=np.unique(np.column_stack(((AA@hmat)%24,parity)),
                                       axis=0,return_index=True,return_inverse=True,
                                       return_counts=True)
            assert np.array_equal(cos,cos[ids][back])
            rn=ints(R)
            counts=Counter()
            for ii,w in zip(ids,nn,strict=True):
                a=AA[ii]
                h6=a@ib0n
                par=int(parity[ii])
                tors=list(product((par,par+2),*[range(2)]*len(Y)))
                for kt,tt in product(tors,repeat=2):
                    u=np.r_[h6+6*np.array(tt)@rn,3*h6+6*np.array(kt)@rn]
                    ph=tuple(int(v) for v in u@qmat%192)
                    k=(z,ph,1)
                    out[k].append((x,Y,cf,tuple(int(v) for v in a),kt,tt,int(w)))
                    counts[k in prior]+=int(w)
            stat[len(Y),sum(z),len(vals)]+=1
            print('multi order4',x,Y,cf,'reduced',z,'steps',len(hist),
                  'keys',len(vals),'old/new label weights',counts,flush=True)
    assert len(out)==256 and not (out.keys()-prior)
    assert sum(v[-1] for lbs in out.values() for v in lbs)==29196288
    print('multi order4 stats',stat,'keys',len(out),'new',len(out.keys()-prior),
          'weight',sum(v[-1] for lbs in out.values() for v in lbs),flush=True)
    return out


if __name__=='__main__':
    from opus_b46_order4 import key_census, reduce4
    keys,old=reduce4(key_census())
    prior={(x,tuple(2*v for v in ph),c) for x,ph,c in (keys.keys()|old.keys())}
    out=compare(prior)
    assert set(out)=={(x,tuple(2*v for v in ph),c) for x,ph,c in keys}
