"""Odd nonseparating Wilson phase classes and transverse theta² revisit."""
from collections import Counter, defaultdict
from functools import cache
from itertools import product

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import central, extra_symmetries, gamma_map, setup
from opus_b46_even_full_inventory import ints
from opus_b46_wilson_odd_even import b46


@cache
def odd_phases():
    m,_,o,G,co,M,_,_=setup(0)
    K=co*sp.diag(m.element**3,sp.eye(6))*M
    ker=b46.nullspace_mod((o.A-sp.eye(28)).T.col_join((K-sp.eye(28)).T).tolist(),3)
    assert len(ker)==8
    B=np.array(list(product(range(3),repeat=8)),dtype=np.int64)@np.array(ker)%3
    G0=ints(G)
    norms=np.einsum('ij,jk,ik->i',B,G0,B)%6
    phase=B@ints(G*o.I.basis.T)%3
    zero=B[(norms==0)&np.all(phase==0,axis=1)]
    assert len(zero)==243
    # Unlike a fixed-I screen, test the actual original root vectors.
    rv=b46.root_vectors(m,o)
    roots=[]
    for q,v in rv.items():
        ln=next(j for j,ll in enumerate(b46.lines(o))
                if all(q[i]==0 for i in range(6) if i not in ll))
        roots.append((ln,q,v[0]))
    keep=zero@ints(G*sp.Matrix.vstack(*[v for ln,q,v in roots]).T)%3==0
    patterns=Counter(tuple(sum(bool(k) for k,(ln,q,v) in zip(row,roots,strict=True) if ln==j)
                           for j in (1,2)) for row in keep)
    assert patterns=={(0,0):108,(0,6):54,(6,0):54,(6,6):27}
    print('nonseparating phase root counts',patterns,flush=True)
    # Choose colour line 1 and inherited weak root -e2. The colour/weak
    # interchange and root Weyl equivalence are already established.
    ids=[j for j,(ln,q,v) in enumerate(roots) if ln==1 or
         q==(0,0,-1,0,0,0)]
    good=zero[np.all(keep[:,ids],axis=1)]
    assert any(not np.any(v) for v in good)
    assert len(good)==27
    S={tuple(v) for v in good}
    assert all(tuple((np.array(u)+np.array(v))%3) in S for u in S for v in S)
    phase_set={min(tuple(v),tuple((-v)%3)) for v in good}
    assert len(phase_set)==14
    return phase_set,patterns


def phase_orbits():
    phases,_=odd_phases()
    _,_,o,G,_,_,_,_=setup(0)
    W=central()
    maps=[]
    for block in (2,4):
        for w in W:
            blocks=[sp.eye(4)]*6
            blocks[block]=blocks[block+1]=w
            maps.append(gamma_map(0,0,sp.diag(*blocks)))
    maps+=extra_symmetries()
    maps.append(-sp.eye(28))
    # Preserve the selected colour and weak root in this scan.
    good=[]
    for R in maps:
        U=o.I.basis*R*G*o.I.basis.T*o.I.Ginv
        assert U*o.I.basis==o.I.basis*R
        q=sp.Matrix([[0,0,-1,0,0,0]])*U.inv().T
        if q not in (sp.Matrix([[0,0,-1,0,0,0]]),sp.Matrix([[0,0,1,0,0,0]])):
            continue
        if any(U[i,j] for i in (1,4) for j in range(6) if j not in (1,4)):
            continue
        good.append(ints(R))
    adj=defaultdict(set)
    for v in phases:
        for R in good:
            z=np.array(v)@R%3
            k=min(tuple(z),tuple((-z)%3))
            assert k in phases
            adj[v].add(k)
            adj[k].add(v)
    todo=set(phases)
    cls=[]
    while todo:
        v=next(iter(todo))
        stack=[v]
        comp={v}
        while stack:
            for k in adj[stack.pop()]:
                if k not in comp:
                    comp.add(k)
                    stack.append(k)
        todo-=comp
        cls.append(sorted(comp))
    cls.sort(key=lambda c:c[0])
    assert Counter(map(len,cls))=={1:3,2:1,3:1,6:1}
    print('phases incl trivial up to sign',len(phases),'proper phase orbits',len(cls),
          Counter(map(len,cls)),flush=True)
    for c in cls:
        print('rep',tuple(int(v) for v in c[0]),'size',len(c),flush=True)
    return cls


@cache
def odd_geometry(B):
    from opus_b46_wilson_odd_even import a21, fixed
    m,_,o,G,co,M,_,_=setup(0)
    bb=sp.Matrix([B])
    P=a21.wilson_basis(G,bb/3,3)
    pi=P.inv()
    T=P*o.A*pi
    K=P*co*sp.diag(m.element**3,sp.eye(6))*M*pi
    assert all(v.is_Integer for v in T) and all(v.is_Integer for v in K)
    assert T*K==K*T and T**6==K**2==sp.eye(28)
    assert all(v.is_Integer for v in o.I.basis*pi)
    if any(B):
        # Prefer pure-left representative of quantum phase if it exists.
        ll=b46.left_lattice(o)
        row=next((ll.row(i) for i in range(ll.rows) if (bb*G*ll.row(i).T)[0]%3),None)
        if row is None:
            row=next(sp.eye(28).row(i) for i in range(28) if (bb*G)[i]%3)
        tau=row*int((bb*G*row.T)[0]%3)
        assert (bb*G*tau.T)[0]%3==1
    else:
        tau=sp.zeros(1,28)
    # Only the four generator traces needed in theta² projection:
    # common C3 and the three cyclic parents.
    gs=((1,0),(1,1),(2,1),(2,0))
    mats=[]
    dets=[]
    for j,e in gs:
        L=fixed(T**j*K**e)*P
        mat=G*L.T
        mats.append(((j+3*e)*mat).col_join(j*mat))
        dets.append(abs((L*G*L.T).det()))
    res=ints(3*sp.Matrix.hstack(*mats))
    return P,tau,res,tuple(int(v) for v in dets)


def signatures(B):
    m,shifts,o,G,co,M,ib0,g1=setup(0)
    from opus_b46_multi_even import base_data
    AA,cos,ib0n,fam=base_data()
    P,tau,res,dets=odd_geometry(B)
    # h=a*b/6, quantum t*tau; evaluate mod 18.
    mat=ib0n@res[:28]
    nu=6*ints(tau).ravel()@res[28:]
    vals,ids,back,counts=np.unique((AA@mat)%18,axis=0,return_index=True,
                                   return_inverse=True,return_counts=True)
    assert np.array_equal(cos,cos[ids][back])
    keys=defaultdict(list)
    for i,n in zip(ids,counts,strict=True):
        a=AA[i]
        for t in (range(3) if any(B) else range(1)):
            ph=tuple(int(v) for v in (a@mat+t*nu)%18)
            keys[ph].append((tuple(int(v) for v in a),int(cos[i]),t,int(n)))
    assert len(vals)==len(keys)==32
    assert dets==(1728,972,1296,729)
    print('odd geometry',B,'fixed dets',dets,'h signatures',len(vals),
          'theta2 signatures',len(keys),'weights',Counter(sum(x[-1] for x in z)
                                                          for z in keys.values()),flush=True)
    return keys


def signature_census():
    cls=phase_orbits()
    result=[]
    for c in cls:
        B=tuple(int(v) for v in c[0])
        result.append((B,len(c),signatures(B)))
    return result


def fixed_certificate():
    from opus_b46_wilson_odd_even import a21, fixed
    m,_,o,G,co,M,_,_=setup(0)
    K=co*sp.diag(m.element**3,sp.eye(6))*M
    gs=[(j,e) for j,e in product(range(6),range(2)) if j or e]
    def canonical(L):
        return a21._hnf_rows((3*L).applyfunc(int))/3
    def proj(L):
        z=36*L*G*o.I.basis.T*o.I.Ginv
        assert all(v.is_Integer for v in z)
        return a21._hnf_rows(z.applyfunc(int))
    lat={g:fixed(o.A**g[0]*K**g[1]) for g in gs}
    old={g:canonical(L) for g,L in lat.items()}
    J={g:proj(L) for g,L in lat.items()}
    phases,_=odd_phases()
    for B in phases:
        B=tuple(int(v) for v in B)
        P,tau,_,_=odd_geometry(B)
        for j,e in gs:
            L=fixed(P*o.A**j*K**e*P.inv())*P
            if j in (1,2,4,5):
                assert canonical(L)==old[j,e]
            else:
                assert proj(L)==J[j,e]
    print('all 14 signed representatives: eight fixed lattices unchanged, '
          'three order-two projections unchanged',flush=True)
    return lat,J


if __name__=='__main__':
    data=signature_census()
    assert sum(len(k) for B,n,k in data)==192
    fixed_certificate()
