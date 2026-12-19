"""Order-eight primitive Wilson lines in the inherited B46 colour/weak frame."""
import pickle
from collections import Counter, defaultdict
from functools import cache
from itertools import product

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_even_full_inventory import ints
from opus_b46_higher_geometry import phases, shortest, to6
from opus_b46_multi_even import base_data
from opus_b46_wilson_odd_even import a21, b46, fixed


@cache
def geo(x,n):
    m,_,o,G,co,M,_,_=setup(0)
    B=sp.Matrix([x])*o.I.basis
    P=a21.wilson_basis(G,B/n,n)
    pi=P.inv()
    T=P*o.A*pi
    K=P*co*sp.diag(m.element**3,sp.eye(6))*M*pi
    assert all(v.is_Integer for v in T) and all(v.is_Integer for v in K)
    assert T*K==K*T and T**6==K**2==sp.eye(28)
    lat={}
    cols=[]
    for j,e in product(range(6),range(2)):
        if j or e:
            L=fixed(T**j*K**e)*P
            lat[j,e]=L
            D=G*L.T
            cols.append((j*D).col_join(e*D))
    res=sp.Matrix.hstack(*cols)
    gg=B*G
    tau=None
    if n==8:
        i=next(i for i,v in enumerate(gg) if v%2)
        tau=pow(int(gg[i]),-1,n)*sp.eye(28).row(i)
        assert (B*G*tau.T)[0]%n==1
    if n==8:
        assert all(v.is_Integer for v in 4*o.I.basis*pi)
    ib=lat[1,0]
    return P,tau,res,lat,int(abs((ib*G*ib.T).det()))


@cache
def family_shells8():
    m,shifts,o,G,co,M,ib0,g1=setup(0)
    gi=ints(12*o.I.Ginv)
    weak=sp.Matrix([[0,0,-1,0,0,0]])
    cor=ints(6*o.I.Ginv*weak.T).ravel()
    lines=b46.lines(o)
    _,_,_,fam=base_data()
    rows=[]
    for nc,(_,a) in enumerate(shifts):
        h=sp.Matrix([a])*ib0/6
        anti=sorted({tuple(4*v for v in row[list(lines[1])]) for row in fam[nc][1]})
        assert len(anti)==3
        sub=[]
        for j,budget in ((2,sp.Rational(2,3)),(5,sp.Rational(1,3))):
            q0=ints(12*j*h*G*o.I.basis.T).ravel()%3
            vals=[]
            for ln in lines:
                vv=np.array(anti if ln==lines[1] else list(product(range(-20,21),repeat=2)))
                g2=gi[np.ix_(ln,ln)]
                n2=np.einsum('ij,jk,ik->i',vv,g2,vv)
                vals.append(vv[(n2<=int(1728*budget))&np.all(vv%3==q0[list(ln)],axis=1)])
            out=[]
            for pp in product(*vals):
                q=np.zeros(6,dtype=np.int64)
                for ln,v in zip(lines,pp,strict=True):
                    q[list(ln)]=v
                if q@gi@q<=1728*budget and q@cor==0:
                    out.append(q)
            sub.append(np.array(out,dtype=np.int64).reshape(-1,6))
        rows.append(sub)
    return rows


def labels8():
    _,_,o,G,_,_,ib0,_=setup(0)
    AA,cos,ib0n,_=base_data()
    shells=family_shells8()
    counts=Counter()
    keys={}
    for x3,_y,k in phases(8):
        x=to6(x3)
        P,tau,res,lat,det=geo(x,8)
        res8=ints(8*res)
        mat=np.hstack((ib0n,3*ib0n))@res8
        B=sp.Matrix([x])*o.I.basis
        hh=(AA@ints(ib0*G*B.T)).ravel()
        assert np.all(hh%2==0)
        par=hh//2%4
        sig=np.column_stack(((AA@mat)%48,par))
        vals,ids,back,nn=np.unique(sig,axis=0,return_index=True,return_inverse=True,return_counts=True)
        assert np.array_equal(cos,cos[ids][back])
        rn=ints(tau).ravel()
        qmat=[]
        for g in ((2,0),(2,1)):
            D=G*lat[g].T
            Q=o.I.Ginv*o.I.basis*D/12
            H=ib0*D/6
            N=tau*D
            den=int(sp.ilcm(*[v.q for v in list(Q)+list(H)+list(N)]))
            qmat.append((den,ints(den*Q),ints(den*H),ints(den*N).ravel()))
        stat=Counter()
        for ii,n in zip(ids,nn,strict=True):
            a=AA[ii]
            nc=int(cos[ii])
            h6=a@ib0n
            tt0=int(par[ii])
            kt0=(-tt0)%4
            assert (int(hh[ii])+6*tt0)%8==0 and (int(hh[ii])+2*kt0)%8==0
            for kt,tt in product((kt0,kt0+4),(tt0,tt0+4)):
                ns=[]
                for e,(q,mm) in enumerate(zip(shells[nc],qmat,strict=True)):
                    den,Q,H,N=mm
                    z=q@Q-(2+3*e)*(a@H)-(2*tt+e*kt)*N
                    ss=q[np.all(z%den==0,axis=1)]
                    sl=Counter(tuple(row[j] for j in (0,2,3,5)) for row in ss)
                    assert all(v==3 for v in sl.values())
                    ns.append(len(sl))
                stat[tuple(ns)]+=int(n)
                u=np.r_[h6+6*tt*rn,3*h6+6*kt*rn]
                key=x,tuple(int(v) for v in u@res8%48)
                rec=(x,tuple(int(v) for v in a),kt,tt,tuple(ns),int(n))
                if key in keys:
                    old=keys[key]
                    assert old[4]==rec[4]
                    rec=(*old[:5],old[5]+int(n))
                keys[key]=rec
        counts.update({(k,det,*z):v for z,v in stat.items()})
        print('order8',x,k,det,'h keys',len(vals),'windows',stat,flush=True)
    assert sum(counts.values())==48*13824*4
    assert len(keys)==3072
    print('counts',counts,'cyclic keys',len(keys),flush=True)
    return keys


@cache
def exceptional_isometry(z,n):
    """Use the norm-four basis of the fixed lattice when norm descent cycles."""
    from strings4d.front_b43 import _vecs_of_norm
    _,_,o,G,_,_,_,_=setup(0)
    P,_,_,lat,det=geo(z,n)
    W=lat[1,0]
    H=W*G*W.T
    assert det==1728
    roots=[sp.Matrix([v])*W for v in _vecs_of_norm(H,4)]
    assert len(roots)==18
    ib=o.I.basis
    gram=sp.Matrix(o.I.G)
    lines=b46.lines(o)
    color=ib[list(lines[1]),:]
    weak=6*sp.Matrix([[0,0,-1,0,0,0]])*o.I.Ginv*ib
    assert (weak*G*weak.T)[0]==12
    opts=[]
    for j in (0,2):
        ln=lines[j]
        pairs=[]
        for u,v in product(roots,repeat=2):
            if (u*G*v.T)[0]!=gram[ln[0],ln[1]]:
                continue
            pair=u.col_join(v)
            if pair*G*color.T!=sp.zeros(2):
                continue
            if j==2:
                q=weak*G*ib.T*o.I.Ginv
                if q[:,list(ln)]*pair!=weak:
                    continue
            pairs.append(pair)
        opts.append(pairs)
    N=sp.eye(28)-G*ib.T*o.I.Ginv*ib
    for p,q in product(*opts):
        if p*G*q.T!=sp.zeros(2):
            continue
        B=sp.zeros(6,28)
        for ln,mat in zip(lines,(p,color,q),strict=True):
            for i,ix in enumerate(ln):
                B[ix,:]=mat.row(i)
        assert B*G*B.T==gram
        S=N+G*B.T*o.I.Ginv*ib
        assert S*o.gram_l*S.T==o.gram_l and S*o.gram_r*S.T==o.gram_r
        if all(v.is_Integer for v in P*S):
            assert abs((P*S).det())==1
            assert color*S==color and weak*S==weak
            print('exceptional fixed basis isometry',z,n,'to original lattice',flush=True)
            return S
    raise AssertionError('no fixing isometry')


@cache
def descent(x):
    m,_,o,G,co,M,_,_=setup(0)
    P=geo(x,8)[0]
    S=sp.eye(28)
    n=8
    v=(x[0],x[3],x[5])
    path=[8]
    while n>2:
        q,y=shortest(v,n)
        k=4*q//(2*n)
        if k>=n:
            break
        B=sp.Matrix([to6(y)])*o.I.basis
        Q=sp.eye(28)-G*B.T*B/(n*k)
        v=tuple(t%k for t in y)
        dest=geo(to6(v),k)[0]
        U=P*S*Q*dest.inv()
        assert all(t.is_Integer for t in U) and abs(U.det())==1
        S=S*Q
        n=k
        path.append(n)
    if n>2:
        S=S*exceptional_isometry(to6(v),n)
        v=(0,0,0)
        n=1
        path.append(1)
    if n<=2:
        from opus_b46_multi_reduce import canonical, peel
        z,R,extra=peel(canonical(P*S))
        S=S*R
        v=(z[0],z[3],z[5])
        n=2
        path+=list(extra)
    assert S*o.gram_l*S.T==o.gram_l and S*o.gram_r*S.T==o.gram_r
    K=co*sp.diag(m.element**3,sp.eye(6))*M
    assert S*o.A==o.A*S and S*K==K*S
    z=to6(v)
    assert all(t.is_Integer for t in P*S*geo(z,n)[0].inv())
    return z,n,S,tuple(path)


@cache
def reduced_map(x):
    z,n,S,path=descent(x)
    mat=ints(96*sp.diag(S,S)*geo(z,n)[2]/6)
    return z,n,mat,path


def reduced(keys):
    _,_,_,_,_,_,ib0,_=setup(0)
    ib=ints(ib0)
    out=defaultdict(list)
    for rec in keys.values():
        x,a,kt,tt,ns,w=rec
        z,n,mat,_path=reduced_map(x)
        q=np.array(a)@ib
        tau=ints(geo(x,8)[1]).ravel()
        u=np.r_[q+6*tt*tau,3*q+6*kt*tau]
        key=(z,n,tuple(int(v) for v in u@mat%96))
        out[key].append(rec)
    assert len(out)==400
    assert Counter((k[1],sum(k[0])) for k in out)=={(2,0):64,(2,2):224,(2,3):112}
    print('descended keys',len(out),'geometries',Counter((k[1],k[0]) for k in out),flush=True)
    return out


if __name__=='__main__':
    data=labels8()
    with open('/tmp/b46-order8-raw.pkl','wb') as f:
        pickle.dump(data,f)
    out=reduced(data)
    with open('/tmp/b46-order8-reduced.pkl','wb') as f:
        pickle.dump(out,f)
