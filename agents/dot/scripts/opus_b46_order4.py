"""One primitive order-four Wilson line, inherited colour/weak B46."""
from collections import Counter, defaultdict
from functools import cache
from itertools import product

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_even_full_inventory import ints
from opus_b46_multi_even import base_data, symmetries
from opus_b46_wilson_odd_even import a21, b46, fixed, zc


def shifts4():
    _,_,o,G,_,_,_,_=setup(0)
    # Mod 2 kernel is I/2I; induction gives mod 2^s kernel I/2^s I.
    # Proof: subtract a fixed I representative mod2 and divide by two.
    gram=sp.Matrix(o.I.G)
    out=[]
    for a,c,d in product(range(4),repeat=3):
        x=(a,0,0,c,0,d)
        if not any(v%2 for v in x):
            continue
        B=sp.Matrix([x])*o.I.basis
        if (B*G*B.T)[0]%8:
            continue
        assert c%2 and (a%2 or d%2)
        xr=tuple((-v)%4 for v in x)
        if x>xr:
            continue
        # Find shortest representative within the same mod-four I class.
        opts=[]
        for u,v,w in product(range(-1,2),repeat=3):
            y=(a+4*u,0,0,c+4*v,0,d+4*w)
            yy=sp.Matrix([y])
            opts.append(((yy*gram*yy.T)[0],y))
        norm,y=min(opts)
        out.append((x,y,int(norm)))
    assert len(out)==12 and Counter(n for x,y,n in out)=={8:6,16:6}
    return out


@cache
def geometry(x):
    m,_,o,G,co,M,_,_=setup(0)
    B=sp.Matrix([x])*o.I.basis
    P=a21.wilson_basis(G,B/4,4)
    pi=P.inv()
    T=P*o.A*pi
    K=P*co*sp.diag(m.element**3,sp.eye(6))*M*pi
    assert all(v.is_Integer for v in T) and all(v.is_Integer for v in K)
    assert T*K==K*T and T**6==K**2==sp.eye(28)
    assert all(v.is_Integer for v in 2*o.I.basis*pi)
    # Order-4 quantum phase representative; t_theta,t_k allowed 0,2.
    gg=B*G
    row=next(sp.eye(28).row(i) for i in range(28) if gg[i]%2)
    tau=int(gg[list(row).index(1)])%4*row
    assert (B*G*tau.T)[0]%4==1
    lat={}
    cols=[]
    for j,e in product(range(6),range(2)):
        if j or e:
            L=fixed(T**j*K**e)*P
            lat[j,e]=L
            D=G*L.T
            cols.append((j*D).col_join(e*D))
    res=ints(4*sp.Matrix.hstack(*cols))
    ib=lat[1,0]
    det=int(abs((ib*G*ib.T).det()))
    return P,tau,res,lat,det


@cache
def family_shells():
    m,shifts,o,G,co,M,ib0,g1=setup(0)
    AA,cos,ib0n,fam=base_data()
    gram=sp.Matrix(o.I.G)
    gi=ints(12*gram.inv())
    weak=sp.Matrix([[0,0,-1,0,0,0]])
    cor=ints(6*gram.inv()*weak.T).ravel()
    lines=b46.lines(o)
    # Extract the anti-triplet colour weights from previous exact shells;
    # q label in the old frame is scaled by 3 in base_data.
    rows=[]
    for nc,(_,a) in enumerate(shifts):
        h=sp.Matrix([a])*ib0/6
        anti=sorted({tuple(2*v for v in row[list(lines[1])])
                     for row in fam[nc][1]})
        assert len(anti)==3
        sub=[]
        for j,budget in ((2,sp.Rational(2,3)),(5,sp.Rational(1,3))):
            q0=ints(6*j*h*G*o.I.basis.T).ravel()%3
            # q6 = 6 q; 12 G_I^-1 integral. |q6_i| <= 6 sqrt(4*2/3)<10.
            vals=[]
            for ln in lines:
                if ln==lines[1]:
                    vv=np.array(anti,dtype=np.int64)
                else:
                    vv=np.array(list(product(range(-10,11),repeat=2)),dtype=np.int64)
                g2=gi[np.ix_(ln,ln)]
                n2=np.einsum('ij,jk,ik->i',vv,g2,vv)
                vals.append(vv[(n2<=int(432*budget))&
                               np.all(vv%3==q0[list(ln)],axis=1)])
            out=[]
            for pp in product(*vals):
                q=np.zeros(6,dtype=np.int64)
                for ln,v in zip(lines,pp,strict=True):
                    q[list(ln)]=v
                if q@gi@q<=432*budget and q@cor==0:
                    out.append(q)
            sub.append(np.array(out,dtype=np.int64).reshape(-1,6))
        rows.append(sub)
    return rows


def key_census():
    m,_,o,G,co,M,ib0,g1=setup(0)
    AA,cos,ib0n,_=base_data()
    shells=family_shells()
    counts=Counter()
    keys=defaultdict(list)
    types=Counter()
    for x,_y,norm in shifts4():
        P,tau,res,lat,det=geometry(x)
        mat=np.hstack((ib0n,3*ib0n))@res
        B=sp.Matrix([x])*o.I.basis
        hh=(AA@ints(ib0*G*B.T)).ravel()
        assert np.all(hh%2==0)
        parity=hh//2%2
        # The original 6h may have nontrivial quantum sign after folding.
        # theta^6 and k^2 require the torsion indices to have this parity.
        sig=np.column_stack(((AA@mat)%24,parity))
        vals,ids,back,nn=np.unique(sig,axis=0,return_index=True,
                                   return_inverse=True,return_counts=True)
        assert np.array_equal(cos,cos[ids][back])
        rn=ints(tau).ravel()
        qmat=[]
        for g in ((2,0),(2,1)):
            D=G*lat[g].T
            Q=o.I.Ginv*o.I.basis*D/6
            H=ib0*D/6
            N=tau*D
            den=int(sp.ilcm(*[v.q for v in list(Q)+list(H)+list(N)]))
            qmat.append((den,ints(den*Q),ints(den*H),ints(den*N).ravel()))
        stat=Counter()
        for ii,n in zip(ids,nn,strict=True):
            a=AA[ii]
            nc=int(cos[ii])
            h6=a@ib0n
            par=int(parity[ii])
            for kt in (par,par+2):
                ns=[]
                for e,(q,mm) in enumerate(zip(shells[nc],qmat,strict=True)):
                    den,Q,H,N=mm
                    z=q@Q-(2+3*e)*(a@H)-(2*par+e*kt)*N
                    ss=q[np.all(z%den==0,axis=1)]
                    sl=Counter(tuple(row[j] for j in (0,2,3,5)) for row in ss)
                    assert all(v==3 for v in sl.values())
                    ns.append(len(sl))
                stat[tuple(ns)]+=int(n)
                for tt in (par,par+2):
                    u=np.r_[h6+6*tt*rn,3*h6+6*kt*rn]
                    ph=tuple(int(v) for v in u@res%24)
                    keys[x,ph].append((tuple(int(v) for v in a),kt,tt,tuple(ns),int(n)))
        counts.update({(norm,*k):v for k,v in stat.items()})
        types[norm,det,len(vals)]+=1
        print('order4',x,'shortest norm',norm,'det',det,'h keys',len(vals),
              'windows',stat,flush=True)
    assert types=={(8,1728,64):6,(16,432,64):6}
    assert counts=={(8,0,1):124416,(8,0,0):41472,
                    (16,0,0):82944,(16,0,1):41472,(16,0,2):41472}
    assert len(keys)==768
    print('types',types,'windows',counts,'keys',len(keys),flush=True)
    return keys


@cache
def reflect(x):
    from opus_b46_multi_reduce import canonical
    m,_,o,G,co,M,_,_=setup(0)
    y,norm=next((y,n) for xx,y,n in shifts4() if x==xx)
    B=sp.Matrix([y])*o.I.basis
    assert (B*G*B.T)[0]==norm
    S=sp.eye(28)-2*G*B.T*B/norm
    assert S*S==sp.eye(28)
    assert S*o.gram_l*S.T==o.gram_l and S*o.gram_r*S.T==o.gram_r
    K=co*sp.diag(m.element**3,sp.eye(6))*M
    assert S*o.A==o.A*S and S*K==K*S
    z=(0,)*6 if norm==8 else tuple(v%2 for v in x)
    target=a21.wilson_basis(G,sp.Matrix([z])*o.I.basis/2,2)
    P=geometry(x)[0]
    assert all(v.is_Integer for v in P*S*target.inv())
    assert abs((P*S*target.inv()).det())==1
    assert canonical(P*S)==canonical(target)
    return z,S


def reduce4(keys):
    from opus_b46_even_equivalence import cyclic_restriction
    from opus_b46_even_full_inventory import all_labels
    from opus_b46_multi_reduce import peeled_single
    old=peeled_single(all_labels(True))
    # Uniform phase units of 1/96 for exact comparison.
    oldkeys={(x,tuple(4*v for v in ph),col):lb for (x,ph,col),lb in old.items()}
    _,_,o,G,_,_,ib0,_=setup(0)
    ib0n=ints(ib0)
    out=defaultdict(list)
    stat=Counter()
    mats={}
    for (x,_),lbs in keys.items():
        a,kt,tt,ns,n=lbs[0]
        if x not in mats:
            z,S=reflect(x)
            mat=96*sp.diag(S,S)*cyclic_restriction(z)/6
            assert all(v.is_Integer for v in mat)
            mats[x]=z,ints(mat)
        z,m=mats[x]
        h6=np.array(a)@ib0n
        rn=ints(geometry(x)[1]).ravel()
        u=np.r_[h6+6*tt*rn,3*h6+6*kt*rn]
        key=(z,tuple(int(v) for v in u@m%96),1)
        out[key].append((x,a,kt,tt,ns,sum(v[-1] for v in lbs)))
        stat[key in oldkeys,z[3],sum(ns)>=2]+=sum(v[-1] for v in lbs)
    assert len(out)==256 and len(out.keys()&oldkeys)==112
    print('order4 reflected keys',len(out),'old',len(out.keys()&oldkeys),
          'new',len(out.keys()-oldkeys),'label weights',stat,flush=True)
    return out,oldkeys


def orbits4(keys,old):
    from opus_b46_even_equivalence import cyclic_restriction
    _,_,o,G,_,_,ib0,_=setup(0)
    ib0n=ints(ib0)
    maps=[]
    for R,U,cmap in symmetries():
        q=tuple(int(v) for v in sp.Matrix([[0,0,-1,0,0,0]])*U)
        if cmap[1]!=1 or q not in ((0,0,-1,0,0,0),(0,0,1,0,0,0)):
            continue
        maps.append((R,o.I.basis*R*G*o.I.basis.T*o.I.Ginv))
    @cache
    def map_geo(x,j):
        z,S=reflect(x)
        R,U=maps[j]
        y=tuple(int(v)%2 for v in sp.Matrix([z])*U)
        mat=96*sp.diag(S*R,S*R)*cyclic_restriction(y)/6
        return y,ints(mat)
    adj=defaultdict(set)
    for k0,lbs in keys.items():
        x,a,kt,tt,ns,n=lbs[0]
        rn=ints(geometry(x)[1]).ravel()
        h6=np.array(a)@ib0n
        u=np.r_[h6+6*tt*rn,3*h6+6*kt*rn]
        for j in range(len(maps)):
            y,mat=map_geo(x,j)
            k1=(y,tuple(int(v) for v in u@mat%96),1)
            if k1 in keys:
                adj[k0].add(k1)
                adj[k1].add(k0)
    todo=set(keys)
    cls=[]
    while todo:
        k0=next(iter(todo))
        stack=[k0]
        comp={k0}
        while stack:
            for k1 in adj[stack.pop()]:
                if k1 not in comp:
                    stack.append(k1)
                    comp.add(k1)
        todo-=comp
        cs=sorted(lb for k1 in comp for lb in keys[k1])
        cls.append((len(comp),bool(comp&old.keys()),cs))
    cls.sort(key=lambda c:(c[1],c[2][0]))
    assert Counter((n,old) for n,old,cs in cls)=={(24,False):6,(24,True):4,(8,True):2}
    print('order4 classes',len(cls),Counter((n,old) for n,old,cs in cls),flush=True)
    for n,old,cs in cls:
        print('rep',cs[0],'keys',n,'old',old,'windows',Counter(x[-2] for x in cs),
              'weight',sum(x[-1] for x in cs),flush=True)
    return cls


def h_level_certificate():
    """The original admissibility cut is exactly a 3-primary norm cut."""
    m,_,o,G,co,M,ib0,g1=setup(0)
    AA=np.array(list(product(range(6),repeat=6)),dtype=np.int64)
    g=ints(g1)
    ok=np.einsum('ij,jk,ik->i',AA,g,AA)%12==0
    assert set(map(tuple,AA[ok]))==set(zc.admissible_shifts(m))
    gram=sp.Matrix(o.I.G)
    assert all(v.q%3!=0 for v in 3*gram.inv())
    xe=AA@ints(ib0*G*o.I.basis.T)%6
    cs=np.array([np.any(xe[:,ln]!=0,axis=1) for ln in b46.lines(o)]).T
    assert np.array_equal(ok,(cs.sum(axis=1)%3==0))
    counts=Counter(cs[ok].sum(axis=1))
    assert counts=={0:1728,3:13824}
    print('all h=aI/6: exact norm-only admissibility',counts,flush=True)


if __name__=='__main__':
    symmetries()
    h_level_certificate()
    cls=orbits4(*reduce4(key_census()))
    assert len(cls)==12
