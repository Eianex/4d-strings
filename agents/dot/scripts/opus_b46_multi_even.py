"""Rank-two/three pure shift folds on B46, exact lattice and window census."""
from collections import Counter
from functools import cache
from itertools import combinations, product
from types import SimpleNamespace

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import central, extra_symmetries, gamma_map, setup
from opus_b46_even_full_inventory import ints
from opus_b46_even_inventory import shell
from opus_b46_wilson_odd_even import a21, b46, fixed, zc


def span(rows):
    a=np.array(rows,dtype=int)
    return frozenset(tuple(v) for v in np.array(list(product(range(2),repeat=len(rows))))@a%2)


def spaces():
    # Colour 1, weak 2, chosen weak root -e2. Wilson variables b0,b3,b5.
    basis=[tuple(int(i==j) for i in range(6)) for j in (0,3,5)]
    vs=sorted(span(basis)-{(0,)*6})
    for r in (2,3):
        seen=set()
        for X in combinations(vs,r):
            w=span(X)
            if len(w)!=2**r or w in seen:
                continue
            seen.add(w)
            yield X
        assert len(seen)=={2:7,3:1}[r]


def phase_matrices(B,G):
    r=B.rows
    A=B/2
    g=A*G*A.T
    assert all(v.is_Integer for v in 2*g)
    assert all(g[i,i].is_Integer for i in range(r))
    pairs=list(combinations(range(r),2))
    for bits in product(range(2),repeat=len(pairs)):
        C=sp.diag(*[int(g[i,i])%2 for i in range(r)])
        for (i,j),v in zip(pairs,bits,strict=True):
            C[i,j]=v
            C[j,i]=(int(2*g[i,j])-v)%2
        yield C


def right_inverse_mod2(J):
    """Rows R satisfying J R^t = identity over F2."""
    r,n=J.shape
    cols=[]
    seen={(0,)*r}
    for i in range(n):
        v=tuple(J[:,i])
        if v in seen:
            continue
        cols.append(i)
        seen|={tuple((np.array(u)+np.array(v))%2) for u in list(seen)}
        if len(cols)==r:
            break
    assert len(cols)==r
    small=sp.Matrix(J[:,cols].tolist())
    assert int(small.det())%2
    R=sp.zeros(r,n)
    ri=small.inv().T
    # Inverse mod2 from odd determinant.
    for i,c in enumerate(cols):
        R[:,c]=sp.Matrix([int(ri[j,i].p)%2 for j in range(r)])
    assert np.array_equal(J@ints(R.T)%2,np.eye(r,dtype=int))
    return R


def fold(B,C,G):
    r=B.rows
    J=ints(B*G)%2
    R=right_inverse_mod2(J)
    # Kernel of all phases on old Gamma.
    ker=sp.eye(28)-sp.Matrix(J.T.tolist())*R
    assert all(v%2==0 for v in B*G*ker.T)
    rows=sp.Matrix.vstack(2*sp.eye(28),ker,C.T*R+B/2)
    assert all(v.is_Integer for v in 2*rows)
    P=a21._hnf_rows((2*rows).applyfunc(int))/2
    assert P.rows==28
    gram=P*G*P.T
    assert abs(gram.det())==1 and all(gram[i,i]%2==0 for i in range(28))
    assert all(v.is_Integer for v in gram)
    # Explicit quantum character representatives. R_i is old Gamma,
    # phase on the new m-cosets is (-1)^(t·m).
    assert all(v%2==0 for v in B*G*R.T-sp.eye(r))
    return P,R


def symmetries():
    _,_,o,G,_,_,_,_=setup(0)
    W=central()
    gs=[]
    for block in (2,4):
        for w in W:
            blocks=[sp.eye(4)]*6
            blocks[block]=blocks[block+1]=w
            gs.append(gamma_map(0,0,sp.diag(*blocks)))
    gs+=extra_symmetries()
    gs.append(-sp.eye(28))
    # Verify transitive action on the two possible colour lines and all
    # three weak root pairs; use induced covector transformation.
    lines=b46.lines(o)
    pairs=[]
    for col in (1,2):
        weak=3-col
        a,b=lines[weak]
        for c in ((1,0),(0,1),(1,-1) if o.I.G[a,b]<0 else (1,1)):
            q=[0]*6
            q[a],q[b]=c
            pairs.append((col,min(tuple(q),tuple(-v for v in q))))
    todo={(1,(0,0,-1,0,0,0))}
    maps=[]
    for R in gs:
        U=o.I.basis*R*G*o.I.basis.T*o.I.Ginv
        assert U*o.I.basis==o.I.basis*R
        cmap=[]
        for ln in lines:
            rows=U[list(ln),:]
            cmap.append(next(j for j,ll in enumerate(lines)
                             if all(rows[k,i]==0 for i in range(6) if i not in ll
                                    for k in range(2))))
        maps.append((R,U.inv().T,cmap))
    while True:
        new=set(todo)
        for col,q in todo:
            for _,U,cmap in maps:
                z=tuple(int(v) for v in sp.Matrix([q])*U)
                new.add((cmap[col],min(z,tuple(-v for v in z))))
        if new==todo:
            break
        todo=new
    assert todo==set(pairs),(todo,set(pairs))
    print('proper symmetry transitive on 6 colour/weak choices',flush=True)
    return maps


@cache
def geometry(X,Cflat):
    m,_,o,G,co,M,_,_=setup(0)
    B=sp.Matrix(X)*o.I.basis
    r=B.rows
    C=sp.Matrix(r,r,Cflat)
    P,R=fold(B,C,G)
    inv=P.inv()
    T=P*o.A*inv
    K=P*co*sp.diag(m.element**3,sp.eye(6))*M*inv
    assert all(v.is_Integer for v in T) and all(v.is_Integer for v in K)
    assert T*K==K*T and T**6==K**2==sp.eye(28)
    assert all(v.is_Integer for v in o.I.basis*inv)
    lat={}
    cols=[]
    for j,e in product(range(6),range(2)):
        if j or e:
            L=fixed(T**j*K**e)*P
            lat[j,e]=L
            D=G*L.T
            cols.append((j*D).col_join(e*D))
    res=ints(2*sp.Matrix.hstack(*cols))
    # determinant of invariant lattice I_W
    ibnew=lat[1,0]
    return P,R,res,lat,abs((ibnew*G*ibnew.T).det())


@cache
def base_data():
    m,shifts,o,G,co,M,ib0,g1=setup(0)
    AA=np.array(zc.admissible_shifts(m),dtype=np.int64)
    g1n=ints(g1)
    AA=AA[~np.all((AA@g1n)%6==0,axis=1)]
    assert len(AA)==13824
    cosets={tuple(int(v) for v in (np.array(a)@g1n)%6):i
            for i,(_,a) in enumerate(shifts)}
    cos=np.array([cosets[tuple(int(v) for v in row)] for row in (AA@g1n)%6])
    ib=o.I.basis
    gram=sp.Matrix(o.I.G)
    lines=b46.lines(o)
    family=[]
    weak=sp.Matrix([[0,0,-1,0,0,0]])
    w=ints(6*gram.inv()*weak.T).ravel()
    for _,a in shifts:
        h=sp.Matrix([a])*ib0/6
        oo=SimpleNamespace(gram_l=o.gram_l,gram_r=o.gram_r,I=o.I,h=list(h))
        rv=b46.root_vectors(m,oo)
        assert tuple(weak) in rv
        qf=sp.Matrix.vstack(*[sp.Matrix([q])*g1.inv()*ib0*G*ib.T
                              for q in zc.g_sector_charges(m,a)])
        f=ints(3*qf)
        anti={tuple(v) for v in -f[:,list(lines[1])]}
        q0s=[j*h*G*ib.T for j in (2,5)]
        shells=[shell(q0,gram,lines,bd) for q0,bd in zip(q0s,(72,36),strict=True)]
        # Select anti-triplet colour weight and weak singlet weight.
        rows=[]
        for q in shells:
            rows.append(np.array([row for row in q if row@w==0
                                  and tuple(row[list(lines[1])]) in anti],dtype=np.int64))
        family.append(rows)
    return AA,cos,ints(ib0),family


def window_scan():
    m,_,o,G,co,M,ib0,g1=setup(0)
    AA,cos,ib0n,family=base_data()
    totals=Counter()
    out=[]
    typ=Counter()
    dets=Counter()
    for X in spaces():
        B=sp.Matrix(X)*o.I.basis
        r=len(X)
        for C in phase_matrices(B,G):
            cf=tuple(int(v) for v in C)
            P,R,res,lat,det=geometry(X,cf)
            dets[r,int(det)]+=1
            hmat=np.hstack((ib0n,3*ib0n))@res
            val,ids,back,nn=np.unique((AA@hmat)%12,axis=0,return_index=True,
                                       return_inverse=True,return_counts=True)
            assert np.array_equal(cos,cos[ids][back])
            rn=ints(R)
            # Direct dual condition at p in I. Label q=3*p·I;
            # multiply all dot products by 12 for integer arithmetic.
            mat=[]
            for g in ((2,0),(2,1)):
                L=lat[g]
                qmat=ints(4*o.I.Ginv*o.I.basis*G*L.T)
                hmat=ints(2*ib0*G*L.T)
                tmat=ints(12*R*G*L.T)
                mat.append((qmat,hmat,tmat))
            counts=Counter()
            for ii,n in zip(ids,nn,strict=True):
                a=AA[ii]
                nc=int(cos[ii])
                h6=a@ib0n
                for tk in product(range(2),repeat=r):
                    nums=[]
                    for e,(q,mm) in enumerate(zip(family[nc],mat,strict=True)):
                        qmat,hm,tm=mm
                        z=q@qmat-(2+3*e)*(a@hm)-e*(np.array(tk)@tm)
                        qq=q[np.all(z%12==0,axis=1)]
                        slices=Counter(tuple(row[j] for j in (0,2,3,5)) for row in qq)
                        assert all(v==3 for v in slices.values())
                        nums.append(len(slices))
                    counts[tuple(nums)]+=int(n)
                    if sum(nums)>=2:
                        for tt in product(range(2),repeat=r):
                            th6=h6+6*np.array(tt)@rn
                            kh6=3*h6+6*np.array(tk)@rn
                            phase=tuple(int(v) for v in np.r_[th6,kh6]@res%12)
                            out.append((X,cf,phase,tuple(int(v) for v in a),
                                        tk,tt,tuple(nums),int(n)))
            totals.update({(r,*k):v for k,v in counts.items()})
            typ[r,len(val),int(det)]+=1
            print('geometry',r,X,cf,'det I',det,'h keys',len(val),'windows',counts,flush=True)
    assert typ=={(2,32,432):9,(2,32,1728):5,(3,32,432):6,(3,32,1728):2}
    assert totals=={(2,0,0):317952,(2,0,1):331776,(2,0,2):124416,
                    (3,0,0):387072,(3,0,1):331776,(3,0,2):165888}
    assert len(out)==4224
    print('geometry types',typ,'dets',dets,'total windows',totals,'candidates',len(out),flush=True)
    return out


if __name__=='__main__':
    symmetries()
    window_scan()
