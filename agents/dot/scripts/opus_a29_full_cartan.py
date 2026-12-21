"""Resolve A29's four missing Cartans and certify a canonical-D/matter-F branch.

Read-only pin 03266bc; PYTHONPATH=<pin>/src:<pin>/tests:<dot>/agents/dot/scripts.
The spectra use Opus's numerical modular projection with exact rational charge
arithmetic. All support/rank statements below are exact.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement

import numpy as np
import sympy as sp
from opus_a29_adjoint_boost import deformation
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

# isort: split
from strings4d import front_a3 as fa

# isort: split
from strings4d import front_a29 as a29

# isort: split
from strings4d.front_a25 import left_angles


def toral_data(old):
    """Conjugate the two 2A1 returns to torus elements in the parent E6 currents."""
    m = old.glued
    g = m.element.copy()
    g[12:18, 0:6] = -sp.eye(6)
    g[18:24, 18:24] = sp.eye(6)
    G = old.gram_l-old.gram_r
    act = m.coords*sp.diag(g,m.theta)*m.form*m.coords.T*G.inv()
    assert all(x.is_Integer for x in act)
    assert left_angles(g) == (F(1,3),)*6
    shift = sp.zeros(1,24)
    for start,w in [(0,-m.element[12:18,0:6]),(18,m.element[18:24,18:24])]:
        rr = [sp.Matrix([r]) for r in a29.e6_roots()
              if sp.Matrix([r])*w == -sp.Matrix([r]) and next(x for x in r if x)>0]
        assert len(rr) == 2 and (rr[0]*a29.E6_CARTAN*rr[1].T)[0] == 0
        assert [tuple(r) for r in rr] == [(1,1,1,1,1,1),(1,1,1,2,1,0)]
        if start == 18:
            for r in rr:
                a = sp.zeros(1,18).row_join(r)
                assert a*m.left_form*m.ku.T == sp.zeros(1,1)
                assert a*m.left_form*m.kw.T == sp.zeros(1,1)
        v = (rr[0]+rr[1])/4
        if start == 0:
            shift[:,:6],shift[:,6:12],shift[:,12:18] = v/3,v/3,-v/3
        else:
            shift[:,18:24] = v
    add = a29.to_gamma_m(m,shift)
    h = [x+y for x,y in zip(old.h,add,strict=True)]
    assert sp.Matrix([h])*act == sp.Matrix([h])
    return act,h,left_angles(g)


def toral_orb(old, grams, data):
    act,h,ang = data
    gl,gr = grams
    orb = fa.Orbifold(6,gl,gr,act,h,ang,old.phiR,old.v,name="toral A29")
    assert not any(z for v in a29.lift_characters(orb).values() for z in v)
    assert orb.I.r == 10 and orb.closure_defect() < 1e-10
    G = gl-gr
    C = old.I.basis*G*orb.I.basis.T*orb.I.Ginv
    assert C*orb.I.basis == old.I.basis and all(x.is_Integer for x in C)
    return orb,C


def project(spec,C):
    out = Counter()
    for (q,r,_),n in spec.items():
        out[(tuple(F(x) for x in C*sp.Matrix(q)),r)] += n
    return out


def check_projection(old,orb,C):
    orig,new = fa.spectrum(old),fa.spectrum(orb)
    for k in range(6):
        assert project(orig[k],sp.eye(6)) == project(new[k],C)
    assert fa.supersymmetries(orb,new) == 1 and fa.tachyons(orb) == 0
    return new


def fermions(spec):
    return sorted((k,q,r[1:],p,n) for k,st in spec.items()
                  for (q,r,p),n in st.items()
                  if r[0] == F(1,2) and (k != 0 or tuple(r[1:]) != (F(1,2),)*3))


def visible_weights(spec,C,G):
    fs = sorted({q[4:] for k,q,r,p,n in fermions(spec) if k==5},
                key=lambda q: tuple(C*sp.Matrix((0,)*4+q))[2:])
    fm = sp.Matrix(fs)
    assert fm.rank() == 5
    assert fm*G[4:,4:].inv()*fm.T == sp.eye(6)/3-sp.ones(6)/18
    roots = {q[4:] for (q,r,p),n in spec[0].items()
             if r[0] == 1 and not any(r[1:]) and any(q)}
    a2 = {tuple(x-y for x,y in zip(a,b,strict=True)) for a in fs for b in fs if a!=b}
    extra = roots-a2
    assert a2 <= roots and extra == {(-1,0,0,0,0,0),(1,0,0,0,0,0)}
    assert len(roots) == 32
    # Compare visible characters, with full hidden charges kept separate.
    for k in (2,4,5):
        hidden = {q[:4] for kk,q,r,p,n in fermions(spec) if kk==k}
        for z in hidden:
            ch = Counter()
            for kk,q,_r,_p,n in fermions(spec):
                if kk==k and q[:4]==z:
                    ch[q[4:]] += n
            if k==2:
                want = {tuple(-x-y for x,y in zip(a,b,strict=True)):3
                        for a,b in combinations(fs,2)}
            elif k==4:
                want = {tuple(-x+(F(sign,2) if j==0 else 0) for j,x in enumerate(a)):3
                        for a in fs for sign in (-1,1)}
            else:
                want = {q:3 for q in fs}
            assert ch==want
    return fs


def check_anomalies(spec,G):
    co=Counter()
    for st in spec.values():
        for (q,r,_p),n in st.items():
            if r[0]==F(1,2):
                co[q]+=n
    tr=[sum(n*q[i] for q,n in co.items()) for i in range(10)]
    assert tr==[-24,12,-12,-12,0,0,0,0,0,0]
    for i,j,k in combinations_with_replacement(range(10),3):
        cub=sum(n*q[i]*q[j]*q[k] for q,n in co.items())
        assert 12*cub==tr[i]*G[j,k]+tr[j]*G[i,k]+tr[k]*G[i,j]


def support_certificate(spec,fs,G):
    rows = fermions(spec)
    assert len(rows)==125 and sum(r[-1] for r in rows)==248
    X = sp.Matrix([[int(6*x) for x in r[1]] for r in rows]).T
    tr = sp.Matrix([sum(q[j]*n for k,q,h,p,n in rows) for j in range(10)])
    assert tuple(tr)==(-24,12,-12,-12,0,0,0,0,0,0)
    # SU(5) hypercharge, in the full Cartan; zero on the extra A1.
    y = sp.Matrix([0,0,0,0,0,-F(5,6),F(1,6),-F(1,6),F(1,6),F(1,6)])
    assert [sum(q[i]*y[i+4] for i in range(6)) for q in fs]==[-F(1,3)]*3+[F(1,2)]*2+[0]
    assert (2*y.T*G*y)[0]==5
    smroots = sp.Matrix([(0,)*4+tuple(a-b for a,b in zip(fs[i],fs[j],strict=True))
                         for i,j in [(0,1),(1,2),(3,4)]])
    roots = {q for (q,r,p),n in spec[0].items() if r[0]==1 and not any(r[1:]) and any(q)}
    want = {(0,)*4+tuple(a-b for a,b in zip(fs[i],fs[j],strict=True))
            for i,j in [(i,j) for group in ((0,1,2),(3,4)) for i in group for j in group if i!=j]}
    want |= {(0,)*4+(sg,0,0,0,0,0) for sg in (-1,1)}
    assert roots==want and len(roots)==10
    labels = [tuple(3*smroots*G.inv()*sp.Matrix(q))+(F((y.T*sp.Matrix(q))[0]),)
              for k,q,h,p,n in rows]
    S = (47,83,86,87,90,105)
    V = [rows[i] for i in S]
    assert [r[0] for r in V]==[0,3,3,3,4,5]
    assert [r[-1] for r in V]==[1,2,2,2,3,3]
    assert all(not any(labels[i]) for i in S)
    assert len({q[:4] for k,q,h,p,n in V})==len(V)
    # Stronger: none has an SM-ladder target in the same sector/hidden/H.
    for k,q,h,_p,_n in V:
        for r in smroots.tolist():
            for sg in (-1,1):
                target=tuple(x+sg*z for x,z in zip(q,r,strict=True))
                assert not any(kk==k and qq==target and hh==h for kk,qq,hh,pp,nn in rows)
    A = X[:,S]
    assert A.rank()==6
    moduli = sp.Matrix([6,6,18,6,6,6])
    assert A*moduli == -6*tr
    left = (A.T*A).inv()*A.T

    def complete(indices):
        q = sum((X[:,i] for i in indices),sp.zeros(10,1))
        x = -left*q
        if A*x != -q or not all(z.is_Integer and z>=0 for z in x):
            return None
        return tuple(x)

    # Every monomial linear in any one massless matter field, no upper
    # degree cut. The three bilinears are absent by masslessness.
    src = {}
    for j in range(len(rows)):
        x=complete([j])
        if x and sum(x):
            src[j]=x
    assert src == {67:(0,0,0,1,0,0),70:(0,0,1,0,0,0),
                   75:(0,1,0,0,0,0),79:(0,0,0,0,1,1)}
    assert rows[79][-1]==2 and rows[79][0]==3
    # FIXED A (3 families) -> linear equations on B (3 families), only
    # two external components. Nonzero kernel, normalize squared norm=6.
    print("rank-six D; only cubic source row 79 (2 components) from rows 90,105")

    def selection(indices):
        x=complete(indices)
        if x is None:
            return None
        deg=sum(x)+len(indices)
        if deg<3:
            return None
        if (sum(rows[i][0] for i in indices)+sum(z*v[0] for z,v in zip(x,V,strict=True)))%6:
            return None
        H=sum((sp.Matrix(rows[i][2]) for i in indices),sp.zeros(3,1))
        H+=sum((z*sp.Matrix(v[2]) for z,v in zip(x,V,strict=True)),sp.zeros(3,1))
        H+=sp.ones(3,1)*F(deg-2,2)
        if not all(z.is_Integer for z in H) or sum(abs(z) for z in H)>deg-3:
            return None
        return x,deg

    assert selection([79]) == ((0,0,0,0,1,1),3)
    classes = {"Q":(0,1,1,-F(1,6)), "U":(1,0,0,F(2,3)), "D":(1,0,0,-F(1,3)),
               "L":(0,0,1,F(1,2)), "E":(0,0,0,-1)}
    ranks={}
    for cl,lab in classes.items():
        p=[i for i,z in enumerate(labels) if z==lab]
        m=[i for i,z in enumerate(labels) if z==tuple(-x for x in lab)]
        pp=[i for i in p for _ in range(rows[i][-1])]
        mm=[i for i in m for _ in range(rows[i][-1])]
        ed={(i,j):selection([i,j]) for i in p for j in m}
        ed={k:v for k,v in ed.items() if v}
        mx=np.array([[(i,j) in ed for j in mm] for i in pp],dtype=int)
        rank = (sum(maximum_bipartite_matching(csr_matrix(mx),perm_type="column")>=0)
                if len(pp)*len(mm) else 0)
        ranks[cl]=(len(pp),len(mm),int(rank))
        print(cl,ranks[cl],ed)
    assert ranks=={"Q":(3,0,0),"U":(7,4,1),"D":(12,9,3),"L":(12,9,3),"E":(3,0,0)}
    qrows=[i for i,z in enumerate(labels) if z==classes["Q"]]
    for name,ul,hl,expected in [
        ("up",(0,-1,0,F(2,3)),(0,0,-1,-F(1,2)),{3:2,7:2}),
        ("down",(0,-1,0,-F(1,3)),(0,0,-1,F(1,2)),{4:1,5:4,6:2}),
    ]:
        ur=[i for i,z in enumerate(labels) if z==ul]
        hr=[i for i,z in enumerate(labels) if z==hl]
        ed={(i,j,k):selection([i,j,k]) for i in qrows for j in ur for k in hr}
        ed={k:v for k,v in ed.items() if v}
        assert Counter(v[1] for v in ed.values())==expected
        print(name,ed)



def main():
    old=a29.inner_model()
    data=toral_data(old)
    orb,C=toral_orb(old,(old.gram_l,old.gram_r),data)
    orig=check_projection(old,orb,C)
    G=sp.Matrix(orb.I.G.tolist())
    fs=visible_weights(orig,C,G)
    check_anomalies(orig,G)
    print("full Cartan confirmed: 10, all six projected sectors equal; exact A5+A1 characters")
    ref,_,_=deformation(old)
    moved,C1=toral_orb(ref,(ref.gram_l,ref.gram_r),data)
    assert C1==C and moved.I.G.tolist()==orb.I.G.tolist()
    spec=check_projection(ref,moved,C1)
    assert [sum(st.values()) for st in spec.values()]==[300,144,162,160,162,144]
    check_anomalies(spec,G)
    support_certificate(spec,fs,G)


if __name__=="__main__":
    main()
