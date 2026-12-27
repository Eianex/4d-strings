"""Physical W7 obstruction in High R6027 direction I, rows 74/78 in Dot frame.

Read-only High label table/VACUA/MAP, verified on all neutral labels.
D4 phases, left polynomial constraints, unique neutral fusion orbit
and convergent positive projected integral. See OPUS-E6-ORBIT5-HIGH-I-W7.md.
"""
import argparse,ast,hashlib,json,re
from itertools import combinations,permutations,product
from pathlib import Path
import pickle
import sympy as sp

import opus_e6_monodromy4_F9 as f9
from opus_e6_monodromy4_F9 import Screen,all_right,sm_fields
from opus_e6_monodromy4_quartic_physical import M,coord
from opus_e6_monodromy4_W7 import cut_table,sumrows
from opus_e6_monodromy4_W7_f100 import current_coeffs,csimp,phase,dot,suma
from opus_e6_orbit5_local_pc_global import Audit,CARTAN,LABEL_SHA,VAC_SHA

MAP_SHA="0a059a9482cf9e5a8f59ecfadde58efc83c517cbbf2ee82f99d3a7dbeaa2fee7"
MONS=((74,64,68,82,90,110,28),(78,60,68,82,90,110,28))
z=sp.symbols("z1:8")


def matches(r):
    if not r:yield ();return
    i=r[0]
    for k in range(1,len(r)):
        if i==r[k]:continue
        for v in matches(r[1:k]+r[k+1:]):yield ((i,r[k]),)+v


def coefficient_matrix(polys,variables=z):
    pp=[sp.Poly(p,*variables) for p in polys]
    ms=sorted(set(m for p in pp for m,c in p.terms()))
    return sp.Matrix([[p.coeff_monomial(m) for p in pp] for m in ms])


def verify_map(fields,D,labels,vacua,map_source):
    raw=labels.read_bytes();assert hashlib.sha256(raw).hexdigest()==LABEL_SHA
    A=Audit(json.loads(raw)["multiplets"]);C=sp.diag(*CARTAN)
    raw=map_source.read_bytes();assert hashlib.sha256(raw).hexdigest()==MAP_SHA
    text=raw.decode().split("MAP = np.array")[1].split("# dot's repair channels")[0]
    MAP=sp.Matrix([list(map(int,r.split())) for r in re.findall(r'"([-\d ]+)"',text)])
    assert MAP.shape==(14,14) and MAP.det()!=0
    a=[];b=[];poss={}
    for i,(k,r,q,*_) in enumerate(fields):
        c=MAP*sp.Matrix(q)/6
        assert c[2]==0 and c[4:6]==[0,0]
        small=(c[0],c[1],c[2]+2*c[3],*c[6:])
        hit=sorted({m for m,qq,ss in A.N if tuple(ss)==small and A.M[m]["sector"]==k and
                    list(map(sp.Rational,A.M[m]["H"]))==[t-sp.S.Half for t in r[1:]]})
        assert hit
        poss[i]=hit
        if len(hit)==1:
            a.append(tuple(sp.Rational(t,6) for t in D[k,r,q]))
            b.append(tuple(sp.Matrix([list(map(sp.Rational,A.M[hit[0]]["p_A2"]+A.M[hit[0]]["p_D4"]))])*C.inv()))
    AA=sp.Matrix(a);BB=sp.Matrix(b)
    T=sp.Matrix.hstack(*(AA.gauss_jordan_solve(BB[:,i])[0] for i in range(6)))
    assert AA*T==BB and T*C*T.T==sp.diag(CARTAN[0],sp.eye(4))
    for i,(k,r,q,*_) in enumerate(fields):
        u=sp.Matrix([[sp.Rational(t,6) for t in D[k,r,q]]])*T*C
        assert any(list(u)==list(map(sp.Rational,A.M[m]["p_A2"]+A.M[m]["p_D4"])) for m in poss[i])
    assert [poss[i] for i in (38,8,13,91,100)]==[[6],[1],[10],[36],[40]]
    # These are precisely P,T,X,T',X' in R6030; physical cubic
    # nonzero proofs for (13,8,38),(91,100,38) already in Dot.
    raw=vacua.read_bytes();assert hashlib.sha256(raw).hexdigest()==VAC_SHA
    V=next(ast.literal_eval(x.value) for x in ast.parse(raw.decode()).body
           if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="VACUA" for t in x.targets))
    inv=6*MAP.inv();S=[];W=[]
    for mi,w,wt in V["I"]:
        a1,a2,b,d1,d2,e1,e2=map(int,w.split())
        c=sp.Matrix([a1,a2,0,sp.Rational(b,2),0,0,d1,d2,e1,e2,*map(sp.Rational,A.M[mi]["u1"])])
        q=tuple(inv*c);r=(-sp.S.Half,*[sp.S.Half+sp.Rational(t) for t in A.M[mi]["H"]])
        hit=[i for i,f in enumerate(fields) if f[:3]==(A.M[mi]["sector"],r,q)]
        assert len(hit)==1 and mi in poss[hit[0]]
        S.append(hit[0]);W.append(wt)
    assert S==[35,28,36,68,50,60,54,64,82,84,110,105,90,103]
    assert not any(sp.Matrix([fields[k][2] for k in S]).T*sp.Matrix(W))
    print("High map all 111 neutral labels, right isometry, P T X and P T' X' cubic identities",flush=True)
    return tuple(sorted(S))


def right_poly(sc,mon):
    rp=[sc.pr[i] for i in mon];h0=[tuple(map(int,sc.h[i])) for i in mon]
    target=tuple(-1-x//6 for x in suma(h0))+tuple(-x for x in suma(rp))
    opt=[x for x in product(*(sc.opt[i] for i in mon[3:])) if suma(x)==target]
    assert len(opt)==21
    for i in (0,1):h0[i]=tuple(x+3 for x in h0[i])
    spin=sp.Matrix([[sp.S.Half,sp.S.Half],[-sp.S.Half,-sp.S.Half]]+[[0,0]]*5)
    ghost=sp.Matrix([[-sp.S.Half],[-sp.S.Half],[-1],[0],[0],[0],[0]])
    gg=[]
    for aa in opt:
        p=rp.copy();h=h0.copy()
        for i,a in enumerate(aa,3):p[i]=suma([p[i],a[3:]]);h[i]=suma([h[i],tuple(6*t for t in a[:3])])
        gg.append(sp.Matrix(7,7,lambda i,k:sp.Rational(dot(p[i],p[k])+sum(a*b for a,b in zip(h[i],h[k])),36))+spin*spin.T-ghost*ghost.T)
    b=sp.Matrix(7,7,lambda i,k:min(g[i,k] for g in gg));b=b-sp.diag(*b.diagonal())
    assert all(x.q==1 for g in gg for x in g-b)
    V=sp.prod(z[i]-z[k] for i,k in combinations(range(3,7),2))
    p2=(z[0]-z[3])*(z[1]-z[3])*(z[2]-z[6])*(z[4]-z[5])
    sy2=sum(p2.xreplace({z[k]:z[p[k]] for k in range(3)}) for p in permutations(range(3)))
    for sign,flip in product((1,-1),(False,True)):
        dic1,dic3=current_coeffs(sign,flip);coeff=[]
        for aa in opt:
            pseq=[];hseq=[];c=1
            for i in range(7):
                if i>=3:
                    a=aa[i-3];r=tuple(t//6 for t in a[5:]);hh=a[:3]
                    c*=(dic1 if hh[0] else dic3)[r];pseq.append(r);hseq.append(hh)
                pseq.append(tuple(sp.Rational(t,6) for t in rp[i][2:]))
                hseq.append(tuple(sp.Rational(t,6) for t in h0[i]))
            coeff.append(csimp(c*sp.exp(sp.I*sp.pi*(phase(pseq)+phase(hseq)))))
        assert all(c!=0 for c in coeff)
        pol=sum(csimp(c/coeff[0])*sp.prod((z[i]-z[k])**(g[i,k]-b[i,k]) for i,k in combinations(range(7),2)) for c,g in zip(coeff,gg))
        quo,rem=sp.div(sp.expand(pol),V,*z)
        assert not rem
        assert all(sp.Poly(quo-quo.xreplace({z[i]:z[k],z[k]:z[i]}),*z).is_zero for i,k in combinations(range(3),2))
        anti=(quo-quo.xreplace({z[4]:z[5],z[5]:z[4]}))/2
        # The antisymmetric projection is nonzero and proportional to
        # the surviving theta1-symmetrised left basis vector.
        s=sp.Poly(sy2,*z);a=sp.Poly(anti,*z)
        c=csimp(a.coeff_monomial(s.monoms()[0])/s.coeffs()[0])
        assert c!=0 and sp.Poly(anti-c*sy2,*z).is_zero
        # Verify polynomial belongs to the bracket matching span,
        # used for the absolute convergence bound.
        allp=[sp.prod(z[i]-z[k] for i,k in m) for m in matches((0,1,2,3,3,4,5,6))]
        mat=coefficient_matrix(allp+[quo])
        assert mat.rank()==mat[:,:-1].rank()
        print("right antisymmetrised coefficient",mon[0],sign,flip,c,flush=True)
    B=b.copy()
    for i,k in combinations(range(3,7),2):B[i,k]+=1;B[k,i]+=1
    return B


def left_poly(j,sc,Q,H,K,mon,B):
    fields=sc.fields;P=sp.Matrix([fields[k][2] for k in mon])*sp.Matrix(j[2].tolist()).inv()*j[3]
    assert (P.row(6)*M*P.row(6).T)[0]==1
    RP=sp.Matrix.vstack(*(coord([sp.Rational(t,6) for t in sc.pr[k][:2]],
                                 [sp.Rational(t,6) for t in sc.pr[k][2:]]) for k in mon))
    tab=cut_table(K);Cs={};L=sp.zeros(7)
    for i,k in combinations(range(7),2):
        sec=sum(fields[mon[t]][0] for t in (i,k))%6
        p=P.row(i)+P.row(k);r=RP.row(i)+RP.row(k)
        if sec%2:
            h=(p*M*p.T)[0]/2+sp.S.Half
            x=B[i,k]+sp.ceiling(h-2-B[i,k])
        else:
            sol=tab[tuple((-x)%1 for x in p+r-sec*H)];n=min(t for t,_ in sol)
            Cs[i,k]=[tuple(a) for t,a in sol if t==n]
            x=(p*M*p.T)[0]/2+n/2-2
        L[i,k]=L[k,i]=x
    diff=sp.zeros(7);diff[0,3]=diff[3,0]=1
    assert L==B+diff
    assert -2*sp.ones(7,1)-L*sp.ones(7,1)==sp.Matrix([0,1,1,1,1,1,1])
    raw=[sp.prod(z[i]-z[k] for i,k in m) for m in matches(tuple(range(1,7)))]
    piv=coefficient_matrix(raw).rref()[1];bas=[raw[i] for i in piv]
    assert len(bas)==5
    # Independent dimension check for all conformal polynomials of
    # degrees (0,1,1,1,1,1,1): square-free cubic, translation and
    # special conformal covariance. No ansatz excluding other blocks.
    m0=[sp.prod(z[i] for i in I) for I in combinations(range(1,7),3)]
    d1=coefficient_matrix([sum(sp.diff(p,x) for x in z[1:]) for p in m0])
    d2=coefficient_matrix([sum(x*x*sp.diff(p,x)-x*p for x in z[1:]) for p in m0])
    assert d1.col_join(d2).rank()==15
    zero=[];eps=sp.Symbol("eps");t=sp.symbols("t1:8")
    for I in combinations(range(7),3):
        sec=sum(fields[mon[i]][0] for i in I)%6;p=sumrows(P,I);r=sumrows(RP,I)
        if sec%2:h=(p*M*p.T)[0]/2+sp.S.Half
        else:
            sol=tab[tuple((-x)%1 for x in p+r-sec*H)]
            h=(p*M*p.T)[0]/2+min(n for n,_ in sol)/2
        delta=int(sp.ceiling(h-len(I)-sum(L[i,j] for i,j in combinations(I,2))))
        if delta<=0:continue
        sub={z[i]:z[I[0]]+eps*t[i] for i in I[1:]}
        for k in range(delta):
            V=[sp.Poly(sp.expand(p.xreplace(sub)).coeff(eps,k),*z,*t) for p in bas]
            ms=sorted(set(m for p in V for m,c in p.terms()))
            zero.extend([[p.coeff_monomial(m) for p in V] for m in ms])
    Z=sp.Matrix(zero)
    assert Z.rank()==3
    P1=(z[1]-z[2])*(z[3]-z[4])*(z[5]-z[6])
    P2=(z[1]-z[3])*(z[2]-z[6])*(z[4]-z[5])
    pol=[sum(c*p for c,p in zip(v,bas)) for v in Z.nullspace()]
    assert coefficient_matrix([*pol,P1,P2]).rank()==2
    # Isolate coefficient of P2 at the three disjoint pair fusions
    # (0,5),(1,2),(3,4); P1 vanishes there. U3 is a +/- root orbit.
    mm=((0,5),(1,2),(3,4))
    aa,bb,cc=[Cs[x] for x in mm];c=set(cc)
    need=2-(P.row(6)*M*P.row(6).T)[0]
    uu=[tuple(a) for n,a in tab[tuple((-x)%1 for x in P.row(6))] if n==need]
    assert all(len(v)==2 for v in (aa,bb,cc,uu))
    pairs=[(a,b,u,tuple(-i-j-k for i,j,k in zip(a,b,u)))
           for a,b,u in product(aa,bb,uu) if tuple(-i-j-k for i,j,k in zip(a,b,u)) in c]
    assert len(pairs)==2 and all(u==tuple(-t for t in v) for u,v in zip(*pairs))
    # Margins for each of the two left basis polynomials are >0;
    # every bracket monomial spanning right has margins >=0.
    for pairs in (((0,3),(1,2),(3,4),(5,6)),((0,3),(1,3),(2,6),(4,5))):
        A=B.copy()
        for i,k in pairs:A[i,k]+=1;A[k,i]+=1
        assert min(sum(2*A[i,k] for i,k in combinations(I,2))+2*(n-1)
                   for n in (2,3) for I in combinations(range(7),n))>=sp.Rational(1,3)
    for pairs in matches((0,1,2,3,3,4,5,6)):
        A=B.copy()
        for i,k in pairs:A[i,k]+=1;A[k,i]+=1
        assert min(sum(2*A[i,k] for i,k in combinations(I,2))+2*(n-1)
                   for n in (2,3) for I in combinations(range(7),n))>=0
    print("left two-polynomial space; unique nonzero P2 fusion; mixed margins >=1/6",mon[0],flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",help="trusted dot toral output")
    parser.add_argument("labels",type=Path)
    parser.add_argument("vacua_source",type=Path)
    parser.add_argument("map_source",type=Path)
    args=parser.parse_args()
    j=next(j for j in pickle.load(open(args.input,"rb")) if j[0]==(0,0,1,0,1,1))
    fields=sm_fields(j);D,Q,H,K=all_right(j);sc=Screen(fields,D)
    S=verify_map(fields,D,args.labels,args.vacua_source,args.map_source)
    f9.VEVS=S
    hs=sc.hessian(range(len(fields)),5)
    assert not any(hit and i in (74,78) for d,i,c,I,hit,why in hs)
    jets=sc.sources(6,((0,100),))
    for mon in MONS:
        assert [tuple(sorted(m)) for k,v in jets.items() if k[2] for i,m,_ in v
                if i==mon[0]]==[tuple(sorted(mon))]
        B=right_poly(sc,mon);left_poly(j,sc,Q,H,K,mon,B)
    print("both High-I isolated W7 sources physically nonzero, no late repair through W5",flush=True)


if __name__=="__main__":
    main()
