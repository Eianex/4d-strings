"""Physical W5 up Yukawa of High R6033 on two component monomials.

Read-only high checkout at 94bcbb8372a0c7b71194c42e3725700916d0b73b,
with its src and scripts on PYTHONPATH. No D/F or light-Higgs assumption.
Build the exact 20-dimensional toral frame/labels and verify the two
physical coefficients with OPE cuts, Klein phases and convergence.
"""
import ast
import json
from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations, product
import sympy as sp

from opus_e6_orbit5_local_pc_global import CARTAN, roots, char
from strings4d.leech import short_vectors_exact

# The functions are pure right-current algebra, independent of the
# orbit-5 model instantiated on import by the older proof.
_src=ast.parse(Path(__file__).with_name("opus_e6_monodromy4_W7_f100.py").read_text())
exec(compile(ast.Module(body=[x for x in _src.body if isinstance(x,ast.FunctionDef)
                              and x.name in ("current_coeffs","phase","csimp")],
                        type_ignores=[]),"<right-current algebra>","exec"))

D=sp.Matrix([[1,-1,0,0],[0,1,-1,0],[0,0,1,-1],[0,0,1,1]])
assert D*D.T==CARTAN[1]
Z=sp.symbols("z0:5")
MONS=((19,40,30,53,3),(19,40,30,52,15))
WEIGHTS=((0,0,0,0,1,0),(0,0,-1,0,0,0),(-1,0,0,0,0,0),
         (2,-1,0,0,0,0),(-1,1,1,0,-1,0))


def frame():
    import e6_orbit5_labels as lab
    from e6_orbit5_labels import es,et,f25,fa,frac,HALF
    m=es.model(json.loads(es.DATA.read_text())[0])
    G=sp.Matrix(m.gram)
    rest,shift,ang=et.toralise(m)
    old=f25.orbifold(m,next(iter(f25.chiral_shifts(m).values())),"Z6-II")
    Q,h=lab.toralise_right(m,rest,shift)
    orb=fa.Orbifold(6,old.gram_l,old.gram_r,Q,[0]*28,ang,[],old.v)
    orb.h=[frac(t) for t in sp.Matrix([old.h])+h]
    ref=fa.Orbifold(6,old.gram_l,old.gram_r,rest,[0]*28,ang,old.phiR,old.v)
    base=ref.I.basis;gi=sp.Matrix(ref.I.G.tolist()).inv()
    assert Q**2==sp.eye(28) and orb.I.signature==(14,6)
    up=sp.Matrix(orb.I.G.tolist()).inv()*orb.I.basis
    down=up*G*base.T
    spec,rows={},[]
    for k in range(6):
        spec[k]=Counter()
        for (q,r,e),n in orb.sector(k).items():
            f=sp.Matrix([[sp.Rational(t.numerator,t.denominator) for t in q]])
            left=tuple(map(frac,f*down))
            spec[k][left,r,e]+=n
            rows.append((k,left,r,(f*up*m.coords)[:,24:],n))
    assert et.table(spec,gi)==json.loads(et.OUT.read_text())["orbit 0, first shift"]
    simple=sp.Matrix([s for f,_ in et.simple_roots(spec,gi) for s in f])
    dual=sp.Matrix([row*2/(row*gi*row.T)[0] for row in
                    (simple.row(j) for j in range(simple.rows))])*gi
    u1=sp.Matrix.hstack(*(simple*gi).nullspace()).T*gi
    C=sp.Matrix.vstack(dual,u1);assert C.det()!=0
    Lf=C.T.inv()*gi*base
    conv=m.form*m.coords.T*G.inv();rr=[];frames=[]
    for kind,at,order in lab.BLOCKS:
        sim,_=lab.coxeter(m,kind,at);g=m.gn[at,at]
        frames.append((at,sim,g,lab.rho_vector(kind,sim)))
        c=sp.Matrix.vstack(*sim)*g
        where=slice(24+at.start,24+at.stop)
        for x in c.T.inv().tolist():
            row=sp.zeros(1,30);row[:,where]=sp.Matrix([x]);rr.append(row*conv)
    Rf=sp.Matrix.vstack(*rr)
    assert Rf*G*Rf.T==-sp.diag(*CARTAN).inv() and Lf*G*Rf.T==sp.zeros(14,6)
    _,U,r=fa._int_row_reduce((Q+sp.eye(28)).tolist())
    K=sp.Matrix(U[r:])
    assert K.shape==(8,28) and K*Q==-K and (K*G*K.T).det()==256
    H=sp.Matrix([orb.h]);assert H*Q==H
    states=[]
    for k,left,r,p,n in rows:
        if r[0]!=-HALF or r[1:]==(-HALF,)*3:continue
        x=sp.Matrix([[sp.Rational(t.numerator,t.denominator) for t in left]]).T
        s={"k":k,"r":tuple(t-HALF for t in r[1:]),"dyn":tuple(map(int,dual*x)),
           "u":tuple(map(frac,u1*x)),"n":n}
        s["p"]=tuple(frac((p[:,at]*g*a.T)[0]) for at,sim,g,_ in frames for a in sim)
        s["height"]=tuple(frac((p[:,at]*g*rho.T)[0]) for at,_,g,rho in frames)
        states.append(s)
    M=lab.multiplets(states)
    assert len(M)==56 and Counter(x["mult"] for x in M)=={1:54,2:2}
    assert [M[i]["rep"] for i in MONS[0]]==["3C","3bB","3bA","8A","3A 3B 3bC"]
    assert [M[i]["rep"] for i in MONS[1]]==["3C","3bB","3bA","3A 3B 3bC","8A"]
    print("orbit0 exact frame and labels recovered",flush=True)
    return G,Q,H,Lf,Rf,K,M


def cart(p):return tuple(sp.Matrix([p])*D.T.inv())
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def dot(p,q):return sum(x*y for x,y in zip(p,q))
def sumv(x):return tuple(map(sum,zip(*x)))


def right(M,mon):
    p=[cart(tuple(map(sp.Rational,M[i]["p_D4"]))) for i in mon]
    a=[sp.Matrix([list(map(sp.Rational,M[i]["p_A2"]))]) for i in mon]
    h=[tuple(map(sp.Rational,M[i]["H"])) for i in mon]
    h0=h.copy()
    for i in (0,1):h[i]=tuple(t+sp.S.Half for t in h[i])
    target=tuple(-t for t in sumv(p))
    need=tuple(-1-t for t in sumv(h0))
    spin=sp.Matrix([[sp.S.Half,sp.S.Half],[-sp.S.Half,-sp.S.Half]]+[[0,0]]*3)
    ghost=sp.Matrix([[-sp.S.Half],[-sp.S.Half],[-1],[0],[0]])
    opts=[]
    for i in (3,4):
        rr=[]
        for r in roots():
            if any(r[:2]):continue
            v=cart(r[2:6]);hh=r[6:]
            k=next(k for k in range(3) if hh[k])
            dp=dot(p[i],v)+h0[i][k]
            assert dp>=-1
            if dp==-1:rr.append((v,hh))
        opts.append(rr)
    gg=[];aopt=[]
    for (v,w),(vv,ww) in product(*opts):
        if add(v,vv)!=target or add(w,ww)!=need:continue
        pp=p[:3]+[add(p[3],v),add(p[4],vv)]
        hh=h[:3]+[add(h[3],w),add(h[4],ww)]
        g=sp.Matrix(5,5,lambda i,j:dot(pp[i],pp[j])+dot(hh[i],hh[j])+
                    (a[i]*CARTAN[0].inv()*a[j].T)[0])+spin*spin.T-ghost*ghost.T
        gg.append(g);aopt.append(((v,w),(vv,ww)))
    assert len(gg)==3
    b=sp.Matrix(5,5,lambda i,j:0 if i==j else min(g[i,j] for g in gg))
    B=b.copy();B[3,4]+=1;B[4,3]+=1
    j=4 if mon==MONS[0] else 3
    P=(Z[0]-Z[1])*(Z[2]-Z[j])
    assert -2*sp.ones(5,1)-B*sp.ones(5,1)==sp.Matrix([int(i in (0,1,2,j)) for i in range(5)])
    for sign,flip in product((1,-1),(False,True)):
        dic1,dic3=current_coeffs(sign,flip)
        co=[]
        for aa in aopt:
            ps=[];hs=[];c=1
            for i in range(5):
                if i>=3:
                    v,hh=aa[i-3];c*=(dic1 if hh[0] else dic3)[v];ps.append(v);hs.append(hh)
                ps.append(p[i]);hs.append(h[i])
            co.append(csimp(c*sp.exp(sp.I*sp.pi*(phase(ps)+phase(hs)))))
        assert all(co)
        pol=sum(csimp(c/co[0])*sp.prod((Z[i]-Z[k])**(g[i,k]-b[i,k])
                for i,k in combinations(range(5),2)) for c,g in zip(co,gg))
        rp,rem=sp.div(sp.expand(pol),Z[3]-Z[4],*Z)
        assert rem==0
        ap=sp.Poly(sp.expand((rp-rp.xreplace({Z[0]:Z[1],Z[1]:Z[0]}))/2),*Z)
        pp=sp.Poly(P,*Z);v=csimp(ap.LC()/pp.LC())
        assert v!=0 and (ap-v*pp).is_zero
        print("right alternating coefficient",mon,sign,flip,v,flush=True)
    # Right residual is a covariant degree-(1,1,1,1) bracket polynomial.
    # Three bracket products span it; check the last representative exactly.
    x,y,z,t=(Z[i] for i in (0,1,2,j))
    basis=[(x-y)*(z-t),(x-z)*(y-t),(x-t)*(y-z)]
    pols=[sp.Poly(q,*Z) for q in [*basis,rp]]
    keys=set(m for q in pols for m,c in q.terms())
    assert sp.Matrix([[q.coeff_monomial(m) for q in pols] for m in keys]).rank()==2
    for pairs in (((0,1),(2,j)),((0,2),(1,j)),((0,j),(1,2))):
        A=B.copy()
        for k,l in pairs:A[k,l]+=1;A[l,k]+=1
        assert min(2*A[k,l]+2 for k,l in combinations(range(5),2))>=sp.Rational(1,3)
    return B


def cuts(G,K):
    dg=(K*G*K.T).inv();den=sp.ilcm(*(x.q for x in dg))
    vv=short_vectors_exact((den*dg).tolist(),int(2*den))
    assert len(vv)==2401
    tab=defaultdict(list)
    for v in vv:
        z=sp.Matrix([v]);a=z*dg*K;n=(z*dg*z.T)[0]
        tab[tuple(t%1 for t in a)].append((n,tuple(a)))
    assert len(tab)==256
    return tab


def left(frame,mon,B,tab):
    G,Q,H,Lf,Rf,K,M=frame
    ws=list(WEIGHTS)
    if mon==MONS[1]:ws[3],ws[4]=ws[4],ws[3]
    for i,w in zip(mon,ws):
        assert all(tuple(w[2*j:2*j+2]) in char(*M[i]["dynkin"][2*j:2*j+2]) for j in range(3))
    # For this reading C is conjugate colour, B is weak and A family.
    # Q and Hu use highest/lowest weak doublet weights; all VEVs are SM singlets.
    y=(0,0,sp.Rational(1,6),sp.Rational(1,3),-sp.Rational(2,3),
       sp.Rational(2,3),-1,-1,1,-1,1)
    Y=[dot(w[:2]+(w[2]+2*w[3],)+tuple(map(sp.Rational,M[i]["u1"])),y)
       for i,w in zip(mon,ws)]
    assert Y==([-sp.Rational(2,3),sp.S.Half,0,0,sp.Rational(1,6)]
               if mon==MONS[0] else [-sp.Rational(2,3),sp.S.Half,0,sp.Rational(1,6),0])
    p=sp.Matrix([list(w)+list(map(sp.Rational,M[i]["u1"])) for i,w in zip(mon,ws)])*Lf
    r=sp.Matrix([list(map(sp.Rational,M[i]["p_A2"]+M[i]["p_D4"])) for i in mon])*Rf
    assert not any(sp.ones(1,5)*p) and all(t==1 for t in (p*G*p.T).diagonal())
    j=4 if mon==MONS[0] else 3
    l=sp.zeros(5);sols={}
    for i,k in combinations(range(5),2):
        sec=(M[mon[i]]["sector"]+M[mon[k]]["sector"])%6
        pp=p.row(i)+p.row(k);rr=r.row(i)+r.row(k)
        norm=(pp*G*pp.T)[0]
        if sec%2:
            h=norm/2+sp.S.Half;x=B[i,k]+sp.ceiling(h-2-B[i,k])
        else:
            ss=tab[tuple((-x)%1 for x in pp+rr-sec*H)]
            n=min(t for t,a in ss);sols[i,k]=[a for t,a in ss if n==t]
            x=norm/2+n/2-2
        l[i,k]=l[k,i]=x
    diff=sp.zeros(5);diff[2,j]=diff[j,2]=1
    assert l==B+diff and -2*sp.ones(5,1)-l*sp.ones(5,1)==sp.Matrix([1,1,0,0,0])
    # Unique conformally covariant residual z0-z1, i.e. B times P.
    assert M[mon[4]]["sector"]==0 and M[mon[4]]["mult"]==1
    u=[v for n,v in tab[tuple((-x)%1 for x in p.row(4))] if n==1]
    aa,bb=sols[0,2],sols[1,3]
    assert list(map(len,(aa,bb,u)))==[2,2,2]
    rr=[(v,w,k) for v,w,k in product(aa,bb,u) if not any(sumv((v,w,k)))]
    assert len(rr)==2 and all(v==tuple(-t for t in w) for v,w in zip(*rr))
    # The two fusion contributions are mapped by the order-two projection.
    # Each nonzero ground intertwiner times a nonzero lattice cubic.
    A=l.copy();A[0,1]+=1;A[1,0]+=1
    assert min(2*A[k,l]+2 for k,l in combinations(range(5),2))>=sp.Rational(1,3)
    print("left unique bracket, nonzero neutral fusion orbit, margins >=1/3",mon,flush=True)


def main():
    F=frame();tab=cuts(F[0],F[5])
    for mon in MONS:
        B=right(F[-1],mon);left(F,mon,B,tab)
    print("two physical W5 up coefficients nonzero in orbit0",flush=True)

if __name__=="__main__":
    main()
