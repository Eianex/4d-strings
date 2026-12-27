"""All-order perturbative matter-F veto using right A2^3 inner toralization.

Reproduce the exact parent shell and g-even daughter scalar orbits.
Use right ground momentum conservation and H charge of any sphere PC
insertion (not an assumption of generic zero superpotential coefficients).
The signed-count lattice screen is stronger than nonnegative completion.
The zero/physical FI supports leave an unbroken spectator SU3 in the
parent, SU2_4 in the N0 daughter. No daughter scalar potential claim.
"""
import collections,itertools,json
from pathlib import Path
from fractions import Fraction as Fr
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
from strings4d import front_a3 as fa
from strings4d.leech import lll_gram,short_vectors_exact
from opus_e6_orbit0_signed_golay import verify_level,gravitini
from opus_e6_signed_2neighbor import origin,witness
from opus_e6_orbit0_plane3_bulk import kernel
from opus_e6_orbit0_plane3_affine_gauge import simple

def fq(q):return tuple(map(Fr,q))

def rebuild():
    o,S,gs,ys=witness(origin());G=o.gram_l-o.gram_r;h=sp.Matrix([o.h]);A=o.A
    p=fa.Orbifold(3,o.gram_l,o.gram_r,A**2,[2*x for x in o.h],[],[Fr(1,3)]*3,[2*x for x in o.v]);verify_level(p)
    s=fa.spectrum(p);assert tuple(sum(st.values()) for st in s.values())==(664,756,756)
    assert p.closure_defect()<1e-8 and gravitini(p)==(1,0,0) and fa.tachyons(p)==0
    M=sp.Matrix(p.I.G.tolist());mi=M.inv();Q=p.I.basis;P=o.I.basis;pr=mi*Q*G*P.T;ac=mi*Q*A*G*Q.T
    assert M.det()==27 and ac**2==sp.eye(M.rows) and Q*o.gram_r*Q.T==sp.zeros(22)
    # all parent a2 chiral weights are ground states with p^2=2, D=1.
    z=4*h*G*Q.T;V,_=lll_gram(mi.tolist());V=sp.Matrix(V);K=V*mi*V.T;cen=(z*V.inv()).applyfunc(lambda a:a%1)
    sh=short_vectors_exact(K.tolist(),2,center=list(-cen));exact=collections.Counter(fq((sp.Matrix([u])+cen)*V) for u in sh if ((sp.Matrix([u])+cen)*K*(sp.Matrix([u])+cen).T)[0]==2)
    qs=collections.Counter({(q,r,k):nn for (q,r,k),nn in s[2].items() if r[0]==0});assert exact==collections.Counter({q:nn for (q,r,k),nn in qs.items() if k==1}) and len(exact)==378
    ds=collections.Counter({(q,r,k):nn for (q,r,k),nn in S[4].items() if r[0]==0});left=ds.copy();seen=set();orbs={}
    for (q,r,k),nn in qs.items():
        if (q,r,k) in seen:continue
        q1=fq(sp.Matrix([q])*ac);assert qs[q1,r,k]==nn;seen|={(q,r,k),(q1,r,k)}
        c=fq(sp.Matrix([q])*pr);assert c==fq(sp.Matrix([q1])*pr)
        if q1!=q:
            left[c,r,k]-=nn;assert left[c,r,k]>=0;orbs[frozenset((q,q1))]=c
    for (q,r,k),nn in qs.items():
        if fq(sp.Matrix([q])*ac)!=q:continue
        c=fq(sp.Matrix([q])*pr);nt=left[c,r,k];assert 0<=nt<=nn
        if nt:orbs[frozenset((q,))]=c;left[c,r,k]-=nt
    assert not any(left.values()) and len(orbs)==185 and sum(len(k)==1 for k in orbs)==39
    # Identify chiral untwisted fields by the actual unbroken supercharge.
    rscalar=next(r for q,r,k in s[2] if r[0]==0);rferm=next(r for q,r,k in s[2] if r[0]==-Fr(1,2));sup=tuple(a-b for a,b in zip(rscalar,rferm))
    ch0={(q,r,k):nn for (q,r,k),nn in s[0].items() if r[0]==0 and (q,tuple(a-b for a,b in zip(r,sup)),k) in s[0]}
    q0={q for q,r,k in ch0};assert len(q0)==24 and sum(ch0.values())==72
    roots=set(q for a,st in fa.gauge_bosons(s).items() for q,k in st if any(q));assert len(roots)==72 and sum(sum(st.values()) for st in fa.gauge_bosons(s).values())==94
    assert all((sp.Matrix([q])*mi*sp.Matrix(q))[0]==2 for q in roots)
    cub,lin=fa.anomaly_tensors(fa.weyl_fermions(s));T=sp.Matrix([[lin[i] for i in range(22)]])
    assert T*ac==T and all(12*v==lin[i]*M[j,k]+lin[j]*M[i,k]+lin[k]*M[i,j] for (i,j,k),v in cub.items())
    y=sp.Matrix([-1,0,0,-1,1,sp.S.Half,sp.Rational(1,3),-1,-sp.Rational(2,3),-1,-1,0,0,0]);assert y in ys and (T*pr*y)[0]==0
    C0=gs[0][2];W0=gs[1][2];sm0=sp.Matrix.vstack(C0,W0[:1,:]);rho=sm0*P*G*Q.T
    sm={fq(rho.row(i)) for i in range(3)};sm.add(fq(rho.row(0)+rho.row(1)));sm|={tuple(-a for a in q) for q in sm};assert sm<=roots and len(sm)==8
    return o,S,gs,ys,p,s,M,Q,P,pr,ac,orbs,roots,T,y,sm,exact,ch0

def right_frame(o,p,s,M,Q,exact):
    GL,GR,A=o.gram_l,o.gram_r,o.A;G=GL-GR;mi=M.inv();h=sp.Matrix([o.h])
    RR=kernel(GL);rg=RR*GR*RR.T;V,_=lll_gram(rg.tolist());RR=sp.Matrix(V)*RR;rg=RR*GR*RR.T
    rs=[sp.Matrix([u])*RR for u in short_vectors_exact(rg.tolist(),2) if any(u)];R=sp.Matrix.vstack(*rs);M0=R*GR*R.T;left=set(range(len(rs)));fs=[]
    while left:
        todo=[left.pop()];H=set(todo)
        while todo:
            i=todo.pop();ss={j for j in left if M0[i,j]};left-=ss;todo.extend(ss);H|=ss
        F=simple([rs[i] for i in sorted(H)]);assert F.rows==2 and F*GR*F.T==sp.Matrix([[2,-1],[-1,2]]);fs.append(F)
    assert len(fs)==3
    fs.sort(key=lambda F:2 if any(F[:,24:]) else 1 if F*A**3==F else 0)
    assert not any(fs[0][:,24:]) and fs[0]*A**3==-fs[0] and fs[1]*A**3==fs[1] and any(fs[2][:,24:])
    # In each A2_1 factor g² is a Coxeter Weyl element. Its order3
    # SU3 representative is diagonalizable with eigenvalues 1,w,w²;
    # inner conjugation preserves the integrable-module/glue coset.
    # Any central ambiguity permutes these three eigenvalues and thus
    # the three labels below. Lorentzian right shift sign is negative.
    nu=[];wg=[];lab=[]
    for F in fs:
        w=(F.row(0)+F.row(1))/3;wg.append(w);fw=(2*F.row(0)+F.row(1))/3;nu.append([j*fw for j in range(3)])
        tri=[F.row(0),F.row(1),-F.row(0)-F.row(1)];ll=[]
        for mu in nu[-1]:
            q=[i for i,r in enumerate(tri) if all(x.q==1 for x in (r/3-2*w-mu)*GR*F.T*(F*GR*F.T).inv())];assert len(q)==1;ll.append(q[0])
        lab.append(ll);assert all((w*GR*r.T)[0]%1==sp.Rational(1,3) for r in tri)
    W=sum(wg,sp.zeros(1,28));H=2*h+W;vv=sum(v*v for v in p.v)
    assert all(x.q==1 for x in 3*H) and (3*((H*G*H.T)[0]-vv)/2)%1==0
    cosets=[(z,sum((nu[i][j] for i,j in enumerate(z)),sp.zeros(1,28))) for z in itertools.product(range(3),repeat=3)]
    labels={};r=next(r for q,r,k in s[2] if r[0]==-Fr(1,2));rf=sum(a*b for a,b in zip(r,p.v));hh=(H*G*H.T)[0]
    for q in sorted(exact):
        pL=sp.Matrix([q])*mi*Q;lam=pL-4*h;cand=[z for z,mu in cosets if all(x.q==1 for x in lam+mu)];assert len(cand)==1
        ll=tuple(lab[i][a] for i,a in enumerate(cand[0]));r0=sp.zeros(1,28)
        for i,j in enumerate(ll):
            F=fs[i];tri=[F.row(0),F.row(1),-F.row(0)-F.row(1)];r0+=tri[j]/3
        assert (r0*GR*r0.T)[0]==sp.Rational(2,3) and all(x.q==1 for x in pL+r0-2*H)
        # Toral phase from exact shifted lattice and fermion insertion.
        assert ((pL+r0)*G*H.T)[0]%1==(hh-vv-rf)%1
        labels[q]=ll
    assert len(labels)==378
    print('right toral lift: unique ground momenta for all 378 left weights, exact glue and projection phase',flush=True)
    return labels,fs

def check():
    o,S,gs,ys,p,s,M,Q,P,pr,ac,orbs,roots,T,y,sm,exact,ch0=rebuild();labels,fs=right_frame(o,p,s,M,Q,exact);mi=M.inv()
    rscalar=next(r for q,r,k in s[2] if r[0]==0);rferm=next(r for q,r,k in s[2] if r[0]==-Fr(1,2));sup=tuple(a-b for a,b in zip(rscalar,rferm))
    ch={a:{(q,r) for q,r,k in s[a] if r[0]==0 and (q,tuple(x-y for x,y in zip(r,sup)),k) in s[a]} for a in (0,1,2)};assert len(ch[0])==72 and not ch[1] and len(ch[2])==378
    # A W with 3k twisted chiral fields and m_j untwisted fields in
    # plane j needs d_j=k-1+m_j picture changes with H=-s_j, no extra
    # opposite PCs since sum |d_j| would exceed N-3. For each plane
    # the PC root vectors are exactly the negatives of the ground
    # triangle (their g² eigenphase is omega). Right Cartan neutrality
    # means n_ij-3*PC_ij=1-m_j, hence n_ij+m_j=1 (mod 3).
    # This necessary condition is enough: no source in the integer
    # lattice generated by [3 q, nine right-label indicators], with
    # 3Z on each indicator. Not a signed/nonnegative approximation.
    def label(q):return tuple(int(i==k) for k in labels[q] for i in range(3))
    def vec(q):return tuple(int(3*x) for x in q)+label(q)
    def tar(a,q,r):
        cc=[1]*9
        if a==2:cc=[x-y for x,y in zip(cc,label(q))]
        else:
            assert a==0;j=next(i for i,u in enumerate(r[1:]) if u);cc[3*j:3*j+3]=[0]*3
        return tuple(-int(3*x) for x in q)+tuple(cc)
    data=json.loads((Path(__file__).parent.parent/'data/opus_e6_signed_2neighbor_toralF.json').read_text())
    spectator_roots={q for q in roots if not any(proj for proj in q[:-2])};assert len(spectator_roots)==6
    for mode0,rows in data.items():
        mode=int(mode0);qq=[];cc=[];weights=[];records=[]
        for row in rows:
            q=fq(row['q']);q1=fq(row['qprime']);v=sp.Rational(row['norm2']);assert v>0
            key=frozenset((q,q1));assert key in orbs;c=orbs[key];assert (sp.Matrix([c])*y)[0]==0
            assert all(tuple(x+a for x,a in zip(u,b)) not in exact for u in key for b in sm)
            qq.extend(key);cc.append(c);weights.append(v)
            for sgn in (1,-1):
                d=collections.defaultdict(set)
                for u in key:
                    p0=tuple(sgn*x for x in u);l=sp.Matrix([p0])*mi
                    for a in roots:
                        j=(l*sp.Matrix(a))[0];assert j!=-2
                        if j==-1:d[tuple(x+b for x,b in zip(p0,a))].add(a)
                assert all(not(v&sm) for v in d.values());records.append(d)
        full=sp.zeros(1,22)
        for row,v in zip(rows,weights):full+=v*(sp.Matrix([fq(row['q'])])+sp.Matrix([fq(row['qprime'])]))/2
        assert full==mode*T and sp.Matrix(cc).rank()==10
        assert not any(tuple(a-b for a,b in zip(q,w)) in roots for q,w in itertools.combinations(qq,2))
        # All 450 physical chiral fields (not just SM neutral) tested by
        # exact HNF, integer divisibility, and full charge constraint.
        R=sp.Matrix([vec(q) for q in qq]);mod=sp.zeros(9,22).row_join(3*sp.eye(9));B=hermite_normal_form(sp.Matrix.vstack(R,mod).T);rr=B.T.rref()[1];P0=B[list(rr),:].inv()
        for a,rs in ch.items():
            for q,r in rs:
                t=sp.Matrix(tar(a,q,r));z=P0*t[list(rr),:];assert B*z!=t or any(v.q!=1 for v in z)
        dead=set(sm);done=False
        while not done:
            done=True
            for d in records:
                for v in d.values():
                    rem=v-dead
                    if len(rem)==1:dead.add(next(iter(rem)));done=False
        left=set(roots)-dead
        # For true parent FI convention, chiral matter is helicity -1/2,
        # trace = -T (T uses fa.weyl_fermions, helicity +1/2).
        # Hence physical canonical FI target is +T. The -T support is
        # an additional algebraic witness, not a physical FI solution.
        if mode in (0,1):
            assert left==spectator_roots and sp.Matrix(qq).rank()==16 and all(not any(q[-2:]) for q in qq)
            # Parent residual SU3 spectator; daughter's Chevalley involution
            # fixes its 3-dimensional SU2 (embedding index4).
        else:assert not left and sp.Matrix(qq).rank()==18
        print('target',mode,'support',len(rows),'rank',sp.Matrix(qq).rank(),'aug rank',B.rank(),'all-order parent F veto, residual parent roots',len(left),flush=True)

if __name__=='__main__':check()
