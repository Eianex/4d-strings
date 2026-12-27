"""Independent exact canonical parent D / full stabilizer certificates.

Run after (or independently of) opus_e6_signed_2neighbor --witness.
Recomputes the supersymmetric Z3 parent: no simulated gauge operations,
all left lattice momenta of the a2 parent chiral shell are individual
weights, and the daughter a4 is its g-even projection. For a length-two
orbit an invariant scalar has equal norm on both momenta; relative phase
is immaterial to the off-diagonal D veto and single-target root-lock
eliminations. The equations are the canonical parent moment maps, not a
proof of the full N0 daughter potential or of parent matter F-flatness.
"""
import collections,itertools,json
from pathlib import Path
from fractions import Fraction as Fr
import sympy as sp
from strings4d import front_a3 as fa
from strings4d.leech import lll_gram,short_vectors_exact
from opus_e6_orbit0_signed_golay import verify_level,gravitini
from opus_e6_signed_2neighbor import origin,witness

def fq(q):return tuple(map(Fr,q))

def check():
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
    cert=json.loads((Path(__file__).parent.parent/'data/opus_e6_signed_2neighbor_D.json').read_text())
    for mode,rows in cert.items():
        qq=[];cc=[];weights=[];records=[]
        for row in rows:
            q=fq(row['q']);q1=fq(row['qprime']);v=sp.Rational(row['norm2']);assert v>0
            key=frozenset((q,q1));assert key in orbs;c=orbs[key];assert (sp.Matrix([c])*y)[0]==0 and not any(sm0*sp.Matrix(c))
            # Exact SM singlet: all eight root generators kill the individual lattice momenta.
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
        # Off-diagonal D for every root of full parent vanishes even
        # between distinct orbit components, independent of all phases.
        assert not any(tuple(a-b for a,b in zip(q,w)) in roots for q,w in itertools.combinations(qq,2))
        full=sp.zeros(1,22)
        for row,v in zip(rows,weights):full+=v*(sp.Matrix([fq(row['q'])])+sp.Matrix([fq(row['qprime'])]))/2
        target={'tree':sp.zeros(1,22),'minusparent':-T,'plusparent':T}[mode.removeprefix('F3_')];assert full==target
        if mode.startswith('F3_'):
            assert not any(tuple(-a-b for a,b in zip(q,w)) in exact for q,w in itertools.combinations_with_replacement(qq,2))
            assert not any(tuple(-a-b-c for a,b,c in zip(q,w,u)) in q0 for q,w,u in itertools.combinations_with_replacement(qq,3))
            # Degree 5 would require a sector1 chiral source; none exists.
            assert not any(r[0]==0 and (q,tuple(a-b for a,b in zip(r,sup)),k) in s[1] for q,r,k in s[1])
            print('every matter-F source through W5 vetoed by parent momentum+sector conservation',flush=True)
        assert sp.Matrix(qq).rank()==18 and sp.Matrix(cc).rank()==10
        # Single-target elimination in the action on v and CPT(v).
        # A nonzero root zero-mode for p·alpha=-1 has one nonzero
        # coefficient to p+alpha, by the untwisted left lattice OPE.
        dead=set(sm);done=False
        while not done:
            done=True
            for d in records:
                for v in d.values():
                    rem=v-dead
                    if len(rem)==1:dead.add(next(iter(rem)));done=False
        assert dead==roots
        print(mode,len(rows),'parent rank18, daughter rank10; all64 non-SM root generators eliminated; exact SM stabilizer; D target verified',flush=True)
    print('Parent a2 exact shell, g projection, both FI signs and zero canonical D passed. Matter F through W5 vetoed in F3 supports; W6+ matter F and N0 vacuum not claimed.',flush=True)

if __name__=='__main__':check()
