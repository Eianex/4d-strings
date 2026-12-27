"""Affine plane AG(2,3) of six-dimensional hypermultiplets and global form.

Companion to exact plane3 bulk certificate. The electric lattice includes
massive perturbative states, not only the anomaly-visible matter.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form,smith_normal_form
from strings4d.leech import lll_gram,short_vectors_exact,_int_row_reduce
from opus_e6_orbit0_W5_physical import frame
from opus_e6_orbit0_plane3_bulk import verify


def row_basis(X):
    den=sp.ilcm(*(x.q for x in X))
    return hermite_normal_form((den*X.T).applyfunc(int)).T/den


def factors(rs,G,P):
    X=sp.Matrix.vstack(*rs);M=X*G*X.T
    S=set(range(len(rs)));out=[]
    while S:
        todo=[S.pop()];H=set(todo)
        while todo:
            i=todo.pop();T={j for j in S if M[i,j]}
            S-=T;H|=T;todo.extend(T)
        out.append([rs[j]*P for j in sorted(H)])
    return out


def simple(rs):
    S=set(map(tuple,rs));pos={r for r in S if r>tuple(-t for t in r)}
    si=[sp.Matrix([r]) for r in pos
        if not any(tuple(x-y for x,y in zip(r,t)) in pos for t in pos)]
    return sp.Matrix.vstack(*sorted(si,key=lambda x:tuple(x)))


def latin(lm):
    assert set(lm)=={(i,j) for i in range(3) for j in range(3)}
    assert any(all(pc[lm[i,j]]==(i+pb[j])%3 for i,j in lm)
               for pb in permutations(range(3)) for pc in permutations(range(3)))


def check(G,rest,h,N,P,J,c,z,roots,good,un,tw):
    parent=factors(roots,G,P);fs=factors(good,G,P)
    Fs=[simple(f) for f in fs];rs=sp.Matrix.vstack(*Fs)
    gg=rs*G*rs.T;PP=P-G*rs.T*gg.inv()*rs
    par=[next(j for j,p in enumerate(parent) if tuple(f.row(0)) in set(map(tuple,p)))
         for f in Fs]
    offsets=[sum(f.rows for f in Fs[:i]) for i in range(len(Fs))]
    def classify(ps):
        Pp=sp.Matrix.vstack(*ps);A=Pp*G*rs.T
        detailed=[]
        for i,q in enumerate(A.tolist()):
            if min(q)<0:continue
            v=tuple(tuple(q[k:k+f.rows]) for k,f in zip(offsets,Fs))
            typ=tuple((j,w) for j,w in enumerate(v) if any(w));dim=1
            for j,w in typ:
                if len(w)==2:
                    assert w in ((1,0),(0,1));dim*=3
                elif len(w)==4:
                    assert sum(w)==1;dim*=8
                else:raise AssertionError(w)
            detailed.append((typ,dim,tuple(Pp.row(i)*PP)))
        assert sum(d for t,d,cw in detailed)==len(ps)
        # Reconstruct each minuscule weight orbit, not just highest
        # weight counts; verify every original weight and multiplicity.
        pool=Counter(tuple(p) for p in ps)
        for typ,dim,cw in detailed:
            qmax=[0]*rs.rows
            for j,w in typ:qmax[offsets[j]:offsets[j]+len(w)]=w
            p0=sp.Matrix([qmax])*gg.inv()*rs+sp.Matrix([cw])
            seen={tuple(p0)};stack=[p0]
            while stack:
                p=stack.pop()
                for r in range(rs.rows):
                    x=rs.row(r);q=p-(p*G*x.T)[0]*x;k=tuple(q)
                    if k not in seen:seen.add(k);stack.append(q)
            assert len(seen)==dim
            for a in seen:pool[a]-=1
        assert not any(pool.values())
        return detailed
    u,t=classify(un),classify(tw)
    cg=c*G*c.T
    Hu=sp.Matrix.vstack(*un,*tw);Vec=sp.Matrix.vstack(*(p*P for p in good))
    hh,vv=Hu*G*c.T,Vec*G*c.T
    M=hh.T*hh-vv.T*vv
    electric=row_basis(sp.Matrix.vstack(hh,vv))  # dual I coordinates
    full=row_basis(sp.Matrix.vstack(sp.eye(20),z))
    assert all(x.q==1 for x in electric*full.inv())
    idx=abs((electric*full.inv()).det())
    assert full.det() in (sp.Rational(1,3),-sp.Rational(1,3))
    X=full.T.inv()*c;Xg=X*G*X.T
    assert Xg.det()==81
    Xmass= electric.T.inv()*c

    # GS lattice spanned by a,b+,b- (a^2=8; b+^2=3,b-^2=-3)
    eta=sp.Matrix([[0,1],[1,0]])
    a=sp.Matrix([[-2,-2]]);bp=sp.Matrix([[1,sp.Rational(3,2)]])
    bm=sp.Matrix([[1,-sp.Rational(3,2)]])
    Ls=row_basis(sp.Matrix.vstack(a,bp,bm))
    assert Ls==sp.Matrix([[2,0],[1,sp.S.Half]])
    assert (Ls*eta*Ls.T).det()==-1
    assert all((a*eta*x.T)[0]%2==(x*eta*x.T)[0]%2 for x in (Ls.row(0),Ls.row(1)))
    def quantized(W):
        w=W*G*c.T*cg.inv()
        GG=W*G*W.T;MM=w*M*w.T
        # b(x,y)=(GG, MM/12−GG) in lightcone coordinates.
        # Test in the integral Ls basis, and half its diagonal.
        B1=3*GG/2-MM/12;B2=MM/6-2*GG
        return (all(x.q==1 for x in B1) and all(x.q==1 for x in B2)
                and all(x%2==0 for x in B1.diagonal()) and all(x%2==0 for x in B2.diagonal()))
    assert quantized(X)
    rootcoords=rs*G*X.T*Xg.inv()
    assert all(x.q==1 for x in rootcoords)
    if len(Fs)==10:
        # The hypermultiplets of nine A2 factors give AG(2,3);
        # the tenth A2 is pure gauge.
        eu=[tuple(j for j,w in typ) for typ,d,cw in u]
        et=[tuple(j for j,w in typ) for typ,d,cw in t]
        assert len(eu)==3 and len(et)==9 and all(len(e)==3 for e in eu+et)
        points=set().union(*map(set,eu+et));assert len(points)==9
        pure=next(iter(set(range(10))-points))
        assert Counter(tuple(sorted(x)) for e in eu+et for x in combinations(e,2))==Counter(combinations(sorted(points),2))
        assert all(len(set(par[j] for j in e))==1 for e in eu)
        assert all(len(set(par[j] for j in e))==3 for e in et)
        # Relabel conjugation independently in each A2: all twisted
        # triples have signs +++ and untwisted triples +/- all equal.
        sign={}
        for typ,dim,cw in t:
            for j,w in typ:
                v=1 if w==(1,0) else -1
                assert j not in sign or sign[j]==v
                sign[j]=v
        for typ,dim,cw in u:
            assert len({sign[j]*(1 if w==(1,0) else -1) for j,w in typ})==1
        aa,bb,cc=eu
        lm={}
        for e in et:
            i=next(i for i,x in enumerate(aa) if x in e)
            j=next(j for j,x in enumerate(bb) if x in e)
            k=next(k for k,x in enumerate(cc) if x in e)
            lm[i,j]=k
        latin(lm)
        # Rank over F3 of the line incidence code. The dual is
        # exactly the three-dimensional affine-linear function code.
        mat=[[int(i in edge) for i in sorted(points)] for edge in eu+et]
        r=0
        for col in range(9):
            k=next((k for k in range(r,len(mat)) if mat[k][col]%3),None)
            if k is None:continue
            mat[r],mat[k]=mat[k],mat[r]
            mat[r]=[(v*pow(mat[r][col],-1,3))%3 for v in mat[r]]
            for k in range(r+1,len(mat)):
                a0=mat[k][col];mat[k]=[(x-a0*y)%3 for x,y in zip(mat[k],mat[r])]
            r+=1
        assert r==6
        # All actual charges include one extra class relative to the
        # massless lattice. Massive untwisted representatives below.
        assert idx==3 and not quantized(Xmass)
        assert tuple(smith_normal_form(rootcoords.applyfunc(int),domain=sp.ZZ).diagonal())==(1,)*17+(3,)*3
        j=cg.inv();DL,_=lll_gram(j.tolist());DL=sp.Matrix(DL);j2=DL*j*DL.T
        cand=[]
        for v in short_vectors_exact(j2.tolist(),2):
            q=sp.Matrix([v])*DL
            if not any(q) or all(w.q==1 for w in q*electric.inv()):continue
            cand.append(((q*j*q.T)[0],q))
        nmin=min(n for n,q in cand);candidate=[q for n,q in cand if n==nmin]
        assert nmin==sp.Rational(2,3) and len(candidate)==6
        Q6=J*G*c.T
        _,V,r=_int_row_reduce(Q6.tolist());V=sp.Matrix(V);assert r==20
        low=V[:r,:]*Q6;assert abs(low.det())==1
        dual=low.inv()*V[:r,:]*J
        R=V[r:,:]*J;rg=-R*G*R.T
        assert R.rows==4 and not any(R*G*c.T)
        for q in candidate:
            p=q*dual;pl=q*j*c;pr=p-pl
            coeff=-pr*G*R.T*rg.inv();p0=p-coeff.applyfunc(sp.floor)*R
            t0=-(p0-pl)*G*R.T*rg.inv()
            b0=(-(p0-pl)*G*(p0-pl).T)[0]
            vs=[sp.Matrix([v])*R+p0 for v in short_vectors_exact(rg.tolist(),b0,center=list(-t0))]
            v=min((-(w-pl)*G*(w-pl).T)[0] for w in vs)
            w=next(w for w in vs if (-(w-pl)*G*(w-pl).T)[0]==v)
            assert v==sp.Rational(2,3) and (w*G*w.T)[0]==0
            assert w*rest**2!=w and w*rest**6==w
            # An actual physical massive state with external universal
            # oscillators NL=1, NR=1/2, in a length-three g² orbit.
            for f in range(10):
                hpair=pl*G*sp.Matrix.vstack(*fs[f]).T
                assert Counter(hpair)==({-1:2,0:2,1:2} if f==pure else {0:6})
            E2=row_basis(sp.Matrix.vstack(electric,q))
            assert abs((E2*full.inv()).det())==1
        print("AG(2,3): 12 lines, 4 per point; pure SU3 fundamental massive fixes index-three gap; "
              "actual centre Z3^3; quantized GS form",flush=True)
        from opus_e6_orbit0_plane3_golay_bridge import bridge
        bridge(G,rest,h,J,c,z,Fs,pure)
    else:
        assert len(Fs)==7 and len(u)==8 and len(t)==27 and idx==1 and quantized(Xmass)
        d4=next(i for i,f in enumerate(Fs) if f.rows==4)
        Uc=[(typ,sp.Matrix([cw])) for typ,dim,cw in u if not typ or typ[0][0]==d4]
        assert Counter(dim for typ,dim,cw in u)=={1:3,8:3,27:2}
        csets=defaultdict(list)
        for typ,dim,cw in t:
            assert dim==9 and len(typ)==2
            p=tuple(j for j,w in typ);assert par[p[0]]!=par[p[1]]
            csets[p].append(cw)
        cs=sorted({tuple(sorted(v)) for v in csets.values()})
        assert len(csets)==9 and len(cs)==3
        means=[sp.ones(1,3)*sp.Matrix(v)/3 for v in cs]
        A=sp.Matrix.vstack(*means)
        assert A*G*A.T==sp.Matrix([[4,-2,-2],[-2,4,-2],[-2,-2,4]])/9
        cols=[tuple(sorted(tuple(sp.Matrix([v])-m) for v in row)) for row,m in zip(cs,means)]
        assert cols[0]==cols[1]==cols[2]
        B=sp.Matrix(cols[0])
        assert B*G*B.T==sp.Matrix([[2,-1,-1],[-1,2,-1],[-1,-1,2]])/9
        assert not any(B*G*A.T)
        rows=sorted({par[p[0]] for p in csets}|{par[p[1]] for p in csets})
        groups=[tuple(i for i in range(len(Fs)) if par[i]==j and i!=d4) for j in rows]
        assert [len(g) for g in groups]==[3,3]
        lm={}
        for p,vs in csets.items():
            i=next(i for i,x in enumerate(groups[0]) if x in p)
            j=next(j for j,x in enumerate(groups[1]) if x in p)
            lm[i,j]=cs.index(tuple(sorted(vs)))
        latin(lm)
        eights=sp.Matrix.vstack(*(p for typ,p in Uc if typ))
        sing=sp.Matrix.vstack(*(p for typ,p in Uc if not typ))
        assert not any(eights*G*B.T) and not any(sing*G*A.T)
        assert set(tuple(eights.row(i)) for i in range(3))==set(tuple(-3*A.row(i)/2) for i in range(3))
        assert set(tuple(sing.row(i)) for i in range(3))==set(tuple(-3*B.row(i)) for i in range(3))
        assert all(Counter((eights*G*A.T).row(i))=={-sp.Rational(2,3):1,sp.Rational(1,3):2}
                   and Counter((sing*G*B.T).row(i))=={-sp.Rational(2,3):1,sp.Rational(1,3):2}
                   for i in range(3))
        Xr=X*G*rs.T;den=sp.ilcm(*(q.q for q in Xr))
        _,V,r=_int_row_reduce((den*Xr).tolist());V=sp.Matrix(V[r:])
        assert V.rows==4
        RR=sp.Matrix.vstack(rootcoords,V)
        assert tuple(smith_normal_form(RR.applyfunc(int),domain=sp.ZZ).diagonal())==(1,)*17+(3,6,6)
        print("D4 shadow: 9 pairs Latin labelled, charge product A2×A2; all charges massless generated, "
              "global quotient Z3×Z6²; quantized GS form",flush=True)


if __name__=="__main__":
    verify(frame()[:6],on_ray=check)
