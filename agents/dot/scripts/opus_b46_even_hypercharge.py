"""Full Cartan representation read-out of the B46 even Wilson witness."""
from collections import Counter
from fractions import Fraction as F

import sympy as sp
from opus_b46_even_project import engines, projected, traces


def readout(ts, es, old, p):
    ib=es[0].I.basis*p
    cf=old.I.basis*ib.T*(ib*ib.T).inv()
    assert cf*ib==old.I.basis
    trip=((-F(1,3),F(1,3)),(F(2,3),F(1,3)),(-F(1,3),-F(2,3)))
    # Symmetric square of the conjugate representation has six weights,
    # including the three triplet weights once each.
    anti=tuple(tuple(-x for x in q) for q in trip)
    def symmetric_square(w):
        return Counter(tuple(x+y for x,y in zip(u,v,strict=True))
                       for j,u in enumerate(w) for v in w[j:])
    six,sixbar=symmetric_square(trip),symmetric_square(anti)
    assert all(sixbar[q]==1 for q in trip)
    reps={'3':Counter(trip),'3b':Counter(anti),'6':six,'6b':sixbar}
    for a,c in ((-1,1),(1,-1)):
        st,bad=projected(ts,(1,a,c))
        assert not bad
        gross=Counter()
        joint=Counter()
        r2=sp.Matrix([[1 if a==-1 else 0,0,0,0,0,-1]])
        gi=old.I.Ginv
        assert (r2*gi*r2.T)[0]==F(1,3)
        w2=2*r2*gi/(r2*gi*r2.T)[0]
        for ss in st.values():
            for (q,r,_),n in ss.items():
                if r[0]==-F(1,2):
                    v=tuple(F(z) for z in cf*sp.Matrix(q))
                    gross[(v[1],v[4]),-2*v[2]-v[3],(v[0],v[3],v[5])]+=n
                    joint[(v[1],v[4]),-2*v[2]-v[3],F((w2*sp.Matrix(v))[0])]+=n
        # The two nontrivial centre classes do not contain adjoints or
        # decuplets. Every nontrivial-centre weight is in one of 3,3b,6,6b.
        ww=set().union(*(set(d) for d in reps.values()))
        assert all(q in ww for q,_,_ in gross if any(x.denominator==3 for x in q))
        # Decompose weak spins by outermost weight and colour sextets before
        # triplets; reconstruct every nontrivial-centre weight exactly.
        out=Counter()
        residual=Counter({k:v for k,v in gross.items() if k[0] in ww})
        for z in sorted({k[2] for k in residual}):
            for w in (3,2,1,0):
                for name in ('6','6b','3','3b'):
                    weights=reps[name]
                    n=min(residual[q,w,z]//m for q,m in weights.items())
                    assert n>=0
                    if n:
                        out[name,w+1,z]=n
                        for q,m in weights.items():
                            for u in range(-w,w+1,2):
                                residual[q,u,z]-=n*m
        assert all(n==0 for n in residual.values())
        print('signs',a,c,'charged reps',dict(out),flush=True)
        # Exact character for SU3 x SU2 x SU2' on both nontrivial
        # centre classes. No other colour factor exists.
        target=Counter()
        for name,d1,d2,n in (('3',2,1,6),('3',1,2,6),
                             ('3b',1,1,3),('6b',1,1,3)):
            for q,m in reps[name].items():
                for w in range(1-d1,d1,2):
                    for z in range(1-d2,d2,2):
                        target[q,w,z]+=n*m
        assert target==Counter({k:v for k,v in joint.items() if k[0] in ww})
        qz=(F(-1 if a==-1 else 2,3),-F(1,3),-F(1,3))
        uz=(F(1 if a==-1 else -2,3),-F(2,3),F(1,3))
        assert {k:n for k,n in out.items() if k[0]=='3b'}=={('3b',1,uz):3}
        assert {k:n for k,n in out.items() if k[1]==2 and k[0] in ('3','3b')}=={('3',2,qz):6}
        # Y is any Cartan generator commuting with the inherited SU3
        # and SU2, even allowing the extra A1 to break; Y=(a,0,0,b,0,c).
        T=sp.Matrix([sum(n*q[j] for ss in st.values() for (q,r,_),n in ss.items()
                         if r[0]==-F(1,2)) for j in range(6)])
        t=cf*T
        # Unique antitriplet's projection to the complement of colour,
        # even allowing either weak A1 or both to break.
        ufull=sp.Matrix([uz[0],0,-uz[1]/2,uz[1],0,uz[2]])
        assert t==-36*ufull
        assert all(gross[q,0,uz]==3 for q in anti)
        # Thus Tr(Y)=0 implies Y(antitriplet)=0 without using Q=1/6.
        rows=sp.Matrix([qz,[t[i] for i in (0,3,5)]])
        sol=rows.gauss_jordan_solve(sp.Matrix([F(1,6),0]))[0]
        assert (sp.Matrix([uz])*sol)[0]==0
        print('anomaly-free Y parameters',tuple(sol),'antitriplet Y',0,flush=True)


def main():
    es,old,p,tau=engines()
    readout(traces(es,tau),es,old,p)


if __name__=='__main__':
    main()
