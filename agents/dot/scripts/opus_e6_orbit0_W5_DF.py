"""Two exact canonical D and all-order matter-F supports for the W5 witnesses.

Input is the same pinned High reconstruction as orbit0_W5_physical.py.
This is not a vacuum-selection or light-mass theorem.
"""
from itertools import product
import sympy as sp
from opus_e6_orbit5_local_pc_global import char
from opus_e6_orbit0_W5_physical import frame, dot

Y=(0,0,sp.Rational(1,6),sp.Rational(1,3),-sp.Rational(2,3),
   sp.Rational(2,3),-1,-1,1,-1,1)
TARGETS=((30,(-1,0,0,0,0,0)),(31,(0,1,0,0,0,0)),
         (35,(-1,0,0,0,0,0)))
SUPPORTS=[TARGETS+((i,(2,-1,0,0,0,0)),) for i in (53,15)]


def verify(M):
    N=[];total=0
    for i,x in enumerate(M):
        u=tuple(map(sp.Rational,x["u1"]))
        if tuple(x["dynkin"][4:6])!=(0,0):continue
        for a,b in product(char(*x["dynkin"][:2]),char(*x["dynkin"][2:4])):
            if b[0]!=0:continue
            t=2*b[1];wb=char(*x["dynkin"][2:4])
            n=wb[b]-wb.get((2,b[1]-1),0)
            if n<=0:continue
            v=(*a,t,*u)
            if dot(v,Y)!=0:continue
            N.append((i,(*a,*b,0,0),v))
            total+=n*char(*x["dynkin"][:2])[a]*x["mult"]
    assert len(N)==65 and total==69
    B=sp.Matrix([v for i,w,v in N]).T
    for support in SUPPORTS:
        S=[next(j for j,(i,w,v) in enumerate(N) if (i,w)==t) for t in support]
        X=B[:,S]
        assert X.rank()==3 and X.nullspace()==[sp.ones(4,1)]
        assert len({i for i,w in support})==4
        assert all(M[i]["mult"]==1 for i,w in support)
        # Each multiplet activates a single weight: all off-diagonal
        # D terms vanish, and the Cartan sum is exactly zero.
        out=[]
        for j,(i,w,v) in enumerate(N):
            try:x,t=X.gauss_jordan_solve(-sp.Matrix(v))
            except ValueError:continue
            assert len(t)==1
            q=x.subs(t[0],0);q-=sp.ones(4,1)*min(q)
            if any(a.q!=1 for a in q):continue
            assert all(a>=0 for a in q)
            # Every solution is q+n(1,1,1,1), n>=0 integer.
            assert M[i]["R3"]%3==0
            out.append((j,tuple(q)))
        assert len(out)==15 and all(M[i]["R3"]%3==0 for i,w in support)
        # W has R3=1 (exact right momentum + H); all complete
        # neutral component sources have R3=0 including whole cycles.
        print("D canonical, all-order matter-F veto by R3",support,"15 neutral source classes",flush=True)


if __name__=="__main__":
    verify(frame()[-1])
