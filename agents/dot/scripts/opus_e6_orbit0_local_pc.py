"""Exact local PC refinement of the 18 kY=10/3 R6033 readings.

Run with High 94bcbb8 src/scripts on PYTHONPATH. This census is a
necessary screen only, not a physical amplitude proof. Requires
the dependencies of High's e6_orbit0_yukawa_degree.py.
"""
from collections import Counter
from fractions import Fraction
import sympy as sp

from opus_e6_orbit5_local_pc_global import Audit, roots, CARTAN, DEN
from e6_orbit0_yukawa_degree import Orbit0, readings, components, TERMS

EXPECTED={"up":(5,36),"down":(3,2),"down1":(5,96),"lepton":(5,24),"udd":(5,6)}


def main():
    A=Audit.__new__(Audit);M=Orbit0()
    A.M=[{**x,"dynkin":x["dynkin"]+[0]*4} for x in M.mult]
    C=sp.diag(*CARTAN).inv();A.opts=[]
    for x in A.M:
        p=sp.Matrix([list(map(sp.Rational,x["p_A2"]+x["p_D4"]))])
        h=list(map(sp.Rational,x["H"]));assert sum(h)==-1
        oo=[]
        for r in roots():
            k=next(k for k in range(3) if r[6+k]);dp=(p*C*sp.Matrix(r[:6]))[0]
            assert dp+h[k]>=-1
            if dp+h[k]==-1:oo.append(tuple(DEN*t for t in r))
        A.opts.append(tuple(oo))
    assert Counter(map(len,A.opts))=={5:38,3:10,6:8}
    rd=[r for r in readings() if r[3]==Fraction(10,3)];assert len(rd)==18
    for ix,reading in enumerate(rd):
        comp=components(M.mult,reading)
        for name,(degree,count) in EXPECTED.items():
            for n in range(3,degree+1):
                hit=M.terms(comp,name,n);pc=[];bose=[]
                for e,b in hit:
                    t=tuple(sum(q) for q in zip(*(M.label[i] for i in e+b)))
                    target=tuple(-x for x in t[8:14])+tuple(-DEN-x for x in t[14:17])
                    mon=tuple(sorted(e+b))
                    if min(target[6:])>=0 and A.allpc(mon,target):
                        pc.append((e,b))
                        if A.singlets(mon):bose.append((e,b))
                expected=count if n==degree else 0
                assert len(hit)==len(pc)==len(bose)==expected
                print(ix,name,n,len(hit),len(pc),len(bose),flush=True)
    print("All 18 canonical kY readings pass exact local-PC refinement",flush=True)


if __name__=="__main__":
    main()
