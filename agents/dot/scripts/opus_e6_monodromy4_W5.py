"""Seven physical W5 coefficients: one fixed current and four Q twists.

Analytic proof: the right grade-one A2 PC is unique, its y-exponents
coincide with those of the left fixed lattice current. A scalar
monodromy argument, followed by ground-state fusion and the unique
even-cut +/- orbit, proves the constant nonzero, as for W4/W7.
See OPUS-E6-4-F11.md. Use Opus-b R5031 src.
"""

import argparse
import pickle
from collections import Counter
from itertools import combinations

import sympy as sp
from opus_e6_monodromy4_F9 import all_right, sm_fields
from opus_e6_monodromy4_quartic_physical import M, coord
from opus_e6_monodromy4_W7 import cut_table

MONS = (
    (55,69,46,80,0),
    (59,73,50,80,1),
    (66,51,76,81,42),
    (66,77,51,80,42),
    (63,54,76,81,42),
    (63,77,54,80,42),
    (45,70,55,80,0),
)


def certify(j,fields,D,Q,H,K):
    G=sp.Matrix(j[2].tolist())
    tab=cut_table(K)
    for mon in MONS:
        mon=tuple(sorted(mon,key=lambda i:(fields[i][0]==0,fields[i][0],
                   D[fields[i][0],tuple(map(sp.Rational,fields[i][1])),fields[i][2]][2:]!=(0,-1,-2,-3))))
        P=sp.Matrix([fields[i][2] for i in mon])*G.inv()*j[3]
        rs=[D[fields[i][0],tuple(map(sp.Rational,fields[i][1])),fields[i][2]] for i in mon]
        assert [r[2:] for r in rs]==[(0,-1,-2,-3)]*2+[(-3,2,1,0),(-3,0,3,0),(0,0,0,0)]
        assert rs[0][:2]==rs[1][:2]==rs[2][:2]
        Rr=sp.Matrix.vstack(*(coord([sp.Rational(x,6) for x in r[:2]],
                                        [sp.Rational(x,6) for x in r[2:]]) for r in rs))
        rootD=coord((0,0),(1,0,0,1))
        rootA=coord([sp.Rational(-x,2) for x in rs[0][:2]],(0,0,0,0))
        assert not any(sp.ones(1,5)*(P+Rr)+rootD+rootA)
        assert all(t.q==1 for t in rootA)
        assert (Rr.row(0)*M*rootA.T)[0]==sp.Rational(2,3) # Lorentzian right sign
        Rr+=sp.Matrix.vstack(sp.zeros(3,28),rootD,rootA)
        assert all(x.q==1 for x in P.row(4)) and P.row(4)*Q==P.row(4)
        assert (2*(P.row(4)+rootA)*M*H.T)[0]%1==0
        L=P*M*P.T
        assert tuple(L[4,:4])==(-sp.Rational(2,3),)*3+(0,)
        for ix,rpow,nm in [((0,1,4),-sp.Rational(4,3),16),
                           ((1,2),-sp.S.Half,2),((1,3),-sp.Rational(5,6),2)]:
            pl=sum((P.row(i) for i in ix),sp.zeros(1,28))
            base=sum(((P+Rr).row(i) for i in ix),sp.zeros(1,28))-sum(fields[mon[i]][0] for i in ix)%6*H
            sol=tab[tuple((-x)%1 for x in base)]
            hmin=(pl*M*pl.T)[0]/2+min(n for n,_ in sol)/2
            assert len(sol)==nm and hmin-len(ix)==rpow
            if len(sol)==2:
                assert sol[0][1]==-sol[1][1]
        # Leading U current fusion on the first s gives a unique ground
        # of weight 4/3, preserving the sector1 projection.
        y=P.row(0)+P.row(4)
        assert (y*M*y.T)[0]/2+sp.S.Half==sp.Rational(4,3)
        print("W5 physical certificate",mon,flush=True)

    # R5 pair exponents, matches left y_i dependence; all boundary
    # margins strictly positive (complements have identical margin).
    R=sp.zeros(5)
    for i,k,v in ((0,1,0),(0,2,-sp.S.Half),(1,2,-sp.S.Half),
                  (0,3,-sp.Rational(5,6)),(1,3,-sp.Rational(5,6)),
                  (2,3,-sp.Rational(1,3))):
        R[i,k]=R[k,i]=v
    for i in range(3):R[i,4]=R[4,i]=-sp.Rational(2,3)
    assert R*sp.ones(5,1)==-2*sp.ones(5,1)
    assert min(2+2*R[i,k] for i,k in combinations(range(5),2))==sp.Rational(1,3)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",help="trusted toral output")
    args=parser.parse_args()
    with open(args.input,"rb") as f0:
        data=pickle.load(f0)
    j=next(j for j in data if j[0]==(0,0,1,0,1,1))
    fields=sm_fields(j)
    D,Q,H,K=all_right(j)
    certify(j,fields,D,Q,H,K)


if __name__=="__main__":
    main()
