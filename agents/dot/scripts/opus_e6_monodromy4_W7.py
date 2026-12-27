"""Nonzero physical W7 by Cauchy determinant, scalar monodromy and fusion.

The analytic derivation is in OPUS-E6-4-W7.md.  Exact checks of the
Coxeter-frame momenta, cut bounds, fused ground states, and integrability
of every labelled boundary divisor. Use Opus-b R5031 src.
"""

import argparse
import pickle
from collections import Counter, defaultdict
from itertools import combinations

import sympy as sp
from opus_e6_monodromy4_F9 import all_right, sm_fields
from opus_e6_monodromy4_quartic_physical import (
    M,
    coord,
    picture_current,
)
from strings4d.leech import short_vectors_exact

MON = (57, 50, 51, 80, 7, 33, 38)


def cut_table(K):
    dg = (K * M * K.T).inv()
    den = sp.ilcm(*(x.q for x in dg))
    vv = short_vectors_exact((den * dg).tolist(), int(2 * den))
    assert len(vv) == 2401
    tab = defaultdict(list)
    for v in vv:
        z = sp.Matrix([v])
        a = z * dg * K
        n = (z * dg * z.T)[0]
        tab[tuple(t % 1 for t in a)].append((n, a))
    assert len(tab) == 256
    return tab


def sumrows(P, ix):
    return sum((P.row(i) for i in ix), sp.zeros(1, P.cols))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="trusted toral output")
    args = parser.parse_args()
    with open(args.input, "rb") as f0:
        data = pickle.load(f0)
    j = next(j for j in data if j[0] == (0, 0, 1, 0, 1, 1))
    fields = sm_fields(j)
    D, Q, H, K = all_right(j)
    G = sp.Matrix(j[2].tolist())
    P = sp.Matrix([fields[i][2] for i in MON]) * G.inv() * j[3]
    assert not any(sp.ones(1, 7) * P)
    right = [D[fields[i][0], tuple(map(sp.Rational, fields[i][1])), fields[i][2]] for i in MON]
    assert right == [
        (0, -2, 0, -1, -2, -3),
        (2, 2, 0, -1, -2, -3),
        (-2, 0, -3, 2, 1, 0),
        (0, 0, -3, 0, 3, 0),
        (0,) * 6,
        (0,) * 6,
        (0,) * 6,
    ]
    RP = sp.Matrix.vstack(
        *(
            coord([sp.Rational(x, 6) for x in r[:2]], [sp.Rational(x, 6) for x in r[2:]])
            for r in right
        )
    )
    # Picture changes on the three U2 currents produce one copy each of
    # the grade-one A2 roots. Their dot products with the three theta1
    # A2 momenta are 1/3 except one -2/3 in each row and column.
    roots = [(0, 1), (-1, -1), (1, 0)]
    ga = sp.Matrix([[2, -1], [-1, 2]])
    ta = sp.Matrix([r[:2] for r in right[:3]]) / 6
    ar = sp.Matrix(roots)
    assert ar * ga * ar.T == 3 * sp.eye(3) - sp.ones(3)
    assert ta * ga * ar.T == sp.ones(3) / 3 - sp.eye(3)
    assert not any(sp.ones(1, 3) * ar)
    # Right D4 picture change on theta3 is unchanged from the W4 proof.
    alpha = coord((0, 0), (1, 0, 0, 1))
    assert (RP.row(3) * M * alpha.T)[0] == sp.S.Half
    assert (sp.ones(1, 7) * RP + alpha).is_zero_matrix
    picture_current()
    # Determinant of the three right A2 PC factors, after cancelling
    # their Vandermonde, is the scalar R7 product. Pair exponents are
    # indexed as (s1,s2,v,theta3,U7,U33,U38).
    R7 = sp.zeros(7)
    for i, k, v in (
        (0, 1, sp.Rational(2, 3)),
        (0, 2, sp.Rational(1, 6)),
        (1, 2, sp.Rational(1, 6)),
        (0, 3, -sp.Rational(5, 6)),
        (1, 3, -sp.Rational(5, 6)),
        (2, 3, -sp.Rational(1, 3)),
    ):
        R7[i, k] = R7[k, i] = v
    for i in range(3):
        for k in (4, 5, 6):
            R7[i, k] = R7[k, i] = -sp.Rational(2, 3)
    assert R7 * sp.ones(7, 1) == -2 * sp.ones(7, 1)
    L = P * M * P.T
    assert tuple(L.diagonal()) == (1, 1, 1, 1, 2, 1, 2)
    assert tuple(L[4, :4]) == (sp.Rational(1,3),-sp.Rational(2,3),-sp.Rational(2,3),0)
    assert tuple(L[5, :4]) == (sp.Rational(1,3),-sp.Rational(1,6),-sp.Rational(1,6),0)
    assert tuple(L[6, :4]) == (-sp.Rational(2,3),sp.Rational(1,3),sp.Rational(1,3),0)
    assert (L[4,5],L[4,6],L[5,6]) == (0,-1,-1)
    assert all(t.q==1 for i in (4,6) for t in P.row(i))
    assert P.row(4)*Q==P.row(4) and P.row(6)*Q==P.row(6)
    tab = cut_table(K)

    def cut(ix):
        sector = sum(fields[MON[i]][0] for i in ix) % 6
        assert sector in (2, 4)
        p = sumrows(P, ix)
        # Right PC roots are in Gamma, so they cannot affect membership.
        base = p + sumrows(RP, ix) - sector * H
        sol = tab[tuple((-t)%1 for t in base)]
        return (p*M*p.T)[0]/2 + min(n for n,_ in sol)/2,sol

    # L/R after symmetrization is independent of the three y's.
    # x->0: cluster both s's and ANY ONE U, all three cases have
    # the lower bound h_L=7/3, and net R7 exponent -2/3.
    tests = [((0,1,i),sp.Rational(7,3),16) for i in (4,5,6)]
    # x->1 and infinity: pair cuts alone suffice.
    tests.extend([((1,2),sp.Rational(13,6),16),((1,3),sp.Rational(7,6),2)])
    for ix,w,n in tests:
        h,sol=cut(ix)
        assert h==w and len(sol)==n
        powers=sum(R7[i,k] for i,k in combinations(ix,2))
        assert w-len(ix)==powers
        print("scalar monodromy bound",ix,"hL",h,"R exponent",powers,flush=True)

    # U33 is a two-root orbit with anti norm 1 and zero right momentum.
    s33=tab[tuple((-t)%1 for t in P.row(5))]
    assert Counter(n for n,_ in s33)=={1:2}
    assert s33[0][1] == -s33[1][1]
    for n,z in s33:
        root=P.row(5)+z
        assert all(t.q==1 for t in root) and (root*M*root.T)[0]==2
    # A labelled nonzero limit: y38->s1, y7->s2, y33->v.
    # Full fused momenta (including A2 PC roots) and ground mass shells.
    PC=sp.Matrix.vstack(*(coord(r,(0,0,0,0)) for r in roots),alpha)
    fusedL=sp.Matrix.vstack(P.row(0)+P.row(6),P.row(1)+P.row(4),P.row(2)+P.row(5),P.row(3))
    fusedR=RP[:4,:]+PC
    fused=fusedL+fusedR
    assert not any(sp.ones(1,4)*fused)
    assert tuple((fusedL*M*fusedL.T).diagonal())==(sp.Rational(5,3),)*3+(1,)
    assert tuple((-fusedR*M*fusedR.T).diagonal())==(sp.Rational(23,18),)*3+(sp.Rational(3,2),)
    # Twisted ground weight after fusion on each theta1 is hL=hR=4/3
    # (before fusion h=1, right norm increased by 2/3).
    # Projector (I+Q)/2 sends Gamma to J*. The shifts and fused roots
    # explicitly implement the required fixed projections.
    for i,u in ((0,6),(1,4),(2,5)):
        assert fusedL.row(i)==P.row(i)+P.row(u)
        assert fusedR.row(i)==RP.row(i)+PC.row(i)
        assert (fusedL.row(i)*M*fusedL.row(i).T)[0]/2+sp.S.Half==sp.Rational(4,3)
        assert (-fusedR.row(i)*M*fusedR.row(i).T)[0]-(-RP.row(i)*M*RP.row(i).T)[0]==sp.Rational(2,3)
        # g^2 phase unchanged from original theta1.
        assert (2*(P.row(u)+PC.row(i))*M*H.T)[0]%1==0

    # At the fused x->1 cut (s2+v), the full even-sector lattice has
    # one +/- anti orbit of norm 1 and no lower momentum.
    base=fused.row(1)+fused.row(2)-2*H
    sol=tab[tuple((-t)%1 for t in base)]
    assert Counter(n for n,_ in sol)=={1:2} and sol[0][1]==-sol[1][1]
    assert all(t.q==1 for _,z in sol for t in -fused.row(1)-fused.row(2)-z-4*H)
    assert ((fusedL.row(1)+fusedL.row(2))*M*(fusedL.row(1)+fusedL.row(2)).T)[0]/2+sp.S.Half==sp.Rational(3,2)
    print("labelled fusion: h=4/3, unique even cut +/- norm1",flush=True)

    # Labelled L/R contains exactly this weight-zero rational factor,
    # after C(x)=C0/x and restoring the finite z_A-z_C=1.
    P7=sp.zeros(7)
    for i,k,v in ((4,0,1),(5,0,1),(6,1,1),(6,2,1),(4,6,-1),(5,6,-1),(0,1,-1),(0,2,-1)):
        P7[i,k]=P7[k,i]=v
    assert P7*sp.ones(7,1)==sp.zeros(7,1)
    E=2*R7+P7
    for n in (2,3):
        margins=[sum(E[i,k] for i,k in combinations(ix,2))+2*(n-1)
                 for ix in combinations(range(7),n)]
        assert min(margins)==(sp.Rational(1,3) if n==2 else 1)
        print("all labelled cut margins positive, cardinality",n,"min",min(margins),flush=True)
    # Complementary cuts have the same margin, since E row sums = -4.
    assert E*sp.ones(7,1)==-4*sp.ones(7,1)


if __name__=="__main__":
    main()
