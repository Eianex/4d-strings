"""Rank-seven strict orbit0 support, physical light quark ranks and
all-order perturbative operator vetoes via exact augmented lattice.

Read-only High reconstruction as orbit0_W5_all_physical.py. All
integer membership checks exact; the support was found by a
component MILP, but feasibility and statements below are exact
certificates independent of any optimizing solver.
"""
from collections import Counter,defaultdict
from itertools import product,combinations,combinations_with_replacement,permutations
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

from opus_e6_orbit0_W5_physical import frame,cuts
from opus_e6_orbit0_W5_light import spectrum,pick,cubic
from opus_e6_orbit0_W5_all_physical import verify_all

S=(6,7,17,23,28,29,34,36,43,63,64)
W=(1,1,1,1,2,1,2,1,1,2,1)
MI=(10,11,27,29,30,31,32,33,35,53,54)


def verify(FR,M,physical):
    F=spectrum(M)
    ni=pick(F,(0,0),0,0)
    N=[(F[i][0],(*F[i][1],*F[i][2],0,0),F[i][4]) for i in ni]
    assert len(N)==65 and sum(F[i][-1] for i in ni)==69
    assert tuple(N[i][0] for i in S)==MI
    X=sp.Matrix([N[j][2] for j in S]).T
    assert X.rank()==7 and not any(X*sp.Matrix(W))
    assert len(set(MI))==len(MI) and all(M[i]["mult"]==1 for i in MI)
    # Each nonzero weight belongs to one active component in each multiplet.
    # Weak adjoint (54) is the neutral SU2-singlet Cartan direction.
    # Its Cartan and off-diagonal D vanish; all others single weight.
    assert N[64][1]==(0,)*6 and not any(N[64][2])
    B=(sp.Matrix([v for i,w,v in N]).T*6).applyfunc(int)
    D=sp.zeros(B.rows+3,3);D[-3:,:]=sp.diag(6,3,6)
    E=B.col_join(sp.Matrix([[M[i][k] for i,w,v in N] for k in ("sector","R3","R6")]))
    H=hermite_normal_form(E[:,S].row_join(D))
    def contains(q):
        try:x,t=H.gauss_jordan_solve(sp.Matrix(q))
        except ValueError:return False
        return all(a.q==1 for a in x)
    def target(ids,q):
        return [*(-6*x for x in q),-sum(M[i]["sector"] for i in ids),
                1-sum(M[i]["R3"] for i in ids),4-sum(M[i]["R6"] for i in ids)]
    assert not any(contains(target((i,),v)) for i,w,v in N)
    # Adding 6W to any signed completion preserves all discrete
    # charges and makes it nonnegative. The augmented integer
    # lattice characterizes all-order charge/sector/R completion.
    assert not any(B[:,S]*sp.Matrix(W))
    print("rank7 canonical D, no matter F source in augmented lattice",flush=True)
    def allowed(es):
        ids=[F[i][0] for i in es];q=tuple(map(sum,zip(*(F[i][4] for i in es))))
        return contains(target(ids,q))
    Qs=pick(F,(1,0),1,"1/6");Qb=pick(F,(0,1),1,"-1/6")
    u=pick(F,(0,1),0,"-2/3");d=pick(F,(0,1),0,"1/3")
    Dd=pick(F,(1,0),0,"-1/3")
    Hu=pick(F,(0,0),1,"1/2");Hd=pick(F,(0,0),1,"-1/2")
    e=pick(F,(0,0),0,1);eb=pick(F,(0,0),0,-1)
    Q=[i for i in Qs if F[i][0]==3]
    dl=[i for i in d if M[F[i][0]]["sector"]==1]
    Dl=[i for i in Dd if F[i][0]==3]
    assert (len(Q),len(Qb),len(u),len(dl),len(Dl))==(3,3,3,6,3)
    assert not pick(F,(1,0),0,"2/3")
    assert not any(allowed((i,j)) for i,j in product(Hu,Hd))
    assert not any(allowed((i,j)) for i,j in product(e,eb))
    assert not any(allowed((i,j)) for i,j in product(dl,Dd))
    # Leading Q mass exactly the previously proved adjoint couplings.
    hits=[]
    for i,j,k in product(Qs,Qb,S):
        ids=(F[i][0],F[j][0],N[k][0])
        if any(sum(v) for v in zip(F[i][4],F[j][4],N[k][2])):continue
        if sum(M[t]["sector"] for t in ids)%6:continue
        if any(sum(map(sp.Rational,v))!=-1 for v in zip(*(M[t]["H"] for t in ids))):continue
        if any(sum(map(sp.Rational,v)) for v in zip(*(M[t]["p_A2"]+M[t]["p_D4"] for t in ids))):continue
        hits.append((i,j,k))
    assert len(hits)==4 and all(F[i][0]==52 for i,j,k in hits)
    assert Counter(k for i,j,k in hits)=={63:1,64:3}
    tab=cuts(FR[0],FR[5])
    cubic(FR,M,(52,13,53),[(-1,1,1,0,-1,0),(-1,0,-1,0,1,0),(2,-1,0,0,0,0)],tab)
    cubic(FR,M,(52,13,54),[(1,0,-1,1,-1,0),(-1,0,-1,0,1,0),(0,0,2,-1,0,0)],tab)
    # The same SU3 invariant couples the weak-singlet D component
    # (Cartan eigenvalue -2, rather than +1): three T_theta3 D pairs
    # also become massive, and every theta1 antiquark d remains light.
    kinds={"udd":product(u,combinations(dl,2)),
           "uude":product(combinations(u,2),dl,e),
           "QQQL":product(combinations_with_replacement(Q,3),Hd),
           "QQD":product(combinations_with_replacement(Q,2),Dl),
           "ueD":product(u,e,Dl),
           "QLd":product(Q,Hd,dl),
           "LLe":product(combinations(Hd,2),e)}
    raw={}
    for name,it in kinds.items():
        raw[name]=sum(allowed(tuple(j for x in ee for j in (x if isinstance(x,tuple) else (x,))))
                      for ee in it)
    assert all(raw[k]==0 for k in ("udd","uude","QQQL","QQD","LLe"))
    print("all-order light-operator lattice screen",raw,flush=True)
    # Full leading charge/sector/R screen, not just physical subset.
    def terms(rows,cols,hs):
        out=defaultdict(list)
        for a,b,c in product(rows,cols,hs):
            q=tuple(map(sum,zip(F[a][4],F[b][4],F[c][4])))
            for i,j in combinations_with_replacement(S,2):
                if any(sum(v) for v in zip(q,N[i][2],N[j][2])):continue
                ids=(F[a][0],F[b][0],F[c][0],N[i][0],N[j][0])
                if sum(M[k]["sector"] for k in ids)%6:continue
                if sum(M[k]["R3"] for k in ids)%3!=1:continue
                if sum(M[k]["R6"] for k in ids)%6!=4:continue
                if M[N[i][0]]["sector"]==1:mon=(F[b][0],F[c][0],N[i][0],N[j][0],3)
                elif M[N[j][0]]["sector"]==1:mon=(F[b][0],F[c][0],N[j][0],N[i][0],3)
                else:mon=None
                out[a,b].append((c,i,j,mon))
        return out
    def certify(rows,cols,hs,key):
        mm=terms(rows,cols,hs);found=[]
        for p in permutations(cols):
            for ts in product(*(mm.get((i,j),[]) for i,j in zip(rows,p))):
                kk=(tuple(sorted(c for c,i,j,mon in ts)),
                    tuple(sorted(t for c,i,j,mon in ts for t in (i,j))))
                if kk==key:found.append((p,ts))
        assert len(found)==1
        assert all(mon in physical for c,i,j,mon in found[0][1])
        print("physical unique determinant monomial",rows,cols,key,found[0],flush=True)
    # All fields are identified in the exact spectrum by label and weight.
    assert F[4][0]==F[6][0]==F[8][0]==3
    assert [F[j][0] for j in (38,39,37,40,41)]==[19,20,18,21,22]
    assert [F[j][0] for j in (82,76,78,88)]==[40,37,38,43]
    # One Hu40: rank >=2 for u19/u20 and Q(0,-1)/Q(-1,1).
    certify((4,6),(38,39),[82],((82,82),(23,28,63,64)))
    # Mixture of three negative hypercharge doublets: rank3 on
    # d18,d21,d22 from one unique t^6 determinant monomial.
    certify((4,6,8),(37,40,41),[76,78,88],((76,78,88),(29,36,43,64,64,64)))
    print("rank7 strict support: light up rank>=2 for Hu40, down rank3",flush=True)


if __name__=="__main__":
    F=frame();physical=verify_all(F[:6],F[-1]);verify(F[:6],F[-1],physical)
