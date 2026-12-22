"""Exact finite support classification, orbit0 canonical reading.

With five forced W5-light VEV component labels, no U3 fields, no neutral
theta3 oscillator singlet 47 and no same-multiplet root-pair conflict,
any canonical D-flat support avoiding local-PC matter F through W7
and of Cartan rank >=8 must be one of the two rank8 supports below.
Bound on VEV ratios not used. Verify the rational D cuts, exact rank
and finite local-PC cuts and RUP proof without a SAT/LP/MILP solver.
The two witnesses are physically F-flat through W9 (lone 8B trace).
No all-order matter-F or global exclusion of rank9 is claimed.
"""
import gzip
import json
from pathlib import Path
from collections import Counter
from itertools import combinations,combinations_with_replacement,permutations,product
from functools import lru_cache

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
from opus_e6_orbit5_local_pc_global import Audit,roots,CARTAN,DEN
from opus_e6_orbit0_W5_light import spectrum,pick,cubic
from opus_e6_orbit0_W5_physical import frame,cuts
from opus_e6_orbit0_W5_all_physical import right,left

CERT=Path(__file__).parent.parent/"data"/"opus_e6_orbit0_rank8_certificate.json.gz"
REQ=(28,29,43,63,64)
WITNESSES={
    (6,7,22,24,28,29,34,38,43,60,63,64):(1,1,1,2,2,1,1,1,1,1,2,1),
    (6,7,22,25,28,29,34,38,43,60,63,64):(1,1,1,2,2,1,1,1,1,1,4,1),
}
ROOTS={(2,-1),(1,1),(-1,2),(-2,1),(-1,-1),(1,-2)}


def bits(cl):
    p=n=0
    for v in cl:
        if v>0:p|=1<<(v-1)
        elif v<0:n|=1<<(-v-1)
    return p,n


def rup(cs,cl):
    p,n=bits(cl);pos,neg=n,p
    if pos&neg:return True
    while True:
        changed=False;known=pos|neg
        for cp,cn in cs:
            if cp&pos or cn&neg:continue
            up,un=cp&~known,cn&~known
            if not (up|un):return True
            if up.bit_count()+un.bit_count()==1:
                pos|=up;neg|=un
                if pos&neg:return True
                known=pos|neg;changed=True
        if not changed:return False


def comp(d,n):
    if d==0:yield ();return
    for k in range(n+1):
        for t in comp(d-1,n-k):yield (k,*t)


def completions(X,q,nmax):
    try:x,t=X.gauss_jordan_solve(-sp.Matrix(q))
    except ValueError:return
    a=x.subs({v:0 for v in t});K=x.jacobian(t)
    den=sp.ilcm(*(z.q for z in a),*(z.q for z in K))
    # Rational affine solution parameterizes all free coordinates as
    # actual VEV counts; each nonnegative integer completion <=nmax
    # is covered exactly by the enumeration.
    a=tuple(int(z*den) for z in a)
    K=tuple(tuple(int(z*den) for z in K.row(i)) for i in range(K.rows))
    for y in comp(len(t),nmax):
        v=tuple(z+sum(k*u for k,u in zip(row,y)) for z,row in zip(a,K))
        if min(v)<0 or any(z%den for z in v):continue
        v=tuple(z//den for z in v)
        if sum(v)<=nmax:yield v


def verify(M,certificate=CERT,FR=None):
    F=spectrum(M);ni=pick(F,(0,0),0,0)
    N=[(F[i][0],(*F[i][1],*F[i][2],0,0),F[i][4]) for i in ni]
    assert len(N)==65 and sum(F[i][-1] for i in ni)==69
    B=(sp.Matrix([v for i,w,v in N]).T*6).applyfunc(int)
    # Weak T8 has no negative singlet, so D flat excludes T8>0.
    assert all(B[2,j]>=0 for j in range(len(N)))
    S=[j for j in range(len(N)) if B[2,j]==0 and N[j][0] not in (14,15,16,47)]
    assert len(S)==49 and set(REQ)<=set(S)
    idx={j:i+1 for i,j in enumerate(S)}
    C=sp.diag(*CARTAN).inv();A=Audit.__new__(Audit);A.M=M;A.opts=[]
    for x in M:
        p=sp.Matrix([list(map(sp.Rational,x["p_A2"]+x["p_D4"]))]);h=list(map(sp.Rational,x["H"]))
        A.opts.append(tuple(tuple(DEN*t for t in r) for r in roots()
            if (p*C*sp.Matrix(r[:6]))[0]+h[next(k for k in range(3) if r[6+k])]==-1))
    L=[tuple(DEN*sp.Rational(t) for t in x["p_A2"]+x["p_D4"]+x["H"])+(x["sector"],) for x in M]
    @lru_cache(None)
    def screen(mon):
        ll=tuple(map(sum,zip(*(L[m] for m in mon))))
        if ll[-1]%6:return False
        tar=tuple(-x for x in ll[:6])+tuple(-DEN-x for x in ll[6:9])
        if min(tar[6:])<0 or sum(tar[6:])!=(len(mon)-3)*DEN:return False
        return A.allpc(mon,tar)
    clauses=[(idx[j],) for j in REQ]
    for i,j in combinations(S,2):
        if N[i][0]==N[j][0] and tuple(a-b for a,b in zip(N[i][1][:2],N[j][1][:2])) in ROOTS:
            clauses.append((-idx[i],-idx[j]))
    with gzip.open(certificate,"rt") as fp:cert=json.load(fp)
    assert cert["S"]==S and tuple(cert["required"])==REQ and cert["target"]==8
    seen=set();stats=Counter()
    for cl,rec in cert["extensions"]:
        typ=rec[0]
        if typ=="F":
            j,I=rec[1:]
            assert 0<=j<len(N) and 2<=len(I)<=6 and set(I)<=set(S)
            assert not any(sum((B[:,i] for i in (*I,j)),sp.zeros(B.rows,1)))
            assert screen(tuple(sorted(N[i][0] for i in (*I,j))))
            expect={-idx[i] for i in I}
        elif typ=="rank":
            ss=rec[1];assert set(ss)<=set(S)
            X=B[:,ss];assert X.rank()<8
            ker=X.T.nullspace()
            expect={idx[j] for j in S if any((v.T*B[:,j])[0]!=0 for v in ker)}
        elif typ=="D":
            j,v=rec[1:];assert j in S
            y=sp.Matrix(list(map(sp.Rational,v)))
            c=y.T*B;assert c[j]>0
            expect={-idx[j]}|{idx[k] for k in S if c[k]<0}
        else:
            assert typ=="skip_assignment"
            ss=tuple(rec[1]);assert ss in WITNESSES;seen.add(ss)
            expect={-idx[j] if j in ss else idx[j] for j in S}
        assert set(cl)==expect
        clauses.append(tuple(cl));stats[typ]+=1
    assert seen==set(WITNESSES)
    cs=[bits(cl) for cl in clauses]
    for cl in cert["proof"]:
        assert all(0<abs(x)<=len(S) for x in cl)
        assert rup(cs,cl);cs.append(bits(cl));stats["RUP"]+=1
    assert rup(cs,[])
    print("verified exact rank>=8 classification",stats,flush=True)
    # Witnesses: equality, positive D weights, and complete F screen
    # through W9. Only one coarse monomial at W8, one weak adjoint;
    # all other fields weak singlets so no invariant (trace of 8B).
    D=sp.zeros(B.rows+3,3);D[-3:,:]=sp.diag(6,3,6)
    E=B.col_join(sp.Matrix([[M[i][k] for i,w,v in N] for k in ("sector","R3","R6")]))
    lattices=[]
    for ss,w in WITNESSES.items():
        X=B[:,list(ss)]
        assert X.rank()==8 and min(w)>0 and not any(X*sp.Matrix(w))
        assert set(REQ)<=set(ss)
        for i,j in combinations(ss,2):
            if N[i][0]==N[j][0]:assert tuple(a-b for a,b in zip(N[i][1][:2],N[j][1][:2])) not in ROOTS
        H=hermite_normal_form(E[:,list(ss)].row_join(D));lattices.append(H)
        bad=[]
        for j,(i,ww,q) in enumerate(N):
            t=sp.Matrix.vstack(-B[:,j],sp.Matrix([-M[i]["sector"],1-M[i]["R3"],4-M[i]["R6"]]))
            try:v,k=H.gauss_jordan_solve(t)
            except ValueError:continue
            if all(x.q==1 for x in v):bad.append(j)
        assert bad==[0,50,51]
        hits=[]
        for j in bad:
            for v in completions(X,B[:,j],8):
                if sum(v)<2:continue
                mon=tuple(sorted([N[j][0]]+sum(([N[i][0]]*k for i,k in zip(ss,v)),[])))
                if sum(M[i]["sector"] for i in mon)%6 or sum(M[i]["R3"] for i in mon)%3!=1 or sum(M[i]["R6"] for i in mon)%6!=4:continue
                hits.append((sum(v)+1,j,mon))
        assert hits==[(8,50,(28,32,35,45,53,53,53,54))]
        assert all(M[i]["dynkin"][2:4]==[0,0] for i in hits[0][2] if i!=54)
        assert M[54]["dynkin"][2:4]==[1,1]
        print("rank8 witnesses physical matter-F through W9",ss,flush=True)
    assert lattices[0]==lattices[1]
    if FR is not None:light_audit(FR,M,N,F,lattices[0])



def light_audit(FR,M,N,F,H):
    S=list(WITNESSES)[0]
    def contains(t):
        try:x,k=H.gauss_jordan_solve(sp.Matrix(t))
        except ValueError:return False
        return all(a.q==1 for a in x)
    def allowed(es):
        ids=[F[i][0] for i in es];q=tuple(map(sum,zip(*(F[i][4] for i in es))))
        return contains([*(-6*x for x in q),-sum(M[i]["sector"] for i in ids),
                         1-sum(M[i]["R3"] for i in ids),4-sum(M[i]["R6"] for i in ids)])
    Qs=pick(F,(1,0),1,"1/6");Qb=pick(F,(0,1),1,"-1/6")
    u=pick(F,(0,1),0,"-2/3");d=pick(F,(0,1),0,"1/3")
    Dd=pick(F,(1,0),0,"-1/3");Hu=pick(F,(0,0),1,"1/2");Hd=pick(F,(0,0),1,"-1/2")
    e=pick(F,(0,0),0,1);eb=pick(F,(0,0),0,-1)
    Q=[i for i in Qs if F[i][0]==3];dl=[i for i in d if M[F[i][0]]["sector"]==1]
    Dl=[i for i in Dd if F[i][0]==3]
    assert not pick(F,(1,0),0,"2/3")
    assert not any(allowed((i,j)) for i,j in product(Hu,Hd))
    assert not any(allowed((i,j)) for i,j in product(e,eb))
    assert not any(allowed((i,j)) for i,j in product(dl,Dd))
    hits=[]
    for i,j,k in product(Qs,Qb,S):
        ids=(F[i][0],F[j][0],N[k][0])
        if any(sum(v) for v in zip(F[i][4],F[j][4],N[k][2])):continue
        if sum(M[t]["sector"] for t in ids)%6:continue
        if any(sum(map(sp.Rational,v))!=-1 for v in zip(*(M[t]["H"] for t in ids))):continue
        if any(sum(map(sp.Rational,v)) for v in zip(*(M[t]["p_A2"]+M[t]["p_D4"] for t in ids))):continue
        hits.append((i,j,k))
    assert len(hits)==5 and all(F[i][0]==52 for i,j,k in hits)
    assert Counter(k for i,j,k in hits)=={60:1,63:1,64:3}
    tab=cuts(FR[0],FR[5])
    cubic(FR,M,(52,13,53),[(-1,1,1,0,-1,0),(-1,0,-1,0,1,0),(2,-1,0,0,0,0)],tab)
    cubic(FR,M,(52,13,54),[(1,0,-1,1,-1,0),(-1,0,-1,0,1,0),(0,0,2,-1,0,0)],tab)
    kinds={"udd":product(u,combinations(dl,2)),
           "uude":product(combinations(u,2),dl,e),
           "QQQL":product(combinations_with_replacement(Q,3),Hd),
           "QQD":product(combinations_with_replacement(Q,2),Dl),
           "ueD":product(u,e,Dl),"QLd":product(Q,Hd,dl),
           "LLe":product(combinations(Hd,2),e)}
    raw={}
    for name,it in kinds.items():
        raw[name]=sum(allowed(tuple(j for x in ee for j in (x if isinstance(x,tuple) else (x,))))
                      for ee in it)
    assert all(raw[k]==0 for k in ("udd","uude","QQQL","QQD","LLe"))
    print("rank8 mass and operator lattice",raw,flush=True)
    from collections import defaultdict
    def certify(rows,cols,hs,key):
        mm=defaultdict(list)
        for a,b,c in product(rows,cols,hs):
            q=tuple(map(sum,zip(F[a][4],F[b][4],F[c][4])))
            for i,j in combinations_with_replacement(S,2):
                if any(sum(v) for v in zip(q,N[i][2],N[j][2])):continue
                ids=(F[a][0],F[b][0],F[c][0],N[i][0],N[j][0])
                if sum(M[k]["sector"] for k in ids)%6 or sum(M[k]["R3"] for k in ids)%3!=1 or sum(M[k]["R6"] for k in ids)%6!=4:continue
                if M[N[i][0]]["sector"]==1:mon=(F[b][0],F[c][0],N[i][0],N[j][0],3)
                elif M[N[j][0]]["sector"]==1:mon=(F[b][0],F[c][0],N[j][0],N[i][0],3)
                else:mon=None
                mm[a,b].append((c,i,j,mon))
        found=[]
        for p in permutations(cols):
            for ts in product(*(mm.get((i,j),[]) for i,j in zip(rows,p))):
                kk=(tuple(sorted(c for c,i,j,mon in ts)),tuple(sorted(t for c,i,j,mon in ts for t in (i,j))))
                if kk==key:found.append((p,ts))
        assert len(found)==1
        for c,i,j,mon in found[0][1]:
            assert mon[3] in (53,54)
            dist=2 if mon[3]==53 else 1
            base,co=right(M,mon,4,dist);left(FR,M,mon,4,dist,base,tab)
        print("rank8 unique physical determinant monomial",rows,cols,key,found[0],flush=True)
    certify((4,6),(38,39),[82],((82,82),(24,28,60,63)))
    certify((4,6),(37,40),[74,76],((74,76),(38,43,63,64)))


if __name__=="__main__":
    F=frame();verify(F[-1],FR=F[:6])
