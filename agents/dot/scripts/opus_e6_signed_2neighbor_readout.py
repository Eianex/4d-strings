"""Spectator SU2_4 anomalies/beta and physical even-sector cubics.

The full N0 daughter includes odd-sector matter; the cubic result here
covers only a4 chiral-parent fields. No claim about its odd-sector
masses, light Yukawa eigenstates, or full N0 effective potential.
"""
import collections,itertools,json
from pathlib import Path
from fractions import Fraction as Fr
from functools import lru_cache
import sympy as sp
from strings4d import front_a3 as fa
from opus_e6_signed_nonsusy_stabilizer import spectator
from opus_e6_signed_2neighbor_toralF import rebuild,right_frame,fq

def check():
    o,S,gs,ys,p,s,M,Q,P,pr,ac,orbs,roots,T,y,sm,exact,ch0=rebuild();labels,fs=right_frame(o,p,s,M,Q,exact)
    # Conformal inclusion SU2_4 subset A2_1. Group e=1 across left
    # oscillator and root momentum labels to recover whole multiplet.
    for hel in (Fr(1,2),Fr(0)):
        d=collections.Counter()
        for a,st in spectator(o,S,hel).items():
            for (q,r,k,e),n in st.items():d[a,q,r,e]+=n
        mixed=sp.zeros(14,1);sumT=sp.S.Zero;par=0;ct=collections.Counter()
        for (a,q,r,e),n in d.items():
            if e==1:assert n in (3,5);j=sp.Rational(n-1,2)
            else:j={Fr(0):sp.S.Zero,Fr(1,8):sp.S.Half,Fr(1,3):sp.S.One,Fr(5,8):sp.Rational(3,2)}[e]
            dim=2*j+1;assert n%dim==0;num=n//dim;ind=j*(j+1)*dim/3;ct[a,j]+=int(num);sumT+=num*ind;mixed+=num*ind*sp.Matrix(q);par=(par+2*num*ind)%2
        if hel==Fr(1,2):
            cub,lin=fa.anomaly_tensors(fa.weyl_fermions(S));assert mixed==sp.Rational(1,6)*sp.Matrix([lin[i] for i in range(14)]) and par==0 and sumT==70;fermT=sumT
        else:assert sumT==152;scalarT=sumT
        print('spectator hel',hel,'SU2 reps',ct,'index',sumT,'mixed',list(mixed),'parity',par,flush=True)
    b0=sp.Rational(22,3)-sp.Rational(2,3)*fermT-scalarT/6;assert b0==-sp.Rational(194,3);print('spectator orbifold beta',b0,flush=True)
    C0=gs[0][2];W0=gs[1][2];sm0=sp.Matrix.vstack(C0,W0[:1,:])
    qs=collections.Counter({(q,r,k):nn for (q,r,k),nn in s[2].items() if r[0]==-Fr(1,2)});ds=collections.Counter({(q,r,k):nn for (q,r,k),nn in S[4].items() if r[0]==-Fr(1,2)});seen=set();ff={};left=ds.copy()
    for (q,r,k),nn in qs.items():
        if (q,r,k) in seen:continue
        q1=fq(sp.Matrix([q])*ac);assert qs[q1,r,k]==nn;seen|={(q,r,k),(q1,r,k)};c=fq(sp.Matrix([q])*pr);assert c==fq(sp.Matrix([q1])*pr)
        if q1!=q:left[c,r,k]-=nn;assert left[c,r,k]>=0;ff[frozenset((q,q1))]=c
    for q,r,k in qs:
        if fq(sp.Matrix([q])*ac)!=q:continue
        c=fq(sp.Matrix([q])*pr);nt=left[c,r,k];assert 0<=nt<=1
        if nt:ff[frozenset((q,))]=c;left[c,r,k]-=nt
    assert not any(left.values()) and len(ff)==193 and sum(len(k)==1 for k in ff)==47
    @lru_cache(None)
    def cubic(i,j,k):
        ps=(i,j,k);pp=[]
        for q in itertools.product(*ps):
            if any(sum(z) for z in zip(*q)):continue
            if any(len({labels[a][d] for a in q})!=3 for d in range(3)):continue
            pp.append(q)
        if not pp:return 0
        PP=set(pp);a=next(iter(PP));b=tuple(fq(sp.Matrix([q])*ac) for q in a);assert b in PP
        # No PCO in a W3 parent sphere correlator: left and right
        # lattice contractions are nonzero. g-invariant external
        # components are equal on a simultaneous orbit because g is
        # an automorphism. One orbit of terms cannot cancel.
        return 1 if PP=={a,b} else 2
    def label(c):return tuple(map(int,sm0*sp.Matrix(c)))+((sp.Matrix([c])*y)[0],)
    F=collections.defaultdict(list);Sc=collections.defaultdict(list)
    for i,c in ff.items():F[label(c)].append(i)
    for i,c in orbs.items():Sc[label(c)].append(i)
    classes={'U':(1,0,0,sp.Rational(2,3)),'D':(1,0,0,-sp.Rational(1,3)),'Q':(1,0,1,sp.Rational(1,6)),'L':(0,0,1,sp.S.Half),'E':(0,0,0,sp.S.One)}
    data=json.loads((Path(__file__).parent.parent/'data/opus_e6_signed_2neighbor_toralF.json').read_text())
    for mode,rows in data.items():
        V=[frozenset((fq(z['q']),fq(z['qprime']))) for z in rows]
        for cl,q in classes.items():
            L=F[q];R=F[tuple(-x for x in q)];entries={(i,j):[k for k in V if cubic(i,j,k)] for i,j in itertools.product(L,R)};entries={k:v for k,v in entries.items() if v}
            assert all(cubic(i,j,k)==1 for (i,j),v in entries.items() for k in v)
            if mode=='-1' and cl=='E':
                assert len(entries)==6;# three separate 2x1 matrices
                assert len({j for i,j in entries})==3 and len({i for i,j in entries})==6 and len(set(k for vv in entries.values() for k in vv))==1
            else:assert not entries
            print('support',mode,cl,'a4 block',len(L),len(R),'physical cubic edges',len(entries),flush=True)
    for typ,a,b,c in [('up',(1,0,1,sp.Rational(1,6)),(-1,0,0,-sp.Rational(2,3)),(0,0,-1,sp.S.Half)),('down',(1,0,1,sp.Rational(1,6)),(-1,0,0,sp.Rational(1,3)),(0,0,-1,-sp.S.Half)),('e',(0,0,1,-sp.S.Half),(0,0,0,sp.S.One),(0,0,-1,-sp.S.Half))]:
        hits=[(i,j,k,cubic(i,j,k)) for i,j,k in itertools.product(F[a],F[b],Sc[c]) if cubic(i,j,k)]
        assert len(hits)==(24 if typ=='e' else 0) and all(t==1 for i,j,k,t in hits)
        print(typ,'actual a4 cube Yukawa',len(hits),flush=True)

if __name__=='__main__':check()
