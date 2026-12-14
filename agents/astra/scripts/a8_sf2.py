# ruff: noqa  (exploratory script; see README.md)
import sys, pickle, itertools, time, numpy as np, sympy as sp
from fractions import Fraction as Fr
from collections import Counter
from strings4d.niemeier_a8 import frame_actions
from strings4d.niemeier_a8_model import *
from strings4d.repaired_lift import RepairData, admissible_fast, is_vector_like
from strings4d.a8_gauge import gauge_algebra
from strings4d.a8_shift_frame import ShiftFrame
from strings4d.leech import _int_row_reduce
from strings4d.lattice_lift import integer_kernel
from strings4d.z6ii_chirality import shifted_vectors
ai,gi,rep,which=map(int,sys.argv[1:5])
groups=pickle.load(open('local/scratch/a8_groups.pkl','rb'))
acts=[a for a in frame_actions() if len(a.cycles)==3]; act=acts[ai]; perm=act.coordinate_permutation()
sg,planes=sorted(groups[ai].items(),key=lambda x:-len(x[1]))[gi]
ku,kw=planes[rep]; m=GluedModelA8(ku,kw,act); rd=RepairData(m)
cos={}
for h in admissible_fast(rd): cos.setdefault(rd.coset_key(h),h)
chiral=[h for h in cos.values() if not is_vector_like(rd.g_sector(h))]
h=chiral[which]; nchi=len(rd.g_sector(h))
bd=[]; f,_,inv=gauge_algebra(m,perm,rd.lift,h,blockdata=bd)
gdim=6+inv
print('gauge',[(n,l) for n,l,_ in f],'dim',gdim,'chiral states',nchi)
O=ORTHO
def left27(row):
    v=row*m.coords; return sp.Matrix([list(v[:24])])*O
u,w=to_orthonormal(ku),to_orthonormal(kw)
# L-space projector
Fm=sp.Matrix.vstack(u,w)
C=sp.zeros(3,27)
for c in range(3):
    for a in range(9*c,9*c+9): C[c,a]=1
Q=sp.Matrix.vstack(Fm,C)
P=sp.eye(27)-Q.T*(Q*Q.T).inv()*Q
V0=sp.zeros(1,27); blocks=[]
for orb,cycles,ps in bd:
    assert len(orb)==1
    blocks.append(orb[0])
    for c,p in zip(cycles,ps):
        for t,a in enumerate(c): V0[a]=sp.Rational(Fr(p+t,1)/len(c))
dirs=[]
for B in blocks:
    v=sp.zeros(1,27)
    for a in B: v[a]=1
    dirs.append(v*P)
Dm=sp.Matrix.vstack(*dirs); print('offset rank',Dm.rank())
dbasis=[r for r in Dm.T.columnspace()]
# lattices
_R=sp.Matrix(m.coords[:,24:]); _den=sp.ilcm(*[sp.Rational(x).q for x in _R])
Lbasis_rows=integer_kernel(_R*_den)   # Gamma vectors with zero right part
Lb=sp.Matrix.vstack(*[left27(Lbasis_rows.row(i)) for i in range(Lbasis_rows.rows)])
GL=Lb*Lb.T
rows=[left27(sp.Matrix([[int(i==j) for j in range(28)]])) for i in range(28)]
Lr=sp.Matrix.vstack(*rows); den=sp.ilcm(*[sp.Rational(x).q for x in Lr])
H,_,r=_int_row_reduce(np.array([[int(x*den) for x in row] for row in Lr.tolist()],dtype=object))
Bd=sp.Matrix([[sp.Rational(int(x),den) for x in row] for row in H[:r]]); Gd=Bd*Bd.T
print('rank L',GL.rows,'rank L*',Bd.rows,'det L',GL.det())
# RHS q-series coefficient at q^2: theta_I with h phases (norm 4 and 2) + frame
I27=sp.Matrix.vstack(*[left27(rd.k1.row(i)) for i in range(rd.k1.rows)])
GI=I27*I27.T
hv=left27(h)
def theta_terms(G,B,phasevec,maxn):
    out=Counter()
    for c,nn in shifted_vectors(G,sp.zeros(1,G.rows),maxn):
        p=c*B; out[nn]+=complex(sp.exp(2*sp.pi*sp.I*(phasevec*p.T)[0]).evalf())
    return out
t=time.time()
thI=theta_terms(GI,I27,hv,4)
rhs2=thI.get(4,0)+2*1    # frame 1/(eta(2t)^2 eta(3t)^2 eta(6t)^2) q-expansion: 1 + 2 q^2 + ...
rhs1=thI.get(2,0)
print('RHS q1',rhs1,'q2',rhs2, round(time.time()-t,1),flush=True)
# L vectors norm 2 and 4
vs=[(c*Lb,nn) for c,nn in shifted_vectors(GL,sp.zeros(1,GL.rows),4)]
n2=[p for p,nn in vs if nn==2]; n4=[p for p,nn in vs if nn==4]
print('L norm2',len(n2),'norm4',len(n4),round(time.time()-t,1),flush=True)
A2=np.array([[float(x) for x in p] for p in n2]); A4=np.array([[float(x) for x in p] for p in n4])
def lhs(V):
    v=np.array([float(x) for x in V])
    s2=np.exp(2j*np.pi*(A2@v)).sum(); s4=np.exp(2j*np.pi*(A4@v)).sum()
    return s2+22, s4+22*s2+275
cands=[]
d=dbasis[0].T if dbasis else None
D=108
for z in itertools.product(range(9),repeat=3):
    Vz=V0.copy()
    for c in range(3): Vz[9*c]+=z[c]
    Vz=Vz*P
    for k in range(D if d is not None else 1):
        V=Vz + (sp.Rational(k,D)*d if d is not None else 0)
        l1,l2=lhs(V)
        if abs(l1-rhs1)<1e-6 and abs(l2-rhs2)<1e-6: cands.append(V)
print('q-series matching V candidates',len(cands),round(time.time()-t,1),flush=True)
res=Counter(); keep=[]
for V in cands[:40]:
    y=(V*Bd.T)*Gd.inv()
    vv=shifted_vectors(Gd,y,2)
    c2=sum(1 for c,nn in vv if nn==2); c0=sum(1 for c,nn in vv if nn==0)
    surv=sum(1 for p in n2 if (V*p.T)[0]%1==0)
    res[(c2+22*c0,22+surv)]+=1; keep.append((V,c2,c0))
Lroots=[]
for i,j in roots_orthogonal(ku,kw):
    v=sp.zeros(1,27); v[i]=1; v[j]=-1; Lroots.append(v)
for V,c2,c0 in keep[:1]:
    surv=[a for a in Lroots if (V*a.T)[0]%1==0]
    # components of surviving positive roots by connectivity
    comps=[]
    for a in surv:
        hit=[c for c in comps if any((a*b.T)[0]!=0 for b in c)]
        new=[a]+[b for c in hit for b in c]
        comps=[c for c in comps if c not in hit]+[new]
    y=(V*Bd.T)*Gd.inv()
    states=[c*Bd for c,nn in shifted_vectors(Gd,y,2) if nn==2]
    for comp in comps:
        if len(comp)==3:   # A2: positive roots a,b,a+b
            pr=sorted(comp,key=lambda x:sum(abs(t) for t in x))
            a1=pr[0]; a2=next(b for b in pr if b!=a1 and (a1*b.T)[0]==-1) if any((a1*b.T)[0]==-1 for b in pr) else None
            if a2 is None:
                a2=-next(b for b in pr if b!=a1 and (a1*b.T)[0]==1)
            lab=Counter(( int((p*a1.T)[0]), int((p*a2.T)[0]) ) for p in states)
            print('SU(3) Dynkin labels of the',len(states),'g-sector states:',dict(lab))
        if len(comp)==1:
            lab=Counter(int((p*comp[0].T)[0]) for p in states)
            print('  SU(2) labels:',dict(lab))
    print('surviving positive roots',len(surv),'components sizes',sorted(len(c) for c in comps))
print('(g-sector states, gauge dim) over candidates:',dict(res),' expected states', nchi,'x D1; gauge dim',gdim)
pickle.dump(dict(V=keep,Bd=Bd,n2=n2,h=h),open(f'local/scratch/a8_sf_{ai}_{gi}_{rep}_{which}.pkl','wb'))

frame = ShiftFrame(m, perm, rd, h)
phase_counts = Counter()
characters = {}
for candidate, shell_two, shell_zero in keep:
    checks = frame.phase_checks(candidate)
    phase_counts[checks, shell_two + 22 * shell_zero] += 1
    if all(checks):
        characters[tuple(x % 1 for x in frame.lb * candidate.T)] = candidate
print('phase checks vs. massless counts:', dict(phase_counts))
print('distinct characters on the pure-left lattice among survivors:', len(characters))
representatives = []
for candidate in characters.values():
    if not any(frame.weyl_equivalent_on_left(rep, candidate) for rep in representatives):
        representatives.append(candidate)
print('block Weyl orbits modulo the pure-left dual lattice:', len(representatives))
if len(representatives) == 2:
    print('exchanged by sign modulo block Weyl and L*:',
          frame.weyl_equivalent_on_left(representatives[0], -representatives[1]))
