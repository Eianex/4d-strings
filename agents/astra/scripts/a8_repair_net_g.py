# ruff: noqa  (exploratory script; see README.md)
import sys, time, itertools, numpy as np, sympy as sp
from fractions import Fraction as Fr
from collections import Counter, defaultdict
from strings4d.niemeier_a8 import frame_actions
from strings4d.niemeier_a8_model import *
from strings4d.repaired_lift import RepairData, is_vector_like
from strings4d.a8_gauge import root_vector, _frac, gauge_algebra
from strings4d.z6ii_g3 import Factor
from strings4d.z6ii_chirality import invariant_basis, TWIST_V
from strings4d.z6ii_anomaly import twisted_net, anomaly_forms, r_states_untwisted, _helicity_net
acts=[a for a in frame_actions() if len(a.cycles)==3]
import pickle
from strings4d.repaired_lift import admissible_fast
ai=int(sys.argv[1]); act=acts[ai]; gi=int(sys.argv[2])
groups=pickle.load(open('local/scratch/a8_groups.pkl','rb'))
sg,planes=sorted(groups[ai].items(),key=lambda x:-len(x[1]))[gi]
for key,v in [(str(gi),planes)]:
    ku,kw=v[0]; m=GluedModelA8(ku,kw,act); rd=RepairData(m)
    if rd.h0 is None: continue
    b1,g1=invariant_basis(m,1)
    A=np.array(m.action_in_basis(1).tolist(),dtype=np.int64)
    # untwisted roots: orbits
    orbs=[]; seen=set()
    for (i,j) in roots_orthogonal(ku,kw):
        for (x,y) in ((i,j),(j,i)):
            r=root_vector(m,x,y)
            if tuple(r) in seen: continue
            o=[r]
            while not np.array_equal(o[-1]@A,r): o.append(o[-1]@A)
            for t in o: seen.add(tuple(t))
            orbs.append((r,len(o)))
    vv=[Fr(int(t.p),int(t.q)) for t in TWIST_V]
    cos={}
    for h in admissible_fast(rd): cos.setdefault(rd.coset_key(h),h)
    print(key,'cosets',len(cos),flush=True)
    done_types=set()
    for h in cos.values():
        t=time.time()
        ch=rd.g_sector(h)
        f,d,inv=gauge_algebra(m,act.coordinate_permutation(),rd.lift,h)
        typ=(len(ch),is_vector_like(ch),tuple((n,l) for n,l,_ in f))
        if typ in done_types or typ[1]: continue
        done_types.add(typ)
        print('  type',typ,'h=',list(rd.coset_key(h)),flush=True)
        hv=h*m.coords   # vector
        coeff=(hv*m.form*b1.T)*g1.inv()   # h in b1 coordinates
        shift=[_frac(x) for x in coeff]
        left=lambda mm,aa,shift=shift: Factor(g1,{tuple([0]*6):1},shift,{2:2,3:2,6:2},charge_matrix=g1)
        try:
            tw=twisted_net(m,None,left)
        except AssertionError as e:
            print('  ASSERTION (inconsistent?)',e,flush=True); continue
        # untwisted
        counts=defaultdict(Fr)
        for r,l in orbs:
            al=sp.Matrix([r.tolist()])*m.coords
            q=tuple(b1*m.form*al.T)
            phi=_frac((h*m.gram*sp.Matrix(r.tolist()))[0])
            chi=Fr(rd.lift.power_sign(r,l),2)
            for rs in r_states_untwisted():
                rv=sum(x*y for x,y in zip(rs,vv))
                if (l*rv-l*phi-chi).denominator==1:
                    counts[q,rs]+=1
        un={q:n/2 for q,n in _helicity_net(counts).items()}
        tot=defaultdict(float)
        for k in (1,2,3):
            for q,n in tw[k].items(): tot[q]+=n
        for q,n in un.items(): tot[q]+=float(n)
        af=anomaly_forms(tot,g1)
        nz=lambda d: sum(1 for x in d.values() if abs(x)>1e-9)
        print('  gstates',len(ch),'vl',is_vector_like(ch),'net-chiral charges g1,g2,g3,untw:',[nz(tw[k]) for k in (1,2,3)],nz(un),'total',nz(tot),'T=0',af['T']==0,'L=0',af['L']==0,'GS=0',af['GS']==0,round(time.time()-t,1),flush=True)
