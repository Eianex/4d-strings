# ruff: noqa  (exploratory script; see README.md)
import sys, pickle, time
from collections import Counter
from strings4d.niemeier_a8 import frame_actions
from strings4d.niemeier_a8_model import *
from strings4d.repaired_lift import RepairData, admissible_fast, is_vector_like
from strings4d.a8_gauge import gauge_algebra
groups=pickle.load(open('local/scratch/a8_groups.pkl','rb'))
acts=[a for a in frame_actions() if len(a.cycles)==3]
for ai in map(int,sys.argv[1].split(',')):
    act=acts[ai]; perm=act.coordinate_permutation()
    for gi,(sg,planes) in enumerate(sorted(groups[ai].items(),key=lambda x:-len(x[1]))):
        for rep in (0,len(planes)//2) if len(planes)>1 else (0,):
            t=time.time()
            ku,kw=planes[rep]; m=GluedModelA8(ku,kw,act); rd=RepairData(m)
            if rd.h0 is None:
                print(ai,gi,len(planes),rep,'NO-REPAIR',flush=True); continue
            cos={}
            for h in admissible_fast(rd): cos.setdefault(rd.coset_key(h),h)
            res=Counter()
            for h in cos.values():
                ch=rd.g_sector(h); vl=is_vector_like(ch)
                f,_,inv=gauge_algebra(m,perm,rd.lift,h)
                res[(len(ch),vl,tuple(sorted(((n,l) for n,l,_ in f),reverse=True)))]+=1
            flag=' <<< CHIRAL+SU3' if any((not k[1]) and any(n>=3 for n,l in k[2]) for k in res) else ''
            print(ai,gi,len(planes),rep,'cosets',len(cos),dict(res),round(time.time()-t,1),flag,flush=True)
