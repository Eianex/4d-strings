# ruff: noqa  (exploratory script; see README.md)
import pickle, sympy as sp
from collections import Counter
from strings4d.niemeier_a8 import frame_actions
from strings4d.niemeier_a8_model import *
from strings4d.repaired_lift import RepairData, admissible_fast, is_vector_like
groups=pickle.load(open('local/scratch/a8_groups.pkl','rb'))
acts=[a for a in frame_actions() if len(a.cycles)==3]
tot=Counter()
for ai,act in enumerate(acts):
    for gi,(sg,planes) in enumerate(sorted(groups[ai].items(),key=lambda x:-len(x[1]))):
        m=GluedModelA8(*planes[0],act); rd=RepairData(m)
        cos={}
        for h in admissible_fast(rd): cos.setdefault(rd.coset_key(h),h)
        res=Counter()
        for key,h in cos.items():
            o=min(n for n in range(1,13) if all((n*x)%1==0 for x in key))
            ch=rd.g_sector(h); c=not is_vector_like(ch)
            res[(o,c)]+=1; tot[(o,c)]+=1
        print(ai,gi,dict(res),flush=True)
print('TOTAL (order of h mod I*, chiral):',dict(tot))
