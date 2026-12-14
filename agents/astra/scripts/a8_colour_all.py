# ruff: noqa  (exploratory script; see README.md)
"""SU(3) weights of the g-sector states for every chiral coset of a plane (shift frame)."""
import sys, pickle, time
from collections import Counter
from strings4d.niemeier_a8 import frame_actions
from strings4d.niemeier_a8_model import *
from strings4d.repaired_lift import RepairData, admissible_fast, is_vector_like
from strings4d.a8_shift_frame import ShiftFrame, find_shift_vectors, positive, simple_components, dynkin_labels
ai,gi=map(int,sys.argv[1:3])
groups=pickle.load(open('local/scratch/a8_groups.pkl','rb'))
acts=[a for a in frame_actions() if len(a.cycles)==3]; act=acts[ai]; perm=act.coordinate_permutation()
sg,planes=sorted(groups[ai].items(),key=lambda x:-len(x[1]))[gi]
m=GluedModelA8(*planes[0],act); rd=RepairData(m)
cos={}
for h in admissible_fast(rd): cos.setdefault(rd.coset_key(h),h)
short=None
for key,h in cos.items():
    ch=rd.g_sector(h)
    if is_vector_like(ch): continue
    t=time.time()
    sf=ShiftFrame(m,perm,rd,h)
    if short: sf._n2,sf._n4=short
    else: short=sf._short()
    vs=find_shift_vectors(sf,limit=1)
    if not vs: print(key,'NO V'); continue
    v=vs[0]; st=sf.g_sector(v)
    comps=simple_components(positive(sf.unbroken_roots(v)))
    labs=[dict(dynkin_labels(st,c)) for c in comps if len(c)==3]
    print([str(x) for x in key],'states',len(st),'expected',len(ch),'x D1','SU(3) labels',labs,round(time.time()-t,1),flush=True)
