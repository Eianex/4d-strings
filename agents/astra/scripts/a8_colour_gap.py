# ruff: noqa  (exploratory script; see README.md)
"""Lightest g-sector momentum with nonzero SU(3) weight, in the shift frame (first chiral coset)."""
import sys, pickle
from collections import Counter
import sympy as sp
from strings4d.niemeier_a8 import frame_actions
from strings4d.niemeier_a8_model import *
from strings4d.repaired_lift import RepairData, admissible_fast, is_vector_like
from strings4d.a8_shift_frame import ShiftFrame, find_shift_vectors, positive, simple_components
from strings4d.z6ii_chirality import shifted_vectors
ai,gi=map(int,sys.argv[1:3]); bound=sp.Rational(sys.argv[3]) if len(sys.argv)>3 else sp.Rational(3)
groups=pickle.load(open('local/scratch/a8_groups.pkl','rb'))
acts=[a for a in frame_actions() if len(a.cycles)==3]; act=acts[ai]
sg,planes=sorted(groups[ai].items(),key=lambda x:-len(x[1]))[gi]
m=GluedModelA8(*planes[0],act); rd=RepairData(m)
cos={}
for h in admissible_fast(rd): cos.setdefault(rd.coset_key(h),h)
h=[h for h in cos.values() if not is_vector_like(rd.g_sector(h))][0]
sf=ShiftFrame(m,act.coordinate_permutation(),rd,h); v=find_shift_vectors(sf,limit=1)[0]
su3=next(c for c in simple_components(positive(sf.unbroken_roots(v))) if len(c)==3)
y=(v*sf.bd.T)*sf.gd.inv()
res=Counter()
for c,nn in shifted_vectors(sf.gd,y,bound):
    p=c*sf.bd
    charged=any((p*a.T)[0]!=0 for a in su3)
    res[(nn,charged)]+=1
for k in sorted(res): print(k,res[k])
