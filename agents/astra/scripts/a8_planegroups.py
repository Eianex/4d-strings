# ruff: noqa  (exploratory script; see README.md)
import pickle
from collections import Counter, defaultdict
from strings4d.niemeier_a8 import frame_actions
from strings4d.niemeier_a8_model import *
def sig(ku,kw,perm):
    u,w=to_orthonormal(ku),to_orthonormal(kw)
    out=[]
    for i in range(27):
        # orbit of coordinate i under perm, with the (u,w) values along it relative
        j=i; orb=[]
        while True:
            orb.append((j//9,u[j],w[j])); j=perm[j]
            if j==i: break
        out.append(len(orb))
    blocks=defaultdict(list)
    for i in range(27): blocks[(i//9,u[i],w[i])].append(i)
    # block signature: (component, size, multiset of perm-cycle lengths of its elements)
    bs=sorted((b[0]//9,len(b),tuple(sorted(out[i] for i in b))) for b in blocks.values())
    return tuple(bs)
res={}
for ai,act in enumerate([a for a in frame_actions() if len(a.cycles)==3]):
    perm=act.coordinate_permutation()
    groups=defaultdict(list)
    for ku,kw in a2_2_planes_a8(act):
        groups[sig(ku,kw,perm)].append((ku,kw))
    res[ai]=groups
    print(ai,len(groups),sorted(len(v) for v in groups.values()))
pickle.dump(res,open('local/scratch/a8_groups.pkl','wb'))
