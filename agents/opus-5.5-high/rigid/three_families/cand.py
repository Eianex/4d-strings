# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/t7.py').read())
RG=d['RG']
c1,c2=chains[0][0],chains[0][1]
c12=tuple(x+y for x,y in zip(c1,c2))
a6=chains[2][0]; a4=chains[4][0]
info=[mult_info(m) for m in mults]
mof={}
for k,m in enumerate(mults):
    for i in m: mof[i]=k
def ip(q,a): return dot(QG[q],a)
simple=[];pairs=[]
for i,(q,t,r,n) in enumerate(fields):
    if any(ip(q,b)!=0 for b in (c1,c2,c12)): continue
    x6,x4=ip(q,a6),ip(q,a4)
    if x6==0 and x4==0: simple.append(i)
    elif x6==1 and x4==-1:
        q2=tuple(u-v+w for u,v,w in zip(q,a6,a4))
        j=idx.get((q2,t,r))
        assert j is not None
        pairs.append((i,j))
print('simple',len(simple),'pairs',len(pairs))
cs=Counter(info[mof[i]][1]+' t%d'%fields[i][1] for i in simple)
cp=Counter(info[mof[i]][1]+' t%d'%fields[i][1] for i,j in pairs)
print(cs);print(cp)
