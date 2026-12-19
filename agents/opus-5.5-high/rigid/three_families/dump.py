# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/blk2.py').read().split("for fn in ['ana_1.pkl']")[0])
exec(open('agents/opus-5.5-high/rigid/three_families/anafun.py').read().split('def fcheck')[0])
sup,ys=pickle.load(open('local/scratch/threefam/ys.pkl','rb'))
gi=d['gi']
def norm(y): return sum(y[i]*gi[i][j]*y[j] for i in range(22) for j in range(22) if y[i] and y[j])
wv,st=exact(sup)
print('w',wv)
for i,x in zip(sup,wv):
    print('VEV',info[eff[i][0]][1],'t',info[eff[i][0]][2],'w',x)
    for q,c in IV[i].items(): print('   ',c,'(' + ', '.join(str(v) for v in q)+')')
ymin=[y for y,fr in ys if norm(list(y))==F(11,6)]
y=sorted(ymin)[0]
print('Y', '(' + ', '.join(str(v) for v in y)+')')
for deg,j,n in sources(sup):
    cnt,v=block(sup,j,n)
    print('SRC',deg,info[eff[j][0]][1],'t',info[eff[j][0]][2],n,cnt,v, list(IV[j].items())[:2])
