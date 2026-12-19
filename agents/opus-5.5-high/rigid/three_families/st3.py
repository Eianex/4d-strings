# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/rep.py').read())
w=[1,-1,1,-1,1,-1,0]
weakroots=[chains[0][0],chains[0][2],chains[0][4]]
colf=int(sys.argv[1])
eff,H,Lc,hw,tc=analyse_target(colf,{0:w},weakroots,'target')
def desc(k,vec):
    out=[]
    for q,c in vec.items():
        o=OCC[q]
        s=''.join(str(x) for x in o[0])+'|'+''.join(str(x) for x in o[1])+'|'+''.join(str(x) for x in o[2])+'|'+''.join(str(x) for f in (3,4,5) for x in o[f])
        out.append(f'{c}:{s}')
    return ' '.join(sorted(out))
rows=[]
for i,(k,mu,s) in enumerate(eff):
    iv=invariant_vectors(k,mu,colf,tc,hw)
    rows.append((info[k][1],info[k][2],s,desc(k,iv[0])))
for r in sorted(rows): print(*r)
