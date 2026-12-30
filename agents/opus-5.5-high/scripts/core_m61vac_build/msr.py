# ruff: noqa
import sys; tag=sys.argv[1]; sys.argv=['x','1','1']
from ms import *
o,on,y=pickle.load(open(X+f'/in{tag}.pkl','rb')); s=setup(tag,o,on,y); rl=json.load(open(X+f'/rule{tag}.json')); Z={k for k,v in rl.items() if v=='zero'}; s.o={k:[(f,r) for f,r in v if f'{k} {f} {r}' not in Z] for k,v in s.o.items()}; print(tag,'rule',Counter(rl.values()))
t0=time.time(); R=[pairs(tag,q,s) for q in range(100,108)]; print('eight draws',round(time.time()-t0,1))
for k in R[0]: print('  ',k,[f"{min(r[k][i] for r in R):.1e}..{max(r[k][i] for r in R):.1e}" for i in range(len(R[0][k]))])
json.dump(R,open(X+f'/mass{tag}.json','w'))
if tag=='A': print('stored draw 100',{k:P0[k] for P0 in [json.load(open(os.environ['CORE_DATA']+'/core_m61.json'))['draws'][0]] for k in ('8','W','Q','L','e')},'\nhere',{k:[f'{x:.2e}' for x in R[0][k]] for k in ('8','W','Q','L','e')})
R2=[{**r,'e':[max(x,1e8) for x in r['e']]} for r in R]
for f in (1,3): print('miss factor',f,[c61.miss(r,f) for r in R2],flush=True)
print('factor needed',[c61.need(r) for r in R2])
