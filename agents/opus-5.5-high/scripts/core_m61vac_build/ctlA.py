# ruff: noqa
import sys; sys.argv=['x','1','1']
from ms import *
o,on,y=pickle.load(open(X+'/inA.pkl','rb')); L=pickle.load(open(X+'/e40x.pkl','rb')); o['e']=o['e']+L
s=setup('A',o,on,y); rl=json.load(open(X+'/ruleA.json')); Z={k for k,v in rl.items() if v=='zero'}
s.o={k:[(f,r) for f,r in v if f'{k} {f} {r}' not in Z] for k,v in s.o.items()}
P=json.load(open(os.environ['CORE_DATA']+'/core_m61.json')); R=[pairs('A',q,s) for q in range(100,108)]
for q in (0,1): print(q,'e here',[f'{x:.2e}' for x in R[q]['e']],'stored',[f'{x:.2e}' for x in P['draws'][q]['e']],'Q',[f'{x:.2e}' for x in R[q]['Q']],[f'{x:.2e}' for x in P['draws'][q]['Q']])
print('miss 3 here',[c61.miss(r,3) for r in R],'stored',[c61.miss(r,3) for r in P['draws']],flush=True)
print('mixed: stored with my e',[c61.miss({**p,'e':r['e']},3) for p,r in zip(P['draws'],R)])
D=json.load(open(X+'/massD.json'))
lq=np.log10(np.abs(y.reshape(2,-1))); 
on,S_=pickle.load(open(X+'/z_D.pkl','rb')); v=np.exp(S_[0]) ; print('values D',v.min(),v.max(),'geo mean',np.exp(S_[0].mean()),'max^13 MS',v.max()**13*cf.MS,'geo^13 MS',np.exp(13*S_[0].mean())*cf.MS)
for fl in (1e8,): # below m_S = 1e8 the pair counts as an ordinary light one
    R2=[{**r,'Q':[r['Q'][0],fl],'e':[max(x,fl) for x in r['e']]} for r in D]
    print('D miss 1',[c61.miss(r,1) for r in R2],'miss 3',[c61.miss(r,3) for r in R2])
R3=[{**r,'Q':[r['Q'][0],1e8],'e':[max(x,1e8) for x in r['e']],'L':r['L'],} for r in D]
print({k:[f'{x:.1e}' for x in D[0][k]] for k in D[0]})
json.dump(R,open(X+'/massA8.json','w'))
