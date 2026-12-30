# ruff: noqa
import sys; tag,k3,n=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); sys.argv=['x','1','1']
from ms import *
from a2cubed_5_proton import LIMIT
import scipy.linalg as sl
o,on,y=pickle.load(open(X+f'/in{tag}.pkl','rb')); o=dict(o)
if tag=='A': o['e']=o['e']+pickle.load(open(X+'/e40x.pkl','rb'))
s=setup(tag,o,on,y); rl=json.load(open(X+f'/rule{tag}.json')); Z={k for k,v in rl.items() if v=='zero'}
s.o={k:[(f,r) for f,r in v if f'{k} {f} {r}' not in Z] for k,v in s.o.items()}
S=T; t0=time.time()
def light(M,keep):  # left null space (states of the first block) without the keep heaviest
    return np.linalg.svd(M)[0][:,keep:]
for seed in range(100,100+n):
    pairs(tag,seed,s); C=s.C
    nq={'A':2,'D':1}[tag]; ne={'A':4,'D':3}[tag]
    print([ (k,C[k].shape) for k in 'QdeL']) if seed==100 else 0
    l={}
    for k,f,h in (('Q','Q',nq),('d','d',len(S['db'])),('e','e',ne),('L','L',4)):
        M=C[k] if [*S[f]]==[*S[cf.B[k][0]]] else C[k].T
        l[k]=light(M.conj(),h) if M.shape[0]>h else np.eye(M.shape[0])
    O={}
    def g(*b):
        A,o_=cf.block(s,[S[k] for k in b[:-1]],b[-1]); O[' '.join(b[:-1])]=(int(o_.min()),int((o_<99).sum())); return A
    Md=C['d'] if len(C['d'])==len(S['d']) else C['d'].T
    ue=np.einsum('abh,bj->ajh',g('u','e','db',k3),l['e']); ud=np.einsum('abh,bj->ajh',g('u','d','d',k3),l['d'])
    qq=np.einsum('abh,ai,bj->ijh',g('Q','Q','db',k3),l['Q'],l['Q']); ql=np.einsum('abh,ai,bj->ijh',g('Q','L','d',k3),l['Q'],l['L'])
    inv=np.linalg.pinv(C['d'],rcond=1e-14)
    r=np.einsum('ijh,hg,klg->ijkl',ue,inv.T,ud); r=(r-r.transpose(2,1,0,3))/2; w=np.einsum('ijh,hg,klg->ijkl',qq,inv.T,ql)
    k=float(max(abs(r).max(),abs(w).max()))
    print(tag,'K',k3,seed,'light',{a:b.shape[1] for a,b in l.items()},'uude',f'{abs(r).max():.2g}','QQQL',f'{abs(w).max():.2g}',O,f'm_S>= {(k*3e3/cf.MS/LIMIT/16/np.pi**2)**.5:.1e}',round(time.time()-t0,1),flush=True)
