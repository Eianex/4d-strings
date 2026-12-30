# ruff: noqa
# pair masses at the 38-field point, functions and draws of core-m61 (full.At); Yukawa blocks not needed here
import sys; sys.argv=['x','1','1']
from full import *; import core_m61 as c61, m1_m4_physics as ph
T=cf.T
def pairs(tag,seed,s):
    s.q=ph.Physics(None,None,None,seed,True,s.p); C={}
    for k in 'QdeL8W':
        sh=[T[t] for t in cf.B[k]]; M=np.zeros([len(v) for v in sh],complex)
        for f,r in s.o[k]:
            M[tuple(v.index(j) for v,j in zip(sh,f))]+=s.q.coef([*f,*(cf.ct.neu[i] for i in r)],len(f))*np.prod([s.x[i] for i in r])
        C[k]=M
    s.C=C; c=s.p.t.c; ex=s.p.ex; j=lambda n:c.name.index(n); g=lambda n:s.x[cf.at[n]] if n in cf.at and cf.at[n] in s.x else 0.
    M=C['8']; M8=(M+M.T)/2*(1-np.eye(len(M)))+2*np.diag(np.diag(M)); M=C['W']; w=(M+M.T)/2*(1-np.eye(3))+2*np.diag(np.diag(M)); a=T['T0,0,2,0'].index
    for x,y in (('76.0','38.1'),('76.1','38.0')):
        v=-g(y)*ex.s[j(x)]*ex.s[j(y)]; w[a(j('44.0')),a(j(x))]+=v; w[a(j(x)),a(j('44.0'))]+=v
    S=lambda m:(np.linalg.svd(m,compute_uv=False)*cf.MS).tolist(); r={k:S(C[k]) for k in 'QdeL'}; r['8'],r['W']=S(M8),S(w); r['tuned']=r['L'][-1:]; r['L']=r['L'][:-1]; return r
def setup(tag,o,on,y):
    n=len(on); cf.STORE[tag]={'names':[nm[i] for i in on],'raw':on,'log values':np.c_[y[:n],y[n:]].tolist()}; cf.store=lambda t,**a: cf.STORE.setdefault(t,{}).update(a)
    pickle.dump({**{k:[] for k in cf.B},**o},open(f'{X}/long{tag}.pkl','wb')); return At(tag)
if __name__=='__main__':
    P=json.load(open(os.environ['CORE_DATA']+'/core_m61.json'))
    # control: the stored point with the stored draws
    o40=pickle.load(open(X+'/o40.pkl','rb')); y=np.array(P['log values'],float).T.ravel(); s=setup('A',o40,P['raw'],y); r=pairs('A',100,s); print('control draw 100: here',{k:[f'{x:.2e}' for x in r[k]] for k in ('8','W','Q','L')},'\n   stored',{k:P['draws'][0][k] for k in ('8','W','Q','L')})
    o=pickle.load(open(X+'/o38.pkl','rb')); o={k:[z for z in v if len(z[1])<9] for k,v in o.items()}; o['e']=pickle.load(open(X+'/e38.pkl','rb'))
    on,S=pickle.load(open(X+'/z_D.pkl','rb')); R=[]; s=setup('D',o,on,S[0]); t0=time.time()
    for q in range(100,108):
        R.append(pairs('D',q,s))
        if q==100: print('one draw',round(time.time()-t0,1),flush=True)
    for k in R[0]: print('  ',k,[f"{min(r[k][i] for r in R):.1e}..{max(r[k][i] for r in R):.1e}" for i in range(len(R[0][k]))])
    pickle.dump(R,open(X+'/massD.pkl','wb'))
