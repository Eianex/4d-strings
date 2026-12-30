# ruff: noqa
from mass import *; import f as FO, core_forces1 as cf1
class At(cf.At):
    def draw(s,seed):
        r=super().draw(seed); c=s.p.t.c; ex=s.p.ex; T=cf.T; j=lambda n:c.name.index(n)
        g=lambda n:s.x[cf.at[n]] if n in cf.at and cf.at[n] in s.x else 0.
        M=s.C['8']; s.M8=(M+M.T)/2*(1-np.eye(len(M)))+2*np.diag(np.diag(M))
        M=s.C['W'].copy(); w=(M+M.T)/2*(1-np.eye(3))+2*np.diag(np.diag(M)); a=T['T0,0,2,0'].index
        for x,y in (('76.0','38.1'),('76.1','38.0')):           # exact cubic coefficient -1 in the frame of the table; it is not reached through the oscillator state
            v=-g(y)*ex.s[j(x)]*ex.s[j(y)]; w[a(j('44.0')),a(j(x))]+=v; w[a(j(x)),a(j('44.0'))]+=v
        s.MW=w; S=lambda m:(np.linalg.svd(m,compute_uv=False)*cf.MS).tolist(); r['8'],r['W']=S(s.M8),S(s.MW); return r
def force(r,ms=1e8,f=3):
    rest=[(k,q) for k in 'QdeL' for q in r[k]]
    return FO.run(r['8'],r['W'],rest,ms=ms,f=f)
if __name__=='__main__':
    tag,K,zs,ds=sys.argv[1],int(sys.argv[2]),eval(sys.argv[3]),int(sys.argv[4]); t0=time.time(); on=put(tag,0)
    if K: cf.long(tag,K); print(round(time.time()-t0,1),flush=True)
    for z in zs:
        put(tag,z); s=At(tag); v=np.exp(np.array(cf.STORE[tag]['log values'])[:,0]); print('zero',z,'values',round(v.min(),4),round(v.max(),3))
        for q in range(100,100+ds):
            r=s.draw(q); print('  ',{k:' '.join(f'{x:.0e}' if k in 'QdeL8W' or k=='tuned' else f'{x:.1e}' for x in v) for k,v in r.items()}); print('      miss',{f:force(r,f=f)[0] for f in (1,3)},round(time.time()-t0,1),flush=True)
