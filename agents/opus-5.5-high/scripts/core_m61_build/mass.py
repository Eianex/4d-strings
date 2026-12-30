# ruff: noqa
import sys,time; from pt import *
import lowpar as lp, ip, m1_m4_vacuum as mv, warnings; warnings.filterwarnings('ignore')
from pathlib import Path
mv.DATA=Path(X+'/data'); mv.QUARTIC=dict(mv.QUARTIC); mv.QUARTIC['7FC8358B7819:0:2']='m61_quartic.json'; mv.sc=mv.sc
import m1_m4_score, m1_m4_physics as ph
cf.mv=mv; cf.WORK=Path(X); nm=J['names']
def put(tag,k=0):
    on,s=pickle.load(open(f'{X}/z_{tag}.pkl','rb')); y=s[k]; n=len(on)
    cf.STORE[tag]={'names':[nm[i] for i in on],'raw':on,'log values':np.c_[y[:n],y[n:]].tolist()}
    cf.store=lambda t,**a: cf.STORE.setdefault(t,{}).update(a)
    return on
if __name__=='__main__':
    tag,K=sys.argv[1],int(sys.argv[2]); t0=time.time(); on=put(tag); cf.long(tag,K); print(round(time.time()-t0,1),flush=True)
    s=cf.At(tag); print('exact terms, worst fit to invariants',s.p.worst,'F program: equations',s.p.ne,round(time.time()-t0,1),flush=True)
    r=s.p.every(np.r_[np.log(abs(s.v)),np.angle(s.v)])[0]; print('second program |F|',abs(r[:2*s.p.ne]).max(),'|D|x30',abs(r[2*s.p.ne:]).max())
    r=s.draw(100); print({k:[f'{x:.1e}' for x in v] for k,v in r.items()}); print(s.q.stat, s.q.worst, round(time.time()-t0,1))
