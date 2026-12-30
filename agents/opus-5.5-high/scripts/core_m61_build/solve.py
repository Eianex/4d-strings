# ruff: noqa
import sys,pickle,time; from pt import *
tag=sys.argv[1]; on=sorted(pickle.load(open(f'{X}/{tag}.pkl','rb'))); nm=J['names']; p=Point(on); n=len(on); print(len(on),'equations',[nm[i] for i in p.eq],'root generators acting',len(p.g))
s,st=p.solve(int(sys.argv[2]),40,3e-3)
print('zeros',len(s),'of',len(st),'best residues',sorted(f'{a:.1e}' for a,_ in st)[:4])
if s:
    s.sort(key=lambda y:np.ptp(y[:n])); pickle.dump((on,s),open(f'{X}/z_{tag}.pkl','wb'))
    y=s[0]; x=np.zeros(len(nm),complex); x[on]=np.exp(y[:n]+1j*y[n:]); sv=np.linalg.svd(moved(x),compute_uv=False); print('hidden generators broken',(sv>1e-9*sv[0]).sum(),'gap',sv[sv>1e-9*sv[0]][-1]/sv[0]); sj=np.linalg.svd(p.every(y)[1],compute_uv=False); print('conditions',(sj>1e-8*sj[0]).sum(),'of',2*n)
    print({nm[i]:round(float(abs(x[i])),3) for i in on})
    print([round(float(np.exp(q[:n]).min()),4) for q in s],[round(float(np.exp(q[:n]).max()),3) for q in s])
