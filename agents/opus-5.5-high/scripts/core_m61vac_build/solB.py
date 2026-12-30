# ruff: noqa
from w6 import *
from scipy.optimize import least_squares
P=json.load(open(os.environ['CORE_DATA']+'/core_m61.json')); v0={a:(float(x),float(y)) for a,(x,y) in zip(P['names'],P['log values'])}
L=pickle.load(open(X+'/lst39b.pkl','rb')); K=int(sys.argv[1]); names=[a for a in P['names'] if a!='37.0']+['57.0']; on=[ixn[a] for a in names]; n=len(on); v0['57.0']=(np.log(.01),0.)
y0=np.array([v0[a] for a in names]).T.ravel()
w=W([t for t in L if t[0]<=K],int(sys.argv[2])); w.install(); p=Point(on); en=[nm[i] for i in p.eq]; k=len(en)
print('W to',K,'equations',k,{a:int((p.r==i).sum()) for i,a in enumerate(en)}); print(Counter((len(t),h) for t,h in w.how.items()))
r=p.every(y0)[0]; print('start',{a:round(float(abs(r[i]+1j*r[k+i])),2) for i,a in enumerate(en)})
if __name__=='__main__':
  rng=np.random.default_rng(1)
  for s in range(5):
    y=y0+(0 if s==0 else np.r_[rng.normal(0,.3,n),rng.normal(0,.5,n)]); y[:n]=np.minimum(y[:n],np.log(.5))
    o=least_squares(lambda y:p.every(y)[0],y,lambda y:p.every(y)[1],xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=500,bounds=(np.r_[np.full(n,-14.),np.full(n,-90)],np.r_[np.full(n,np.log(.6)),np.full(n,90)]))
    rr=p.every(o.x)[0]; v=np.exp(o.x[:n])
    print('start',s,'cost',f'{2*o.cost:.1e}',{a:round(float(abs(rr[i]+1j*rr[k+i])),2) for i,a in enumerate(en) if abs(rr[i]+1j*rr[k+i])>.005},'D',f'{abs(rr[2*k:]).max()/30:.1e}','smallest',sorted((round(float(a),4),b) for a,b in zip(v,names))[:4],'largest',round(v.max(),2),'moved',sorted(((round(float(v[i]/np.exp(v0[a][0])),2),a) for i,a in enumerate(names) if a!='57.0'),key=lambda z:-abs(np.log(z[0])))[:6],flush=True)
    if 2*o.cost<1e-20: pickle.dump((names,o.x),open(X+f'/B{K}_{sys.argv[2]}_{s}.pkl','wb'))
