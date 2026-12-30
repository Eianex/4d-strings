# ruff: noqa
# the point: closest to the stored one with F = D = 0 to K fields; the flat directions are used only to stay close (weight -> 0)
from solC import *
def near(K,draw,y=y0,lim=.45,low=.009,weights=(.1,.01,1e-3,1e-5,0)):
    w=W([t for t in L if t[0]<=K],draw); w.install(); p=Point(on); k=len(p.eq)
    lo,hi=np.r_[np.full(n,np.log(low)),np.full(n,-90)],np.r_[np.full(n,np.log(lim)),np.full(n,90)]; y=np.clip(y,lo+1e-6,hi-1e-6)
    for q in weights:
        f=lambda z: np.r_[p.every(z)[0],q*(z-y0)[:n],q*.3*(z-y0)[n:]]; j=lambda z: np.vstack([p.every(z)[1],np.diag(np.r_[np.full(n,q),np.full(n,.3*q)])])
        o=least_squares(f,y,j,xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=300,bounds=(lo,hi)); y=o.x
    r=p.every(y)[0]; return p,y,float(r@r),w
if __name__=='__main__':
    for K,d in ((6,0),(7,0),(7,1),(8,0),(8,1),(8,2)):
        p,y,c,w=near(K,d); v=np.exp(y[:n]); ch=v/np.exp(y0[:n]); x=np.zeros(len(nm),complex); x[on]=np.exp(y[:n]+1j*y[n:]); sv=np.linalg.svd(moved(x),compute_uv=False)
        print('W to',K,'draw',d,'cost',f'{c:.0e}','values',round(v.min(),4),round(v.max(),3),'broken',(sv>1e-9*sv[0]).sum(),round(sv[21]/sv[0],3),'moved: rms factor',round(float(np.exp(np.sqrt(np.mean(np.log(ch)**2)))),2),sorted(((round(float(a),2),b) for a,b in zip(ch,names)),key=lambda z:-abs(np.log(z[0])))[:9],flush=True)
        if K==6: pickle.dump((on,[y]),open(X+'/z_D.pkl','wb')); print({a:round(float(b),3) for a,b in zip(names,v)})
        pickle.dump(y,open(X+f'/yD{K}_{d}.pkl','wb'))
