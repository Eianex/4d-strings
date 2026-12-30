# ruff: noqa
import f as FO,json,os,pickle,numpy as np,sys
X=os.environ['X']
def need(r,ms=1e8):
    q=[(k,m) for k in 'QdeL' for m in r[k]]; g=lambda f:FO.run(r['8'],r['W'],q,ms=ms,f=f,grid=np.arange(7,15,1.))[0]
    lo,hi=0.,np.log(300)
    for _ in range(7):
        c=(lo+hi)/2; lo,hi=(lo,c) if g(np.exp(c))<=.5 else (c,hi)
    return round(float(np.exp(hi)),1)
if __name__=="__main__":
  d=json.load(open(os.environ['S']+'/../data/core_fair1.json'))['A']['draws']
  print("M1",[need(r) for r in d],flush=True)
  for z,R,m in pickle.load(open(X+'/allz_S40_0.pkl','rb')): print('M61 zero',z,[need(r) for r in (R if z==4 else R[:3])],flush=True)
