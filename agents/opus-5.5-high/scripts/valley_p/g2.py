from g1 import *
def desc(S,i): 
    x=S.S[i]; return (name(x),x["k"],round(float(x["q"]@S.gi@S.trace)),round(mp.bl(x),2),i)
if __name__=="__main__":
  import sys
  for pt in ("valley","generic"):
    Soft.memo=pickle.load(open(f'/tmp/valley-p/memo_{pt}.pkl','rb')) if pt=="valley" else {}
    Soft.q=Q('/tmp/valley-p',pt,al=0)
    s=Soft(W[pt],pt); S=s.S
    if pt=="generic": pickle.dump(s.memo,open(f'/tmp/valley-p/memo_{pt}.pkl','wb'))
    pickle.dump({m:s.soft(m) for m in (.02,.05,.1,.15,.2,.25,.3,.3162,.35,.4)},open(f'/tmp/valley-p/masses_{pt}.pkl','wb'))
    for m in (.02,.1,.2,.3162,.35,.4):
        L,w,mu,D,V,sf=qp(s,m,only=lambda x:(x["col"],x["t3"],x["Y"])==((0,0),0,0))
        print('==neutral only',pt,m,'V',round(V,3),'no vevs',24.0)
        print('  on',[(*desc(S,i),round(w[k],2)) for k,i in enumerate(L) if w[k]>1e-4])
        r=s.soft(m); out={}
        for e in (0,1):
            for i in s.E[e]:
                x=S.S[i]; v=float(x["q"]@D)+sum(r[i][0].values())+r[i][1]
                out.setdefault((name(x),x["k"],round(mp.bl(x),2)),set()).add(round(v,2))
        print('  masses',{k:sorted(map(float,v)) for k,v in out.items() if min(v)<1.2*max(m*m*10,.3) or k[0]!='N'})
