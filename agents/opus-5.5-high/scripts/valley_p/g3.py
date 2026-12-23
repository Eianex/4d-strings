from g1 import *
def summ(S,r,E,D,cut):
    out={}
    for e in (0,1):
        for i in E[e]:
            x=S.S[i]; v=float(x["q"]@D)+sum(r[i][0].values())+r[i][1]
            out.setdefault((name(x),x["k"],round(float(x["q"]@S.gi@S.trace)),round(mp.bl(x),2)),Counter())[round(v,2)]+=1
    return {k:dict(v) for k,v in out.items() if min(v)<cut}
class Fake: pass
if __name__=="__main__":
  for pt in ("valley","generic"):
    S=mp.model(pt); s=Fake(); s.S=S; s.E=ends(S); M=pickle.load(open(f'/tmp/valley-p/masses_{pt}.pkl','rb')); s.soft=lambda m:M[m]
    for m in (.02,.1,.2,.3162,.4):
        for lab,only in (("neutral",lambda x:(x["col"],x["t3"],x["Y"])==((0,0),0,0)),):
            L,w,mu,D,V,sf=qp(s,m,only=only)
            print('==',lab,pt,m,'V',round(V,3),'of 24; on',{(S.S[i]["k"],round(float(S.S[i]["q"]@S.gi@S.trace)),round(mp.bl(S.S[i]),2),i):round(float(w[k]),2) for k,i in enumerate(L) if w[k]>1e-3})
            print('   lowest:',{k:v for k,v in summ(S,M[m],s.E,D,1.5*m*m).items() if k[0]!='N'})
