from g3 import *
em0=lambda x: x["col"]==(0,0) and x["t3"]*3+x["Y"]==0
neu=lambda x:(x["col"],x["t3"],x["Y"])==((0,0),0,0)
for pt in ("valley","generic"):
    S=mp.model(pt); s=Fake(); s.S=S; s.E=ends(S); M=pickle.load(open(f'/tmp/valley-p/masses_{pt}.pkl','rb')); s.soft=lambda m:M[m]
    for sign in (1,-1):
      for m in (.02,.1,.2,.3162,.4):
        for lab,only in (("Q=0 vevs",em0),("neutral",neu)):
            if sign<0 and lab!="neutral": continue
            L,w,mu,D,V,sf=qp(s,m,only=only,T=sign*S.trace)
            r={i:(M[m][i][0],M[m][i][1]) for i in M[m]}
            lo=summ(S,M[m],s.E,D,-.02*m*m*10)
            org=summ(S,M[m],s.E,sign*S.trace@S.gi,-1e-6)
            print('== FI sign',sign,lab,pt,m,'V',round(V,3),'doublets on',[(name(S.S[i]),S.S[i]["k"],round(float(w[k]),2)) for k,i in enumerate(L) if w[k]>1e-3 and S.S[i]["t3"]])
            print('   negative after:',{k:{float(a):b for a,b in v.items()} for k,v in lo.items()})
            if lab=="neutral": print('   negative at origin:',{(k[0],k[1],k[2]):{float(a):b for a,b in v.items()} for k,v in org.items()})
