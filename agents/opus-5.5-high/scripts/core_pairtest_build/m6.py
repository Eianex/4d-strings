# ruff: noqa
import sys,json; import a6; from a6 import *
k,n=int(sys.argv[1]),int(sys.argv[2]); J5=pickle.load(open('m5.pkl','rb'))[0]; o={}
for w in J5[k::n]:
    w=' '.join(w); nt=s.tw(w)
    if nt==4: r=direct(s,w,8000,1,3,1,say=False); o[w]=[r[0][0],r[0][1],4] if r else [0,0,4]; print(w,o[w],flush=True); continue
    out=[]
    for sh in range(len(w.split()) if nt else 12):
        q=v.order(w,sh,0); out.append((v.margin(q),len(v.table(q)),q))
    a=max([a for a in out if a[1]],key=lambda z:(min(z[0],1),-z[1]),default=None)
    r=v.integral(a[2],2.5,1) if a else (0.,0.); o[w]=[r[0],r[1],nt]; print(w,'twist',nt,'margin',a and round(a[0],2),f'{r[0]:+.4f} +- {r[1]:.4f}',flush=True)
json.dump(o,open(f'm6_{k}.json','w'))
