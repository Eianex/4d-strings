# ruff: noqa
import sys,time,pickle,os
import core_review1_terms as ct
off=set(sys.argv[1].split()); tag=sys.argv[2]
ct.ON=[j for j in ct.ON if ct.NAME[j] not in off|{'59.2','115.1','69.1','101.1'}]; q=ct.ON.index(ct.NAME.index('60.0'))
t0=time.time(); out=[]
for k in range(3,13):
    for f in [j for j in ct.NEU if j not in ct.ON]:
        out+=[(ct.NAME[f],tuple(ct.NAME[ct.ON[i]] for i in r)) for r in ct.products([f],k-1)]
pickle.dump(out,open(ct.WORK/f'eq{tag}.pkl','wb')); print(tag,'eq products',len(out),round(time.time()-t0),flush=True)
for k in range(8,15):
    for r in sorted({tuple(sorted([q,*r])) for r in ct.products([ct.ON[q]],k-1)}): print('W0',k,' '.join(ct.NAME[ct.ON[i]] for i in r))
    print(k,round(time.time()-t0),flush=True)
