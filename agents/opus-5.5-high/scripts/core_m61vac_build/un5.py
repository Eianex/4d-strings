# ruff: noqa
import sys; kind,lo,hi,drop,out=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4].split(','),sys.argv[5]; sys.argv=['x','1','1']
from mass import *
import generic_count_rank as gr
ct,m=cf.ct,cf.m; P=json.load(open(os.environ['CORE_DATA']+'/core_m61.json')); s=[i for i in P['raw'] if nm[i] not in drop]; t0=time.time(); T=cf.T
t,pos=gr.Terms(X+'/L.pkl',0,[nm[i] for i in s]),{j:i for i,j in enumerate(ct.neu)}; b=m.lattice(ct.neu[s]); w=cf.reduce(b,m.t); A,B_=cf.B[kind]
res=[]; print(kind,[m.c.name[j] for j in T[A]],[m.c.name[j] for j in T[B_]])
for k in range(lo,hi+1):
    for a in T[A][:1]:
        for c in T[B_]:
            if cf.reduce(b,m.x[a]+m.x[c])==w:
                r=t.rows([a,c],k); res+=[((a,c),tuple(pos[t.on[i]] for i in q)) for q in r]
                if len(r): print(k,m.c.name[a],m.c.name[c],len(r),round(time.time()-t0,1),flush=True)
    pickle.dump(res,open(X+'/'+out,'wb'))
