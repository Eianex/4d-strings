# ruff: noqa
# products for a new set: python lst2.py TOP OUT name,name,...
import os,pickle,time,sys
import generic_count_rank as gr
X=os.environ['X']; on=sys.argv[3].split(','); t0=time.time(); t=gr.Terms(X+'/L.pkl',0,on); nm=t.c.name; s=set(t.on); out=[]
for k in range(3,int(sys.argv[1])+1):
    for x in [None,*[j for j in t.one if j not in s]]:
        f=[] if x is None else [x]
        out+=[(k,None if x is None else nm[x],tuple(sorted(nm[t.on[i]] for i in r))) for r in t.rows(f,k-len(f))]
    print(k,sum(z[0]==k for z in out),'all on',sum(z[0]==k and z[1] is None for z in out),round(time.time()-t0,1),flush=True)
pickle.dump(out,open(X+'/'+sys.argv[2],'wb'))
