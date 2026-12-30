# ruff: noqa
from full import *
tag=sys.argv[1]; a,b=int(sys.argv[2]),int(sys.argv[3]); t0=time.time(); put(tag,0); out=[]
for z in range(a,b):
    put(tag,z); s=At(tag); R=[s.draw(q) for q in range(100,108)]
    m={(ms,f):[force(r,ms=ms,f=f)[0] for r in R[:8 if ms==1e8 else 3]] for ms,f in ((1e8,1),(1e8,3),(1e8,10),(1e7,3),(1e9,3))}
    out.append((z,R,m)); print(z,'min pair',f"{min(min(r[k]) for r in R for k in 'QdeL8W'):.0e}",{k:(min(v),float(np.median(v)),max(v)) for k,v in m.items()},round(time.time()-t0,1),flush=True)
pickle.dump(out,open(f'{X}/allz_{tag}_{a}.pkl','wb'))
