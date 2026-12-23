"""Exact search: is there a D-flat set of neutral vevs that gives mass to all extra pairs and forbids the contacts?"""
from p1 import *
AN=int(sys.argv[1]); OPS=sys.argv[2].split(",") if len(sys.argv)>2 else list(em.OPERATORS); LIM=float(sys.argv[3]) if len(sys.argv)>3 else 500
# classes of equal label: fields with the same label act identically on spans
lab_of=[s_[i] for i in fields]
def contacts(sp_,l,lightonly=True):
    out={}
    for op in OPS:
        *names,s=em.OPERATORS[op]; sign=(1,1,1,1) if s<0 else (1,1,-1,-1); types=[]
        for k,z in zip(names,sign):
            t={}
            for i in leg[k]:
                c=sp_.red(f_[i]); 
                if lightonly and k in l and l[k][c]<=0: continue
                t.setdefault(sp_.red(f_[i] if z>0 else neg(f_[i])),i)
            types.append(t)
        for c in itertools.product(*types):
            v=neg(add(*c))
            for n_ in (0,1):
                x=tuple(a+n_*b for a,b in zip(v,base))
                if sp_.has(x): out[op]=(x,[t[y] for t,y in zip(types,c)]); break
            if op in out: break
    return out
def bad(spk,spa):
    """True if, for every set between the kept fields and A, some contact with one vectorlike leg stays light:
    the dangerous legs must all pair up, and pairs only form inside a class of A"""
    for op,k in (("QQQL","L"),("QQu*e*","e")):
        if op not in OPS: continue
        QQ={add(f_[i],f_[j]) for i in leg["Q"] for j in leg["Q"]}
        tr={add(x,f_[i]) for x in QQ for i in leg["Q"]} if k=="L" else {add(x,neg(f_[i])) for x in QQ for i in leg["u"]}
        T3={spk.red(x) for x in tr}; T3|={spk.red(add(x,base)) for x in T3}
        z=-1 if k=="L" else 1                       # leg class that closes the contact
        dang=[i for i in m.f[k] if spk.red(tuple(-z*0+(-t if k=="L" else t) for t in f_[i])) in T3]
        b=Counter(spa.red(neg(add(f_[i],base))) for i in m.f[k+"b"]); a=Counter(spa.red(f_[i]) for i in dang)
        if any(x>b[c] for c,x in a.items()): return True
    return False
def gens(on,x,keep):
    """small subset C of on (keeping `keep` first) with x in span(keep+C)"""
    C=[k for k in on if k not in keep]
    # greedy deletion, blocks first
    step=max(1,len(C)//2)
    while True:
        i=0
        while i<len(C):
            t=C[:i]+C[i+step:]
            if Span([lab_of[k] for k in [*keep,*t]]).has(x): C=t
            else: i+=step
        if step==1: break
        step//=2
    return C
if __name__=="__main__":
    t0=time.time(); nodes=0; best=[]; stats=Counter(); seen=set()
    first=tuple(flat(range(len(fields)),AN)); stack=[(first,())]; open_=False
    while stack:
        if time.time()-t0>LIM: open_=True; break
        A,K=stack.pop(); nodes+=1
        if (A,K) in seen: stats["seen"]+=1; continue
        seen.add((A,K))
        sp_=Span([lab_of[k] for k in A]); l=light(sp_)
        if l is None: stats["mass"]+=1; continue
        spk=Span([lab_of[k] for k in K])
        if bad(spk,sp_): stats["fixed_light"]+=1; continue
        c=contacts(sp_,l)
        if not c: best.append(A); print("SOLUTION",A,[fields[k] for k in A]); stats["sol"]+=1; break
        # choose the contact with the smallest set of missing generators
        opts=[]
        for op,(x,ext) in c.items():
            g=gens(A,x,K); opts.append((len(g),op,g,x))
        opts.sort(key=lambda z:z[0]); n_,op,g,x=opts[0]
        if n_==0:
            # contact fixed by the kept fields; decide whether it is light in every subset
            stats["fixed"]+=1; 
            if set(A)==set(K): continue
            stats["fixed_open"]+=1
            spk=Span([lab_of[k] for k in K]); lk=contacts(spk,None or l,True)
            # conservative branch on any other field
            r=next(k for k in A if k not in K); g=[r]
        kept=list(K)
        ch=[]
        for k in g:
            B=flat([a for a in A if a!=k],AN)
            if B and set(kept)<=set(B): ch.append((tuple(B),tuple(sorted(kept))))
            kept.append(k)
        if set(kept)<=set(A) and len(kept)>len(K): ch.append((A,tuple(sorted(kept))))
        stack+=ch[::-1][::-1]
        if nodes%200==0: print(nodes,len(stack),dict(stats),len(A),len(K),round(time.time()-t0),flush=True)
    print("AN",AN,OPS,"nodes",nodes,"open" if open_ else "complete",dict(stats),"solutions",len(best))
