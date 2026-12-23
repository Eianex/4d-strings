"""Exact branch and bound over D-flat sets of neutral vevs. For one contact: is there a D-flat set whose span
gives mass to every extra pair and leaves the contact forbidden?"""
import sys; AN=int(sys.argv[1]); OP=sys.argv[2]; LIM=float(sys.argv[3]); sys.argv=['p6','2']
from p6 import *
s_l=[tuple(E["s",i].tolist()) for i in fields]; bH=tuple(E["base"].tolist()); nh=len(hmod); TOR=[[hmod[i] if j==i else 0 for j in range(nh)] for i in range(nh) if hmod[i]]
class Sp:
    memo={}
    def __init__(s,ks):
        h,_,r=fa._int_row_reduce([list(map(int,x)) for x in [*[s_l[k] for k in ks],*TOR]])
        s.h=[(next(i for i,t in enumerate(x) if t),[int(t) for t in x]) for x in h[:r]]
    def red(s,v):
        v=list(v)
        for k,row in s.h:
            c=v[k]//row[k]
            if c: v=[a-c*b for a,b in zip(v,row)]
        return tuple(v)
    def has(s,v): return not any(s.red(v))
t_=lambda v:tuple(int(x) for x in v)
FL={k:{i:t_(E[k,i]) for i in m.f[k]} for k in KIN}
BR={k:{i:t_(-E[k+"b",i]-E["pair",k]-E["base"]) for i in m.f[k+"b"]} for k in rb}      # class of the field that pairs with the bar
ks,sg=OPL[OP]; VL=[k for k in ks if k in rb]                                                 # vectorlike legs
def table():
    out=defaultdict(set)
    for c in itertools.product(*[m.f[k] for k in ks]):
        x=E["op",OP].copy()
        for z,k,i in zip(sg,ks,c): x=x+z*E[k,i]
        for n_ in (0,1): out[t_(x+n_*E["base"])].add(tuple(i for k,i in zip(ks,c) if k in rb))
    return out
X=table()
def norm(v): return tuple(a%h if h else a for a,h in zip(v,hmod))
def info(sp_):
    """(masses possible, {k: field -> (class, fields in class, bars in class)})"""
    out={}
    for k in rb:
        a={i:sp_.red(v) for i,v in FL[k].items()}; b=Counter(sp_.red(v) for v in BR[k].values()); c=Counter(a.values())
        if any(c[x]<y for x,y in b.items()): return None
        out[k]={i:(x,c[x],b[x]) for i,x in a.items()}
    return out
def gens(on,x,keep):
    C=[k for k in on if k not in keep]; step=max(1,len(C)//2); kk=list(keep)
    while True:
        i=0
        while i<len(C):
            t=C[:i]+C[i+step:]
            if Sp([*kk,*t]).has(x): C=t
            else: i+=step
        if step==1: return C
        step//=2
fm={}
def flatc(B):
    B=tuple(B)
    if B not in fm: fm[B]=tuple(flat(B,AN))
    return fm[B]
t0=time.time(); st=Counter(); sols=[]; stack=[(flatc(range(len(fields))),())]; seen=set(); nodes=0; done=True
while stack:
    if time.time()-t0>LIM: done=False; break
    A,K=stack.pop(); nodes+=1
    if (A,K) in seen: continue
    seen.add((A,K))
    if nodes%500==0: print(nodes,len(stack),dict(st),len(A),len(K),round(time.time()-t0),flush=True)
    sA=Sp(A); I=info(sA)
    if I is None: st["mass"]+=1; continue
    sK=Sp(K)
    # legs that stay light whatever is switched off: no bar in their class of A
    def always(legs): return all(I[k][i][2]==0 for k,i in zip(VL,legs))
    live=[]; dead=False; dang=set()
    for x,L in X.items():
        lg=[l for l in L if all(I[k][i][1]>I[k][i][2] for k,i in zip(VL,l))]
        if not lg or not sA.has(x): continue
        if sK.has(x):
            if any(always(l) for l in lg): dead=True; break
            if len(VL)==1: dang|={l[0] for l in lg}
            live.append((1,x))
        else: live.append((0,x))
    if dead: st["fixed"]+=1; continue
    if dang:
        c=Counter(I[VL[0]][i][0] for i in dang); b={v[0]:v[2] for v in I[VL[0]].values()}
        if any(y>b[x] for x,y in c.items()): st["fixed2"]+=1; continue
    if not live: sols.append(A); st["sol"]+=1; print("SOLUTION",A,[fields[k] for k in A],flush=True); break
    free=[x for f,x in live if not f]
    if free:
        best=None
        for x in free[:12]:
            g=gens(A,x,K)
            if best is None or len(g)<len(best): best=g
            if len(g)<=1: break
    else:
        st["free"]+=1; r=[k for k in A if k not in K]
        if not r: st["leaf"]+=1; continue
        best=r[:1]
    kept=list(K); ch=[]
    for k in best:
        B=flatc([a for a in A if a!=k])
        if B and set(kept)<=set(B): ch.append((B,tuple(sorted(kept))))
        kept.append(k)
    ch.append((A,tuple(sorted(kept)))); stack+=ch
print("AN",AN,OP,"nodes",nodes,"COMPLETE" if done else "open",dict(st),"solutions",len(sols),round(time.time()-t0))
