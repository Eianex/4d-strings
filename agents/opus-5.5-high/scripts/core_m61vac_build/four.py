# ruff: noqa
from mc1 import *
import m15_degree78_four_twist as ft, itertools
FORM=ft.form_of(amp)
def assign(w,limit=99):
    """arrangements of the four twist fields without excited field: (pieces after merging, least margin, twist, others, terms)"""
    ids=[IX[a] for a in w.split()]; tw=[i for i in ids if amp.al.tw[i]]; ev=[i for i in ids if not amp.al.tw[i]]; out=[]
    for p in dict.fromkeys(itertools.permutations(tw)):
        if p[0]>p[1]: continue
        t=ft.terms(FORM,p,ev)
        if t is None: continue
        if not t: out.append((0,9.,p,ev,[])); continue
        t=ft.merged(t,len(ev))
        if not t: out.append((0,9.,p,ev,[])); continue
        c=ft.collisions(t,len(ev),tries=3); out.append((len(t),min(v[0] for v in c.values()),p,ev,t))
        if len(out)>=limit: break
    return out
def run4(w,samples=40000,k=2,seed=1,limit=99):
    t0=time.time(); A=assign(w,limit); inv={i:n for n,i in IX.items()}
    print(w,'assignments',[(a[0],round(a[1],2)) for a in A],round(time.time()-t0,1),flush=True); R=[]
    for a in sorted([a for a in A if a[0]],key=lambda z:(-min(z[1],.6),z[0]))[:k]:
        v,e,ei,b=ft.direct(a[4],len(a[3]),samples,seed,lam=LAM); R.append((v.real,e,a[1],[inv[i] for i in a[2]]))
        print('    ',' '.join(inv[i] for i in a[2]),f'margin {a[1]:.2f} pieces {a[0]}: {v.real:+.4f} +- {e:.4f}  im {v.imag:+.4f} +- {ei:.4f}  biggest {b:.4f}',round(time.time()-t0,1),flush=True)
    return R
