# ruff: noqa
import os, sys, pickle, itertools, time, numpy as np
import real_w, higher_couplings_mc as mc, m15_degree78_four_twist as ft
class St:
    def __init__(s, lab, fld):
        s.amp,s.d,s.new,s.osc=real_w.load(fld); s.F=pickle.load(open(fld,'rb'))['f']
        from e62f_set_rules import Content; from wide2_chosen import normalise
        s.c=c=Content(lab,0); normalise(c); at={}
        for i,x in enumerate(s.F): at.setdefault((tuple(map(int,x[1])),tuple(map(int,x[5]))),[]).append(i)
        s.IX={}; s.old={}
        for j,n in enumerate(c.name):
            k=at.get((tuple(int(v) for v in c.q[j]),tuple(int(v) for v in -c.r[j])),[])
            if len(k)==1 and k[0] in s.new and n not in s.IX: s.IX[n]=s.new[k[0]]; s.old[n]=k[0]
        s.nm={i:n for n,i in s.IX.items()}; s.form=None
    def tw(s,w): return sum(bool(s.amp.al.tw[s.IX[a]]) for a in w.split())
    def arr4(s,w,limit=99,tries=3):
        s.form=s.form or ft.form_of(s.amp)
        ids=[s.IX[a] for a in w.split()]; tw=[i for i in ids if s.amp.al.tw[i]]; ev=[i for i in ids if not s.amp.al.tw[i]]; out=[]
        for p in dict.fromkeys(itertools.permutations(tw)):
            if p[0]>p[1]: continue
            t=ft.terms(s.form,p,ev)
            if t is None: continue
            out.append((p,ev,t))
            if len(out)>=limit: break
        return out
LAM=2.235260532105804
def cached():
    """setup once"""


    W=os.environ['WORK']; s=St(W+'/8F71D8187AE6.pkl',W+'/M62.f.pkl'); s.form=ft.form_of(s.amp); return s
def direct(s,w,samples=30000,k=2,seed=1,limit=99,tries=3,say=True):
    t0=time.time(); A=[]
    for p,ev,t in s.arr4(w,limit):
        t=ft.merged(t,len(ev)) if t else t
        if not t: A.append((9.,0,p,ev,[])); continue
        c=ft.collisions(t,len(ev),tries=tries); A.append((min(v[0] for v in c.values()),len(t),p,ev,t))
    if say: print(w,'arrangements (margin, pieces)',[(a[0],a[1]) for a in A],round(time.time()-t0,1),flush=True)
    R=[]
    for a in sorted([a for a in A if a[1]],key=lambda z:(-min(z[0],.6),z[1]))[:k]:
        v,e,ei,b=ft.direct(a[4],len(a[3]),samples,seed,lam=LAM); R.append((v.real,e,a[0]))
        if say: print('   ',[s.nm[i] for i in a[2]],f'margin {a[0]:.2f} pieces {a[1]}: {v.real:+.4f} +- {e:.4f} im {v.imag:+.4f} +- {ei:.4f} biggest {b:.4f}',round(time.time()-t0,1),flush=True)
    return R
