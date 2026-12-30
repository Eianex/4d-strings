# ruff: noqa
from four import *
# four twist fields: every arrangement, terms before merging, largest |sum| / largest |piece| at random points
rng=np.random.default_rng(4)
for w in ('38.0 40.0 40.1 80.1 59.0 86.0','38.0 40.1 40.1 80.0 59.0 86.0','38.1 40.0 40.0 80.1 59.0 86.0','38.1 40.0 40.1 80.0 59.0 86.0','37.0 40.0 80.1 82.1 89.1'):
    ids=[IX[a] for a in w.split()]; tw=[i for i in ids if amp.al.tw[i]]; ev=[i for i in ids if not amp.al.tw[i]]; out=[]
    for p in dict.fromkeys(itertools.permutations(tw)):
        if p[0]>p[1]: continue
        t=ft.terms(FORM,p,ev)
        if t is None: out.append('excited'); continue
        if not t: out.append('no term'); continue
        x=rng.normal(size=4)*.3+.4+.5j; ys=[rng.normal(size=4)+.6j*rng.normal(size=4) for _ in ev]
        one=[abs(a*ft.correlator([(1,f)],x,ys)).max() for a,f in t]; s=abs(ft.correlator(t,x,ys)).max(); out.append((len(t),f'{max(one):.1e}',f'{s/max(max(one),1e-99):.1e}'))
    print(w,Counter(map(str,out)),flush=True)
# two twist fields: arrangements, pieces, pointwise size
for w in ('113.0 113.0 38.0 59.0 80.1 86.0','113.0 113.0 38.1 59.0 80.0 86.0','113.0 15.0 38.0 40.1 59.0 86.0','113.0 15.0 38.1 40.0 59.0 86.0','113.0 15.0 37.0 82.1 89.1'):
    print(w,[(a[0],a[1],a[2],a[3]) for a in arr(w)],flush=True)
