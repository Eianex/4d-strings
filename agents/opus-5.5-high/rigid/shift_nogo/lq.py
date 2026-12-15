# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
import pickle, time
import test_rigid_diag_colour as tdc, test_rigid_vi_three as v3
O='local/scratch/diag'
r=pickle.load(open(f'{O}/yall_VI_n3_0_99.pkl','rb'))+pickle.load(open(f'{O}/yall_VI_n3_6_99.pkl','rb'))
for x in r:
    if x['i'] not in (0,2,4,9) or not x['found']: continue
    H=tdc._H('VI',x['c'])
    for n,s,y in x['found'][0][1]:
        t=time.time()
        W=[v for _,_,v in H.eff if v3._ip(next(iter(v)),y)==0]
        dim,peel=tdc._stabiliser(H,W,common=True)
        extra={k:v for k,v in peel.items() if k not in ((1,1,0),(0,0,2),(0,0,0))}
        print(x['i'],n,s,'|Y|^2',v3._ip(y,y),'W',len(W),'common',dim,peel,'extra',extra,round(time.time()-t),flush=True)
        print('   Y',' '.join(str(a) for a in y),flush=True)
