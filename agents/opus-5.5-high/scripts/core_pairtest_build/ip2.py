# ruff: noqa
from ip import *
ch=c.d['chars'][P['parity index']]['field']; EV=[a for a in cn if ch[c.name.index(a)]==0]; assert ON<=set(EV)
ME=[m for m in MON if all(a in EV for a in m)]; ODD=[a for a in cn if a not in EV]
def even(MON,fixed,cost,secs,cap=None): return prog(MON,EV,fixed,cost,secs,cap=cap)
if __name__=='__main__':
    t0=time.time(); print('even fields',len(EV),'products',len(ME),'extra even',[a for a in EV if a not in ON])
    r=even(ME,ON,{},60); print('all 33 on, even fields only:',r[0][:90],r[1] and sorted(r[1]-ON),round(time.time()-t0),flush=True)
    r=even(ME,frozenset(),{a:-10. if a in ON else 1. for a in cn},50); print('most of the 33 on:',r[0][:90],'off',r[1] and sorted(ON-r[1]),'new',r[1] and sorted(r[1]-ON),round(time.time()-t0),flush=True)
