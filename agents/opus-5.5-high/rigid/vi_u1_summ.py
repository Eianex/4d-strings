# ruff: noqa  -- exploratory scratch script (class VI U(1)/SU(5)/SU(6)^2 vacua and class VII, notes 7.8)
import re, sys
from collections import Counter, defaultdict
cur=None; out=defaultdict(Counter); done=Counter()
for l in open('drive.log'):
    if l.startswith('==='):
        cur=re.sub(r'np.int64\((\d+)\)',r'\1',l.strip()); out[cur]; continue
    m=re.match(r'(\d+) x\s+(\S+) n=(\d+) sign=(.) .*?Y=(\[.*?\]) .*?U1part=(\S+) kY=(\S+) \| all: (\{.*?\}) \| D: (\{.*?\}) cert=(\S+)',l)
    if m:
        c,emb,n,s,Y,u1,ky,al,D,cert=m.groups()
        al=eval(al); D=eval(D)
        f=lambda d:(d['colour'],d['weak'],d['cartan']-d['nonab_rank'],tuple(d['comps']))
        sm = D['colour']==6 and D['weak']==2
        out[cur][(emb, n, f(al), f(D), cert, 'SM!' if sm else '')]+=int(c)
    m=re.match(r'\s+(\S+) d (\d+) sols (\d+)',l)
    if m: out[cur][('done',)+m.groups()]+=1
for k,v in out.items():
    print(k[:150])
    for kk,c in sorted(v.items(), key=str): print('   ',c,kk)
