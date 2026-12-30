# ruff: noqa
# control: four-twist program with no untwisted field against the exact quartic table of M62, integral and sign
from st import *; import json
s=cached(); q=json.load(open(os.environ['CORE_DATA']+'/core_m62_quartic.json')); t0=time.time(); n=0; back={v:k for k,v in s.old.items()}
tab={tuple(sorted(t)):z for t,z in q['lambda']}
for t,z in q['lambda']:
    if abs(z)<1e-6 or not all(i in back for i in t): continue
    w=[back[i] for i in t]
    if s.tw(' '.join(w))!=4 or n>=3 or len(set(w))<4: continue
    print(w,'exact/Lambda',round(z/LAM,5)); direct(s,' '.join(w),40000,2,1,2); n+=1
