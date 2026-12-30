# ruff: noqa
import sys,json,warnings,numpy as np
warnings.filterwarnings('ignore')
import core_fair1 as c, core_m1both as b
c.load(); c.keep('osc.pkl',[]); c.keep('words.pkl',[]); tag,src=sys.argv[1],sys.argv[2]; part=sys.argv[3]
c.OUT=c.WORK/f'm{tag}.json'; c.STORE=json.loads(c.OUT.read_text()) if c.OUT.exists() else {}
if part=='lists':
    z=json.loads((c.WORK/'pt.json').read_text())[tag.split('_')[0]]
    if src!='four':
        r=json.loads((c.WORK/src).read_text()); n=len(z['names']); w=r['log values, phases']; z['log values']=[[w[i],w[n+i]] for i in range(n)]
    c.store(tag,**{k:z[k] for k in ('names','raw','log values','exact_zeros')})
    on=[c.at[x] for x in z['names']]; y=np.array(z['log values'],float)[:,0]
    print(tag,'largest octet products of any length (GeV)',[('%.0e'%b.gev(v),len(w)) for v,w in b.octet(on)(b.sizes(on,y),3)])
    b.lists(tag,'',9)
else:
    b.masses(tag,4)
