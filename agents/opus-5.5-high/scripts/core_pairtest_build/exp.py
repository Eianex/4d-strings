# ruff: noqa
import sys,os,json; os.environ['NS']='0'
import fin
from fin import *
nm_,ref=pickle.load(open('ref.pkl','rb')); assert nm_==NEW
u=dt[np.argmax(abs(dt))]
import sympy
rat=[str(sympy.nsimplify(float(t/u),rational=True,tolerance=1e-9)) for t in dt]
D={'note':'M62 = 8F71D8187AE6. Coefficients of polynomial terms in W, g = 1.12 and symmetry factors inside. Units of the string scale of core_m62.json',
 'repaired':{'on':NEW,'off now':['23.0'],'small, on now':['72.0','118.0'],'equations':{f:[[c,[NEW[i] for i in range(nn) for _ in range(int(e[i]))]] for c,e in eqs[f]] for f in f_},
  'charge x432':np.rint(dq*432).astype(int).tolist(),'trace direction':rat,'trace size':float(u),
  'generators':[[[cn[i],cn[j],round(float(g[i,j]),12)] for i,j in zip(*np.nonzero(abs(g)>1e-12)) if cn[i] in SN or cn[j] in SN] for g in gens],
  'points':[{'V':v,'log values, phases':t} for y,v,t in ref]},
 'products to seven fields':[[list(m)] for m in ME],'stored on':P['on'],'even fields':EV,'coefficients':[[sorted(cn[a] for a in q),z] for q,z in TT if abs(z)>1e-9]}
D['products to seven fields']=[list(m) for m in ME]
import par; D['swap couples']=[{'product':' '.join(r[2]),'ratio':-1 if r[1] else 1,'fields':r[0]} for r in par.rows]
json.dump(D,open('core_pairtest.json','w')); print(os.path.getsize('core_pairtest.json'),len(ME),len(EV))
