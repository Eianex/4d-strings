# ruff: noqa
import sys,os,json,pickle,numpy as np
from pathlib import Path
S=Path(os.environ['WORK']); OUT=Path(os.environ['CORE_DATA'])/'core_m1ten.json'
import core_m1vac as v, mpmath as mp; mp.mp.dps=60
ct=v.ct; pts={}
def add(name,tag,top,d,eq,cnt):
    r=json.loads((S/f'ref{tag}_{top}_{d}.json').read_text()); z=json.loads((S/'pt.json').read_text())[tag]; nm=z['names']
    E={ct.NAME[j]:[[[mp.nstr(mp.re(mp.mpc(c)),45),mp.nstr(mp.im(mp.mpc(c)),45)],[nm[i] for i in np.repeat(np.arange(len(nm)),e.astype(int))]] for k,c,e in q] for j,q in eq.items() if q and ct.NAME[j] not in ('87.1','124.0','0.3','59.2' if top==8 else '','115.1','69.1','101.1')}
    pts[name]={'names':nm,'raw':[int(q) for q in z['raw']],'log values, phases':r['log values, phases'],'equations':E,'coefficients':cnt}
add('131.0 off, to 12 fields','A1',12,1,pickle.loads((S/'A1'/'eq12_1.pkl').read_bytes()),'to four fields exact; of five to eight 32 computed, 20 drawn; beyond, all drawn')
z=json.loads((S/'pt.json').read_text())
for name,tag in (('131.0 off, to 8 fields','A1'),('123.0 off, to 8 fields','C1')):
    e=pickle.loads((S/tag/'eq8_1.pkl').read_bytes()); add(name,tag,8,1,e,'to four fields exact; five to eight computed or drawn (report)')
m={t:json.loads((S/f'm{t}.json').read_text())[t] for t in ('A1','C1')}
OUT.write_text(json.dumps({'model':'551D40AD725A','points':pts,'four fields, exact':{k:{'names':z[t]['names'],'log values':z[t]['log values']} for k,t in (('131.0 off','A1'),('123.0 off','C1'))},'masses, forces (four draws, lists to 11 values)':{k:{'draws':m[t]['draws'],'forces':m[t]['forces']} for k,t in (('131.0 off','A1'),('123.0 off','C1'))}},indent=0)+'\n')
