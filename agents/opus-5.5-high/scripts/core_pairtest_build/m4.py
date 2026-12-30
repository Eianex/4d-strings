# ruff: noqa
import json,os,pickle,numpy as np
from math import factorial; from collections import Counter
from st import *
s=cached(); q=json.load(open(os.environ['CORE_DATA']+'/core_m62_quartic.json')); P=json.load(open(os.environ['CORE_DATA']+'/core_m62.json'))
sg=pickle.load(open(os.environ['WORK']+'/m3_5.pkl','rb'))[5]; back={v:k for k,v in s.old.items()}
c=s.c; neu=[c.name[j] for j,t in enumerate(c.type) if t=='1' and c.name[j] in s.old]; print('neutral with amplitude',len(neu),'missing',[c.name[j] for j,t in enumerate(c.type) if t=='1' and c.name[j] not in s.old])
ix={n:i for i,n in enumerate(neu)}; T=[]
for tab,g in ((q['C3'],1.),(q['lambda'],1.12)):
    for t,z in tab:
        if abs(z)>1e-6 and all(i in back and back[i] in ix for i in t): T.append(([ix[back[i]] for i in t],z*g/np.prod([factorial(v) for v in Counter(t).values()])))
def hess(x,T=T):
    n=len(neu); H=np.zeros((n,n),complex); F=np.zeros(n,complex)
    for t,z in T:
        for a in range(len(t)):
            r=t[:a]+t[a+1:]; F[t[a]]+=z*np.prod(x[r])
            for b in range(len(t)):
                if a!=b: r=[t[i] for i in range(len(t)) if i not in(a,b)]; H[t[a],t[b]]+=z*np.prod(x[r])
    return F,H
SRC={'0.7':('1.1 23.0 43.0 45.0 82.0 112.0',.498),'7.0':('10.3 45.0 82.0 88.0 107.0 109.0',-.664),'54.0':('10.3 41.0 45.0 112.0 119.0 129.0',-.062),'73.0':('11.1 26.1 28.1 88.0 109.0 112.0',.632),'51.0':('23.0 38.0 41.0 43.0 52.1 102.0',-.793)}
if __name__=='__main__':
  for k in range(4):
    y=np.array(P['points'][k]['log values, phases'],float); x=np.zeros(len(neu),complex)
    for n,a,b in zip(P['on'],y[:33],y[33:]): x[ix[n]]=np.exp(a+1j*b)*sg[n]
    F,H=hess(x); off=[i for i in range(len(neu)) if neu[i] not in P['on']]; on=[ix[n] for n in P['on']]
    print('point',k,'max F',f'{abs(F).max():.0e}','on-off block of H',f'{abs(H[np.ix_(on,off)]).max():.0e}')
    J=np.zeros(len(neu),complex)
    for n,(w,m) in SRC.items(): J[ix[n]]=m*(1.12*LAM)**4*np.prod(x[[ix[a] for a in w.split()]])
    u,S,vh=np.linalg.svd(H); r=int((S>1e-7*S[0]).sum()); print('  rank',r,'of',len(neu),'| S around',S[r-2:r+2])
    N=u[:,r:]; print('  source per field',{n:f'{abs(J[ix[n]]):.1e}' for n in SRC},'| part of the source on massless directions (3,4 fields)',f'{np.linalg.norm(N.conj().T@J):.1e} of {np.linalg.norm(J):.1e}')
    Y=-np.linalg.pinv(H,rcond=1e-7)@J; big=np.argsort(-abs(Y))[:14]; print('  response',{neu[i]+('*' if neu[i] in P['on'] else ''):f'{abs(Y[i]):.1e}' for i in big})
    M=H[np.ix_([ix[n] for n in SRC],range(len(neu)))]
    for n in SRC:
        e=np.zeros(len(neu),complex); e[ix[n]]=1; print('   ',n,'overlap with massless space',round(float(np.linalg.norm(N.conj().T@e)),3),'| couples to',[(neu[i],round(abs(H[ix[n],i]),3)) for i in np.flatnonzero(abs(H[ix[n]])>1e-9)])
