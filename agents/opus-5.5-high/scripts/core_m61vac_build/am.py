# ruff: noqa
# names of the table -> fields of the amplitude; integrals
import os,json,pickle,time
import numpy as np
import real_w, core_octet as co, higher_couplings_mc as mc
from collections import Counter
from math import factorial
X=os.environ['X']; D=os.environ['CORE_DATA']; T=json.load(open(D+'/core_m61_w.json')); P=json.load(open(D+'/core_m61.json')); NM=T['names']; QN=np.array(T['charge']); LAM=2.235260532105804; GST=1.12
amp,dd,new,osc=real_w.load(X+'/f.pkl'); d0=pickle.load(open(X+'/f.pkl','rb')); F=d0['f']
L=pickle.load(open(X+'/L.pkl','rb'))
from generic_count_lib import Model
_m=Model(X+'/L.pkl'); _c=_m.c
at={}
for i,x in enumerate(F): at.setdefault((tuple(map(int,x[1])),tuple(map(int,x[5]))),[]).append(i)
IX={}
for j,n in enumerate(_c.name):
    if n in NM:
        k=(tuple(_c.q[j].tolist()),tuple((-_c.r[j]).tolist())); c=at.get(k,[])
        assert (np.array(_c.q[j])==QN[NM.index(n)]).all()
        if len(c)==1: IX[n]=new[c[0]]
        else: print('no unique state',n,len(c))
TW={n:bool(amp.al.tw[i]) for n,i in IX.items()}
