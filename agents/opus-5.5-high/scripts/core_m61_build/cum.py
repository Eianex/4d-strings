# ruff: noqa
import pickle,sys,ip2
from collections import Counter
for a in sys.argv[1:]:
    on=pickle.load(open(f'{ip2.X}/{a}.pkl','rb')); print(a,len(on),{k:(len(e:=ip2.count(on,ip2.words(4,k))),[ip2.nm[f] for f,v in e.items() if v==1]) for k in (3,4,5,6,7,8)})
