# ruff: noqa
import full; from full import *
put('S40',4); full.At('S40'); cf.At=full.At; cf.SCR=Path(X); w=sys.argv[1]; t0=time.time()
import mass
if w=='nu':
    cf.ct=cf.ct; neu=list(cf.ct.neu); cf.back={i:nm.index(n) for i,n in enumerate(cf.nm) if n in nm}; cf.FL=nm; cf.moved=moved; cf.neutrinos('S40',int(sys.argv[2]))
if w=='p': cf.proton('S40')
if w=='two': cf.second('S40')
if w=='rule':
    cf.WORK=Path(X); cf.RAWQ=np.array([f['charge'] for f in json.load(open(X+'/data/a2cubed_7FC8358B7819:0:2_fields.json'))['fields']]); cf.rule('S40',int(sys.argv[2]),float(sys.argv[3]))
print(w,round(time.time()-t0,1)); print({k:v for k,v in cf.STORE['S40'].items() if k not in('names','raw','log values')})
