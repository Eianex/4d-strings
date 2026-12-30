# ruff: noqa
import full; from full import *; import shutil
ks,K,secs=sys.argv[1].split(','),int(sys.argv[2]),float(sys.argv[3]); put('S40',4); full.At('S40'); cf.SCR=cf.WORK=Path(X)
cf.RAWQ=np.array([f['charge'] for f in json.load(open(X+'/data/a2cubed_7FC8358B7819:0:2_fields.json'))['fields']])
g=cf.get; cf.get=lambda n:{k:[(f,r) for f,r in v if len(r)<=K] for k,v in g(n).items() if k in ks} if n.startswith('long') else g(n)
print(ks,K,{k:len(v) for k,v in cf.get('longS40.pkl').items()},flush=True); cf.rule('S40',K,secs)
