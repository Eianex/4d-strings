# ruff: noqa
# exact zero rule on the mass products: python ru.py A|D most secs
import sys; tag,most,secs=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]); sys.argv=['x','1','1']
from ms import *
P=json.load(open(os.environ['CORE_DATA']+'/core_m61.json'))
if tag=='A': o=pickle.load(open(X+'/o40.pkl','rb')); on,y=P['raw'],np.array(P['log values'],float).T.ravel()
else:
    o=pickle.load(open(X+'/o38.pkl','rb')); o={k:[z for z in v if len(z[1])<9] for k,v in o.items()}; o['e']=[(f[::-1],r) for f,r in pickle.load(open(X+'/e38.pkl','rb'))]; on,S_=pickle.load(open(X+'/z_D.pkl','rb')); y=S_[0]
o={k:v for k,v in o.items() if k in 'QdeL8W'}
setup(tag,o,on,y); pickle.dump((o,on,y),open(X+f'/in{tag}.pkl','wb')); cf.WORK=cf.SCR=Path(X); cf.RAWQ=np.array([f['charge'] for f in json.load(open(X+'/data/a2cubed_7FC8358B7819:0:2_fields.json'))['fields']])
cf.rule(tag,most,secs)
