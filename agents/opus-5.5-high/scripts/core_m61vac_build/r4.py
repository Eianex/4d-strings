# ruff: noqa
from four import *
import twist_phase as tp
al=amp.al
# (1) no untwisted field: Many(m=0) against twist_phase.Four on the string's own quartics with four twist fields
r=pickle.load(open(X+'/raw.pkl','rb')); n=0
for q,vv in r['val'].items():
    if sum(al.tw[i] for i in q)==4 and abs(vv[0])>1e-6 and n<4:
        import itertools
        for p in itertools.permutations(q):
            f=tp.Four(FORM,p,14.); g=ft.Many(FORM,p,[],14.)
            if f.ok and g.ok and not g.excited: break
        else: continue
        x=np.array([.3+.2j,.4-.3j]); a=f.value(f.channel('abcd'),x); b=ft.correlator([(1,g)],x,[])
        print('m=0 against Four',q,np.round(b/a,6),'weights',round(f.weight/g.weight,6)); n+=1
# (2) untwisted field -> twist field D: 2^(-o^2) y^(e.d-o^2/2) x phase x the function without it
def chk(w):
    ids=[IX[a] for a in w.split()]; tw=[i for i in ids if al.tw[i]]; ev=[i for i in ids if not al.tw[i]]
    for p in itertools.permutations(tw):
        t=ft.terms(FORM,p,ev)
        if not t: continue
        for wt,f in t[:2]:
            (k,v)=f.pieces[0]; e=al.e(v); o=v-e; ip=lambda a,b: np.array([al.ip(a,b,al.metl),al.ip(a,b,al.metr)])
            g=ft.Many.__new__(ft.Many); g.__dict__.update({z:u for z,u in f.__dict__.items() if z!='ch'}); g.pieces=[]
            d=f.kets['d'][0]; g.kets={**f.kets,'d':(d+e,f.kets['d'][1]+al.c(k,d))}
            x=np.array([.3+.2j,.4-.3j]); ex=ip(e,d)-ip(o,o)/2
            for ep in (1e-3,1e-5):
                y=ep*np.exp(1j*np.array([.7,-1.1])); a=ft.correlator([(1,f)],x,[y]); b=ft.correlator([(1,g)],x,[])*2.**-ip(o,o).sum()*np.exp(ex[0]*np.log(y)+ex[1]*np.conj(np.log(y)))
                print('m=1, y -> D',p[:4],'y',ep,'ratio',np.round(a/b,4))
        return
chk('37.0 40.0 80.1 82.1 89.1')
