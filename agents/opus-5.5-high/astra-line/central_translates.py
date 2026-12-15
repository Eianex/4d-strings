import sympy as sp
from collections import Counter
from strings4d.z6ii_anomaly import twisted_net
from test_orbit_twist import G
import complete2 as C2
m,b1,g1,P,B=C2.m,C2.b1,C2.g1,C2.P,C2.B
for rep in [(0,0,0,1,2,3),(0,0,1,2,3,0),(0,0,0,2,1,3)]:
    h=sp.Matrix([rep])*P.T; aa=tuple(int(v) for v in h*B.inv())
    tw=twisted_net(m,aa)
    for k in (1,2,3):
        lab=Counter()
        for q,n in tw[k].items():
            for sg in (1,-1):
                lam=(sp.Matrix([[sg*v for v in q]])*g1.inv()*b1)[0,6:12]*P
                lab[tuple(lam)]+=sg*n
        lab={kk:v for kk,v in lab.items() if abs(v)>1e-9}
        # Weyl-invariant data: for each charge, norm and orbit of phases w.r.t. shift
        inv=Counter(((sp.Matrix([kk])*G*sp.Matrix([kk]).T)[0], round(v)) for kk,v in lab.items())
        # pairing with the shift
        sh=sp.Matrix([rep])/6
        ph=Counter(((sp.Matrix([kk])*G*sh.T)[0]%1, round(v)) for kk,v in lab.items())
        print(rep,k,dict(inv),dict(ph))
