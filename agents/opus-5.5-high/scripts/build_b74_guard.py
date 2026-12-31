# ruff: noqa: E402, E501, E701, E702, E731, E741, N803, N806
"""build-b74, second part: is there a U(1) carried by coloured or weak extra pairs and not by the loose ones?  (R18076-R18079, R18140-R18149)

Needs build_count74.py, build_onesize.py, build_m72vac.py (branch build-m72vac) and build_pureworld.py (branch build-pureworld) in PYTHONPATH and in PURE; C74 = folder of build_turn123.py.
In build_count74.py the mother (9, 5, 0, 3) is read from MADRE instead (MADRE=7,14,0,5: SO(10); MADRE=6,14,0,5: E6).
search PICKLE PLACE ... : one whole programme for each kind of coloured or weak pair: the charge q with the largest sum over that kind, sum zero over each loose kind, zero on the
                          neutral fields that D = 0 needs, on our forces, on the hidden force and on the anomaly (time limit 6 s each: a bound is not claimed)
even PLACE ...          : weight of the pairs on the three forces, and first order of the couplings of top, bottom and proton
baryon PLACE ...        : sign rules with quarks odd, leptons and Higgses even
score PICKLE PLACE ...  : strict count of the forces (rule plane by plane of build_count74.py) with everything on, and with each charge found kept whole
"""
import collections
import os
import pickle
import sys
import time

import build_count74 as T
import numpy as np
from build_onesize import kinds, slope
from scipy.optimize import Bounds, LinearConstraint, milp

C = collections.Counter


def unpaid(v,I,J):
    a=C(np.round(v[I],4).tolist()); b=C(np.round(-v[J]+0.,4).tolist())
    m=min(len(I),len(J)); return m-sum(min(n,b[k]) for k,n in a.items())
def run(o,limit=6.,secs=55,show=True):
    t0, s = time.time(), T.String(o)
    X = s.X
    keep=np.vstack([s.x["sm"],s.x["root"],s.t])
    full=np.linalg.svd(X,full_matrices=False)[2][:np.linalg.matrix_rank(X,tol=1e-6)]
    k=keep@full.T; u=np.linalg.svd(k); r=int((u[1]>1e-6).sum()); V=u[2][r:]@full       # possible charges: blind to ours, to the hidden force and to the anomaly
    P=X@V.T; NU,inv=np.unique(np.round(X[s.A],6),axis=0,return_inverse=True); PN=NU@V.T; n,d=len(NU),V.shape[0]
    K=kinds(s.c,s.w,s.y)
    S={w:P[I].sum(0)+P[J].sum(0) for w,(I,J) in K.items()}
    # families enter the sums with the net three; good as a surrogate
    loose=np.array([v for w,v in S.items() if w[0]=="1"])
    A=(NU@full.T).T; t=-(s.t@full.T)/12
    out={}
    for w in [w for w in K if w[0]!="1"]:
        if abs(S[w]).max()<1e-6 or time.time()-t0>secs: continue
        # variables q (d), on (n), x (n)
        Z=np.zeros
        cons=[LinearConstraint(np.hstack([PN,np.eye(n),Z((n,n))]),-np.inf,1),LinearConstraint(np.hstack([-PN,np.eye(n),Z((n,n))]),-np.inf,1),
              LinearConstraint(np.hstack([Z((n,d)),-60*np.eye(n),np.eye(n)]),-np.inf,0),LinearConstraint(np.hstack([Z((A.shape[0],d+n)),A]),t-1e-7,t+1e-7)]
        if len(loose): cons.append(LinearConstraint(np.hstack([loose,Z((len(loose),2*n))]),-1e-7,1e-7))
        m=milp(-np.r_[S[w],Z(2*n)],integrality=np.r_[Z(d),np.ones(n),Z(n)],bounds=Bounds(np.r_[-10*np.ones(d),Z(2*n)],np.r_[10*np.ones(d),np.ones(n),60*np.ones(n)]),constraints=cons,options=dict(time_limit=limit))
        if m.x is None: out[w]=("none",m.status); continue
        q=m.x[:d]
        if abs(S[w]@q)<1e-4: out[w]=(0,m.status); continue
        v=P@q; on=s.A[abs(v[s.A])<1e-5]
        lost={kk:unpaid(v,*IJ) for kk,IJ in K.items()}
        out[w]=(round(float(S[w]@q),2),m.status,{f"{a}({b:g})":z for (a,b),z in lost.items() if z},"loose protected",sum(z for (a,_),z in lost.items() if a=="1"),"even",len(on),on.tolist())
    print("place",o,"| possible charges",d,"distinct neutral",n,"| pairs",{f"{a}({b:g})":min(map(len,z)) for (a,b),z in K.items()},"|",round(time.time()-t0),"s")
    for w,z in out.items(): print("   aim",w,z[:-1] if len(z)>2 else z,flush=True)
    return out

def search(f, *places):
    D = pickle.load(open(f, "rb")) if os.path.exists(f) else {}
    for o in places:
        D[os.environ["MADRE"], o] = run(o)
        pickle.dump(D, open(f, "wb"))


def score(f, *places):
    D = pickle.load(open(f, "rb"))
    for o in places:
        s=T.String(o); seen=set()
        r=T.content(s,most=3); print("place",o,"all on:",end=" "); print(T.score(*r[:3],show=False))
        for w,z in D[os.environ["MADRE"],o].items():
            if len(z)<4: continue
            e=tuple(z[-1])
            if e in seen: continue
            seen.add(e); s.set(np.array(e)); r=T.content(s,most=3)
            lo=collections.Counter(); [lo.update(q) for k,q in r[0].items() if k[0]=="1"]; ot=collections.Counter(); [ot.update(q) for k,q in r[0].items() if k[0]!="1"]
            fam={k:v for k,v in r[1].items() if v}
            print("   aim",w,"on",len(s.N),"rank",len(s.B),"| loose by n",dict(lo),"never",sum(v for k,v in fam.items() if k[0]=="1"),"| coloured, weak by n",dict(ot),"never",sum(v for k,v in fam.items() if k[0]!="1"),"| least miss, x",tuple(round(float(q),2) for q in T.score(*r[:3],show=False)),flush=True)


def even_weight(*places):
    """do the pairs without charge protection weigh the same on the three forces, and at each number of fields?  Then the least number of neutral fields in Q u Hu, Q d Hd, u e D, Q Q D, u d Dbar"""
    for o in places:
        s = T.String(o)
        tab, fam, e, _ = T.content(s, most=3)
        w = 1 / np.array([5 / 3, 1, 1])
        n_ = sorted({n for z in tab.values() for n in z})
        print("place", o, "| (Y / k, weak, colour) of the pairs that weigh with n fields:", {n: np.round(sum(slope(k) * z.get(n, 0) for k, z in tab.items()) * w, 3).tolist() for n in n_}, "| never:", {k: v for k, v in fam.items() if v})
        print("   miss", tuple(round(float(q), 2) for q in T.score(tab, fam, e, show=False)), "| with no pair at all:", tuple(round(float(q), 2) for q in T.score({("2", 3.): {1: 1}}, {}, e, show=False)))
        at = lambda c, w, y, s=s: np.flatnonzero((s.c == c).all(1) & (s.w == w) & (abs(s.y - y) < .02))       # noqa: E731
        Q, Q2, Q3 = at((1, 0), 1, 1), at((-1, 1), -1, 1), at((0, -1), 1, 1)
        terms = {"Q u Hu": (Q, at((-1, 0), 0, -4), at((0, 0), -1, 3)), "Q d Hd": (Q, at((-1, 0), 0, 2), at((0, 0), -1, -3)), "u e D": (at((-1, 0), 0, -4), at((0, 0), 0, 6), at((1, 0), 0, -2)), "Q Q D": (Q, Q2, at((0, -1), 0, -2)), "u d Dbar": (at((-1, 0), 0, -4), at((1, -1), 0, 2), at((0, 1), 0, 2))}
        assert len(Q2) == len(Q3) == len(Q)
        for k, z in terms.items():
            t0, c = time.time(), C()
            for i, j, h in ((i, j, h) for i in z[0] for j in z[1] for h in z[2]):
                if time.time() - t0 > 12:
                    c["not looked at"] += 1
                    continue
                c[s.find(i, j, h, most=3)[0]] += 1
            print("  ", k, "least neutral fields (99: more than 3): number of terms", dict(c), flush=True)


def baryon(*places):
    """sign rules of the charges with every whole coloured field (Q, u, d, D) odd and every whole colourless field of our forces even: Q Q D and u d Dbar go, top and u e D stay.  Is D = 0 left, and what stays without mass?"""
    for o in places:
        s = T.String(o)
        c = T.L.integers(s.X) % 2
        frac = np.round(s.y + 2 * (s.c[:, 0] - s.c[:, 1]) - 3 * s.w).astype(int) % 6 != 0
        col = (s.c != 0).any(1)
        neutral = np.zeros(len(s.X), bool)
        neutral[s.A] = True
        want = [(i, int(col[i])) for i in np.flatnonzero(~frac & ~neutral & (col | (s.w != 0) | (abs(s.y) > .1)))]
        M = np.array([[*c[i], b] for i, b in want], dtype=np.uint8)
        piv, r = [], 0
        for k in range(M.shape[1] - 1):                                 # elimination with 0 and 1
            q = np.flatnonzero(M[r:, k])
            if not len(q):
                continue
            M[[r, r + q[0]]] = M[[r + q[0], r]]
            M[(M[:, k] == 1) & (np.arange(len(M)) != r)] ^= M[r]
            piv.append(k)
            r += 1
        if M[r:, -1].any():
            print("place", o, "no sign rule of the charges", flush=True)
            continue
        n = M.shape[1] - 1
        free_ = [k for k in range(n) if k not in piv]
        base = np.zeros(n, np.uint8)
        base[piv] = M[:r, -1]
        rules = []
        for b in range(min(2**len(free_), 1 << 14)):
            v = np.zeros(n, np.uint8)
            v[free_] = [(b >> k) & 1 for k in range(len(free_))]
            v[piv] = (M[:r, free_] @ v[free_] + base[piv]) % 2
            rules.append(v)
        P = (c @ np.array(rules).T) % 2                                 # field x rule
        sets = {}
        for k in range(P.shape[1]):
            sets.setdefault(P[s.A, k].tobytes(), k)
        print("place", o, "rules", len(rules), "different sets of even neutral fields", len(sets), flush=True)
        best = min(sets.values(), key=lambda k: P[s.A, k].sum())        # the largest even set: forces, top and proton with the rule kept
        s.set(s.A[P[s.A, best] == 0])
        tab, fam, e, _ = T.content(s, most=3)
        w = 1 / np.array([5 / 3, 1, 1])
        print("   largest even set: pairs by fields", {k: v for k, v in tab.items() if v}, "| never", {k: v for k, v in fam.items() if v})
        for n in sorted({n for z in tab.values() for n in z}):
            print("     weight (Y / k, weak, colour) with", n, "fields", np.round(sum(slope(k) * z.get(n, 0) for k, z in tab.items()) * w, 3).tolist())
        print("     weight of those never", np.round(sum(slope(k) * v for k, v in fam.items()) * w, 3).tolist(), "| miss, x", tuple(round(float(q), 2) for q in T.score(tab, fam, e, show=False)))
        at = lambda c, w, y, s=s: np.flatnonzero((s.c == c).all(1) & (s.w == w) & (abs(s.y - y) < .02))       # noqa: E731
        Q, u, H, d, h, E, D = at((1, 0), 1, 1), at((-1, 0), 0, -4), at((0, 0), -1, 3), at((-1, 0), 0, 2), at((0, 0), -1, -3), at((0, 0), 0, 6), at((1, 0), 0, -2)
        for name, z in (("Q u Hu", (Q, u, H)), ("Q d Hd", (Q, d, h)), ("u e D", (u, E, D))):
            print("    ", name, "terms by least number of fields", dict(C(s.find(i, j, k, most=2)[0] for i in z[0] for j in z[1] for k in z[2])), flush=True)
        by = {}
        for j, k in ((j, k) for j in u for k in H):
            r = [int(i) for i in Q if s.find(i, j, k, most=2)[0] == 1]
            if r:
                by.setdefault(int(k), []).append((r, int(j)))
        print("     one-field tops by Higgs: ([Q], u)", by, flush=True)
        t0 = time.time()
        for k in sorted(sets.values(), key=lambda k: P[s.A, k].sum()):
            if time.time() - t0 > 8:
                print("   clock")
                break
            even = s.A[P[s.A, k] == 0]
            if T.L.flat(s.X[even], s.t) is None:
                print("   even", len(even), "D = 0 impossible")
                continue
            s.set(even)
            lost = {}
            for q, (I, J) in kinds(s.c, s.w, s.y).items():
                ok = np.array([[P[i, k] == P[j, k] and s.paid(i, j) for j in J] for i in I])
                z = min(ok.shape) - int((T.match(T.csr_matrix(ok), "column") >= 0).sum())
                if z:
                    lost[f"{q[0]}({q[1]:g})"] = z
            print("   even", len(even), "on", len(s.N), "rank", len(s.B), "never by charges", lost, flush=True)


if __name__ == "__main__":
    {"search": search, "score": score, "even": even_weight, "baryon": baryon}[sys.argv[1]](*sys.argv[2:])
