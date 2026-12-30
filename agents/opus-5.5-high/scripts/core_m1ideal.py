# ruff: noqa: E401, E501, E701, E702, E731, E741
r"""core-m1ideal: is the tree-level W of M1 (551D40AD725A) built from its own equations F = 0?  (report core-m1ideal.md, R13300 to R13319)

groups            : all products of five fields (128 neutral fields) that the leading equations F = 0 tie to one another; classes and relations
five LO HI SECS   : the coefficients of classes LO..HI, and how far they are from the ideal
substitutes SECS KEY... : factors X of up to four fields times the products of one leading equation (KEY = 79, 94, 16, 84), all coefficients
shift             : pairs of products that differ by moving the same momentum G between two untwisted fields, all the rest neutral to G: ratio of the coefficients
table TAG ORDER   : integrand of a ten-field condition (TAG = r9, A, B) with its four twist fields in ORDER (0 = the arrangement used); convergence margins
ten TAG SECS SEED : its integral
summary           : averages
Numbers go to ../data/core_m1ideal.json.  Units and folders as in core_m1vac.py (mu / Lambda^(N-3), one factor 1/n! for equal fields).
Four twist fields: engine of m15_degree78_four_twist.py (R8946).
Run: SCRATCH=.. LABELS=../L.pkl WORK=.. CORE_DATA=.. PYTHONPATH=../../../src:. python core_m1ideal.py <command>      (each about a minute)
"""
import itertools
import json
import math
import pickle
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import core_m1vac as v
import core_review1 as c1
import core_review1_terms as ct
import higher_couplings_mc as mc
import m15_degree78_four_twist as ft
import numpy as np
from twist_phase_five import modulus

OUT, LAM = Path(__file__).resolve().parents[1] / "data" / "core_m1ideal.json", v.LAM
NEU = [j for j in ct.NEU if len(ct.RAW[j]) == 1]
TWI = [int(s) % 2 for s in ct.SEC[:, 0]]
WORK = ct.WORK
NE = 1.45, 1.72, 1.88                             # radial laws of the sampler
np.seterr(all="ignore")


def nm(f):
    return " ".join(ct.NAME[j] for j in f)


def tw(f):
    return sum(TWI[j] for j in f)


def store(key, new):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    d[key] = d.get(key, {}) | new
    OUT.write_text(json.dumps(d, indent=0) + "\n")


def leading():
    """leading part of every equation F = 0: exact table of three fields, of four where there are none of three"""
    own, G = {r[0]: j for j, r in enumerate(ct.RAW) if len(r) == 1 and ct.TYPE[j] == "1"}, (defaultdict(dict), defaultdict(dict))
    for t, c, d in c1.TERMS:
        if d in (3, 4) and abs(c) > 1e-6 and all(i in own for i in t):
            f = [own[i] for i in t]; c = c / np.prod([math.factorial(n) for n in Counter(f).values()])
            for j in set(f):
                r = list(f); r.remove(j); G[d - 3][j][tuple(sorted(r))] = c * f.count(j)
    return G[0] | {j: f for j, f in G[1].items() if j not in G[0]}, G[0]


def groups():
    F, F3 = leading(); H = ct.HASH; start, done, cl = [], set(), {}
    X3 = np.array(list(itertools.combinations_with_replacement(NEU, 3))); h = H[X3].sum(1); o = np.argsort(h); X3, h = X3[o], h[o]
    for f in F3.values():
        if len(f) > 1:
            t = -H[list(next(iter(f)))].sum()
            for X in X3[np.searchsorted(h, t):np.searchsorted(h, t, "right")]:
                ps = [tuple(sorted((*map(int, X), *q))) for q in f]
                if all(tw(p) <= 2 for p in ps) and any(ct.allowed(list(p), 0) for p in ps): start.append(ps[0])
    print("products X * F with five fields and at most two twist fields:", len(start))
    for p in start:
        if p in done: continue
        seen, todo, rel = {p}, [p], {}
        while todo:
            p = todo.pop()
            for phi, f in F.items():
                for q in f:
                    r = Counter(p); r.subtract(q)
                    if min(r.values()) < 0: continue
                    r = tuple(sorted(r.elements()))
                    if (phi, r) in rel: continue
                    rel[phi, r] = {tuple(sorted((*r, *s))): c for s, c in f.items()}
                    todo += [s for s in rel[phi, r] if s not in seen]; seen |= set(rel[phi, r])
        done |= seen; s = sorted(seen); R = [[r.get(q, 0.) for q in s] for r in rel.values()]
        cl[nm(s[0])] = dict(products=[nm(q) for q in s], R=R, F=[f"F({ct.NAME[k[0]]}) x {nm(k[1])}" for k in rel], twists=max(map(tw, s)), left=len(s) - int(np.linalg.matrix_rank(np.array(R))))
    cl = dict(sorted(cl.items(), key=lambda t: (len(t[1]["products"]), t[0]))); old = json.loads(OUT.read_text()).get("five", {}) if OUT.exists() else {}; store("five", {k: old.get(k, {}) | c for k, c in cl.items()})
    print(len(cl), "classes, sizes", [len(c["products"]) for c in cl.values()], "most twist fields", [c["twists"] for c in cl.values()])


def coefficient(w, secs, seed=3):
    """best arrangement of the points by its margin of convergence"""
    c = sorted({(round(v.margin(o), 3), tuple(o)) for sh in range(8) for fl in (0, 1) for o in [v.order(w, sh, fl)] if v.table(o)}, reverse=True)
    if not c: return 0., 0., 9.
    r = v.integral(list(c[0][1]), secs, seed); f = math.prod(math.factorial(n) for n in Counter(w.split()).values())
    return r[0] / f, r[1] / f, c[0][0]


def five(lo, hi, secs):
    d = json.loads(OUT.read_text())["five"]
    for k in list(d)[int(lo):int(hi)]:
        c = d[k]
        if c["twists"] > 2: print(k, "class with four twist fields: not computed"); continue
        c["mu"] = [coefficient(w, float(secs)) for w in c["products"]]; R, u, e = np.array(c["R"]), *np.array(c["mu"]).T[:2]; e = np.maximum(e, 1e-4)
        res = u - np.linalg.lstsq((R / e).T, u / e, rcond=None)[0] @ R; c["outside"] = float(np.linalg.norm(res) / np.linalg.norm(u)) if u.any() else 0.
        c["sigma"] = float(np.sqrt(((res / e)**2).sum())); store("five", {k: c})
        print(c["products"][:3], len(u), "products; coefficients", np.round(u, 3)[:6], "+-", round(e.max(), 3), "| part outside the ideal", round(c["outside"], 3), "sigma", round(c["sigma"]), flush=True)


EQ = {"79": ("10.1 80.0", "48.0 101.1 115.1"), "94": ("111.0 119.0", "112.0 118.0", "56.0 118.0 123.0 131.0"), "16": ("10.1 28.0", "69.0 101.2"), "84": ("35.1 67.0", "48.0 63.0")}
SUB = {"79": ("4.2 6.0 76.0", "62.0 64.0 65.0 79.0", "79.0 88.0 89.0 91.0"), "94": ("10.1 58.0 68.0", "62.0 64.0 65.0 94.1"), "16": ("16.0 62.0 64.0 65.0", "16.0 88.0 89.0 91.0"), "84": ("54.0 118.0 120.0",)}


def substitutes(secs, *keys):
    for k in keys:
        for X in SUB[k]:
            r = {w: coefficient(f"{X} {w}", float(secs)) for w in EQ[k]}; store("substitutes", {f"{X} x F({k})": r})
            print(f"{X} x", {w: (round(a, 4), round(b, 4)) for w, (a, b, _) in r.items()}, flush=True)


def shift():
    al, idx = v.M1().amp.al, v.M1().idx; g = al.met[:22, :22] / 432**2; E = lambda n: al.e(al.vec(idx[n]))[:22]
    d, rows, seen = json.loads(OUT.read_text())["five"], [], set()
    for c in d.values():
        for (i, a), (j, b) in itertools.combinations(enumerate(c["products"]), 2):
            if "mu" not in c: continue
            A, B = Counter(a.split()), Counter(b.split()); rest, x, y = (list(q.elements()) for q in (A & B, A - B, B - A))
            if len(x) != 2 or len(y) != 2 or any(TWI[ct.NAME.index(f)] for f in x + y): continue
            (m, e, _), (n, h, _) = c["mu"][i], c["mu"][j]
            for u, w in (y, y[::-1]):
                G = E(x[0]) - E(u); L = [r[j] / r[i] for r in c["R"] if r[i] and r[j]]
                if abs(G + E(x[1]) - E(w)).max() > 1e-9 or abs(G @ g @ G) < 1e-6 or any(abs(G @ g @ E(f)) > 1e-6 for f in rest) or (a, b) in seen: continue
                seen.add((a, b)); rows.append(dict(first=a, second=b, G=[x[0], u], ratio=n / m if m else 0., error=abs(n / m) * math.hypot(e / m, h / n) if m and n else 9., equation=L[0] if L else 0.))
    good = [r for r in rows if r["error"] < .05]; same = sum(r["ratio"] * r["equation"] > 0 for r in good)
    print(len(rows), "pairs,", len(good), "with the ratio known to 5 per cent; largest | |ratio| - 1 |:", round(max(abs(abs(r["ratio"]) - 1) for r in good), 3), "; sign of the equation in", same, "; other sign:")
    for r in good:
        if r["ratio"] * r["equation"] < 0: print("  ", r["first"], "|", r["second"], round(r["ratio"], 3), "+-", round(r["error"], 3), "equation", r["equation"])
    store("shift", {"rows": rows})


# ---------------------------------------------------------------- four twist fields and any number of untwisted ones
TEN = {"r9": ("48.0 80.0 35.1 80.0", "3.0 10.1 60.0 95.0 118.0"), "A": ("48.0 35.1 48.0 80.0", "3.0 60.0 95.0 118.0 101.1 115.1"), "B": ("35.1 56.0 48.0 131.0", "3.0 60.0 118.0 123.0 59.1 115.1")}


def build(pieces, nodd, lim):
    """pieces=[(w,ch dict)] -> per channel (co, K[levels, 2*(1+m)] , E[pieces, nf*2], piece index)"""
    out=[]
    nl,nr=nodd
    for o in ft.ORDERS:
        co,K,E,ix=[],[],[],[]
        for q,(w,ch) in enumerate(pieces):
            bl=ch[o]; m=len(bl["al"])
            if not len(bl["co"]): E.append(np.zeros((2+3+4*m+m*(m-1),2))); continue
            key=bl["key"]; keep=key[:,0]+key[:,1]<=lim+(key[:,0]+key[:,1]).min()
            con=bl["con"].copy(); als=[np.array(a,float) for a in bl["al"]]; turn=np.zeros(2); pr=[]
            con[1]-=0
            for (i,j),(ee,oo) in bl["pair"].items():
                pr+=[ee+oo,ee-oo]; als[i][3]-=2*ee; als[j][3]-=2*ee; con+= [2*ee,-2*ee,2*ee]; turn+=ee
            ph=1j**round(2*(turn[0]-turn[1]))*np.prod([1j**round(a[0][0]-a[0][1]) for a in als])*2.**-bl["o2"]
            a=bl["ex"]-np.array([nl,nr])/8; con=con.copy(); con[1]-=np.array([nl,nr])
            E.append(np.concatenate([a,con,*als,np.array(pr).reshape(-1,2)]))
            co+=list(w*ph*bl["co"][keep]); K+=list(key[keep]); ix+=[q]*int(keep.sum())
        out.append((np.array(co),np.array(K),np.array(E),np.array(ix)))
    return out


def t1(s,q14,q2):            # s=exp(i pi nu)
    s2=s*s; i2=1/s2; a=0; p=s; m=1/s
    # sum (-1)^n q^{n(n+1)} (s^{2n+1}-s^{-2n-1}) * q^{1/4}/i
    qq=1.; step=q2
    for n in range(5):
        a=a+(-1)**n*qq*(p-m); p=p*s2; m=m*i2; qq=qq*step; step=step*q2
    return a*q14/1j
def t4s(s,q,q2):
    s2=s*s; i2=1/s2; o3=1.; o4=1.; p=s2; m=i2; qq=q; step=q*q2
    for n in range(4):
        u=qq*(p+m); o3=o3+u; o4=o4+(-1)**(n+1)*u; p=p*s2; m=m*i2; qq=qq*step; step=step*q2
    return o3,o4
def t2(s,q14,q2):
    s2=s*s; i2=1/s2; a=0; p=s; m=1/s; qq=1.; step=q2
    for _n in range(5):
        a=a+qq*(p+m); p=p*s2; m=m*i2; qq=qq*step; step=step*q2
    return a*q14


class Eng:
    def __init__(self,tag,lim=4.):
        P, nodd, self.n = pickle.loads((WORK / f"{tag}.pkl").read_bytes())
        self.B=[]
        for co,K,E,ix in build(P,nodd,lim):
            U,iv=np.unique(np.round(K,6),axis=0,return_inverse=True); iv=iv.ravel()
            M=np.zeros((len(E),len(U)),complex); np.add.at(M,(ix,iv),co); use=abs(M).max(1)>0
            self.B.append((U,M[use],E[use]))
    def value(self,b,x,ys):
        U,M,E=b; m=len(ys); self.miss=np.zeros(len(x)); lq=modulus(x); q=np.exp(lq); q14=np.exp(lq/4); q2=q*q; one=np.ones_like(x)
        c3,c4=t4s(one,q,q2); c2=t2(one,q14,q2)
        nu=[np.sqrt(y/x)*ft.rf(1-y/x,1-y,np.ones_like(y),9)/(np.pi*c3**2) for y in ys]
        s=[np.exp(1j*np.pi*v) for v in nu]
        L=[np.log(x),np.log(1-x),np.log(c2),np.log(c3),np.log(c4)]
        th4=[]
        for z,y in zip(s,ys,strict=True):
            a,b_=t4s(z,q,q2); th4.append(b_); one_=t1(z,q14,q2); two_=t2(z,q14,q2)
            self.miss=np.maximum(self.miss,abs(c2**2/c3**2*one_**2/b_**2/y-1)); L+=[np.log(one_),np.log(two_),np.log(a),np.log(b_)]
        for i,j in itertools.combinations(range(m),2):
            a,b_=t1(s[i]/s[j],q14,q2),t1(s[i]*s[j],q14,q2); pr=(ys[i]-ys[j])*(th4[i]*th4[j])**2*(c3/(c4*c2))**2     # exact product: the smaller factor is taken from it
            sm=abs(a)<abs(b_); a,b_=np.where(sm,pr/b_,a),np.where(sm,b_,pr/a); L+=[np.log(a),np.log(b_)]
        L=np.array(L); T=np.array([lq,*(2j*np.pi*v for v in nu)])
        re=lambda E_,X:(E_[...,0]+E_[...,1])@X.real+1j*((E_[...,0]-E_[...,1])@X.imag)
        A=np.exp(re(E,L)); W=np.exp(re(np.stack([U[:,0::2],U[:,1::2]],-1),T))
        return np.einsum("pn,pn->n",A,M@W)
    def corr(self,x,ys):
        out=np.zeros(len(x),complex); best=np.argmin([abs(x),abs(1-x),1/abs(x)],0)
        for k in range(3):
            s=np.flatnonzero(best==k)
            if not len(s): continue
            u,v,jac=x[s],[y[s] for y in ys],1.
            if k==1: u,v=1-u,[1-y for y in v]
            if k==2: jac=abs(u)**-4*math.prod(abs(y)**-4 for y in v); u,v=1/u,[1/y for y in v]
            f=self.value(self.B[k],u,v)*jac; out[s]=np.where(self.miss<1e-3,f,np.nan)
        return out

def table(tag, nth=0):
    m = v.M1(); amp = m.amp; T = [q for q in dict.fromkeys([tuple(TEN[tag][0].split()), *sorted(set(itertools.permutations(TEN[tag][0].split())))])]
    ts, n = ft.terms(ft.form_of(amp), [m.idx[x] for x in T[int(nth)]], [m.idx[x] for x in TEN[tag][1].split()]), len(TEN[tag][1].split())
    if ts is None: print(T[int(nth)], "needs an excited twist field"); return
    P = [(w, {o: f.channel(o) for o in ft.ORDERS}) for w, f in ft.merged(ts, n)]
    (WORK / f"{tag}{nth or ''}.pkl").write_bytes(pickle.dumps((P, amp.al.nodd, n))); e = Eng(f"{tag}{nth or ''}"); r = np.random.default_rng(3); worst = 9., ()
    for k in range(1, 5):                         # k points together: at 0, at 1, at infinity, or at a free place
        for s in itertools.combinations(range(n + 1), k):
            for c in (0, 1, "oo", .31 + .43j)[:3 + (k > 1)]:
                b = np.exp(r.normal(size=(n + 1, 3)) * .4 + 2j * np.pi * r.random((n + 1, 3))); f = []
                for eps in (1e-3, 1e-4):
                    z = b.copy()
                    for i in s: z[i] = 1 / (eps * b[i]) if c == "oo" else c + eps * b[i]
                    f.append(np.nanmax(abs(e.corr(z[0], list(z[1:])))))
                p, d = np.log10(f[0] / f[1]), 2 * (k - (c == .31 + .43j)); q = p - d if c == "oo" else p + d
                if q < worst[0]: worst = q, ([("x", *TEN[tag][1].split())[i] for i in s], str(c))
    print(tag, T[int(nth)], "pieces", len(P), "worst margin (positive = converges)", round(float(worst[0]), 2), worst[1])


class Ada:
    """sequential sampler, mean over K orders of the points; point i picks an earlier centre j (0, 1 or a point) and one of three radial laws with probability W[i,j,a].
    Every other order keeps W flat (so no place is ever starved); each of the rest learns its own W from |f|/density"""
    def __init__(self, n, rng, K=32):
        self.n, self.rng, self.K = n, rng, K; self.G = [mc.Sampler(n, (0, 1), False, rng, near=a, far=4 - a) for a in NE]
        self.P = [rng.permutation(n) for _ in range(K)]; self.W = [np.ones((n, n + 2, 3)) for _ in range(K)]
        for w in self.W: w[range(n), range(n)] = 0

    def centres(self, p):
        return [(i, [self.n, self.n + 1, *p[:j]]) for j, i in enumerate(p)]

    def draw(self, m):
        z = np.empty((self.n, m), complex)
        for k, p in enumerate(self.P):
            s = np.arange(k * m // self.K, (k + 1) * m // self.K); c = len(s)
            for i, av in self.centres(p):
                w = self.W[k][i, av].ravel(); ch = self.rng.choice(len(w), size=c, p=w / w.sum()); ce, a = np.array(av)[ch // 3], ch % 3
                pos = np.vstack([z[:, s], np.zeros(c), np.ones(c)])[ce, np.arange(c)]; r = np.empty(c)
                for q, g in enumerate(self.G):
                    b = np.flatnonzero(a == q); t = self.rng.beta(g.c, 1 - g.c, size=len(b)); r[b] = (t / (1 - t))**(1 / g.k)
                z[i, s] = pos + r * np.exp(2j * np.pi * self.rng.random(c))
        return z, *self.dens(z)

    def dens(self, z):
        n, m = self.n, z.shape[1]; C = np.vstack([z, np.zeros(m), np.ones(m)]); D = np.maximum(abs(z[:, None] - C[None]), 1e-300); D[range(n), range(n)] = 1.
        g = np.stack([G.g(D) for G in self.G], 2); self.wg = [w[..., None] * g for w in self.W]; d, self.per = 0, []       # i, centre, law, sample
        for k, p in enumerate(self.P):
            t, den = np.ones(m), []
            for i, av in self.centres(p):
                x = self.wg[k][i, av].sum((0, 1)); den.append(x); t = t * x / self.W[k][i, av].sum()
            self.per.append((t / self.K, den)); d = d + t / self.K
        near = np.min([D[i, j] / np.maximum(abs(z[i]), abs(z[j])) for i in range(n) for j in range(i)], 0)
        return d, (near > 1e-7) & (abs(z).max(0) < 1e9) & (abs(z).min(0) > 1e-9) & (D[:, n + 1].min(0) > 1e-9)

    def learn(self, val, d):
        """val = |f| / d; one step of expectation and maximisation, on the learning half"""
        for k in range(1, self.K, 2):
            (t, den), W = self.per[k], self.W[k]; N, q = np.zeros_like(W), np.nan_to_num(val * t / d, nan=0, posinf=0)
            for (i, av), x in zip(self.centres(self.P[k]), den, strict=True):
                N[i, av] = np.nan_to_num(self.wg[k][i, av] * (q / x), nan=0, posinf=0).sum(-1); a = N[i, av]
                if a.sum() > 0: W[i, av] = a / a.sum() + .2 / a.size


def other(e,z,d,f):
    '''the largest samples again in the two other channels: number that no other channel confirms within 30 per cent'''
    q=np.argsort(-abs(f))[:6]; Z=z[:,q]; best=np.argmin([abs(Z[0]),abs(1-Z[0]),1/abs(Z[0])],0); good=np.zeros(len(q),bool)
    for k in range(3):
        u,v,j=Z[0],list(Z[1:]),1.
        if k==1: u,v=1-u,[1-y for y in v]
        if k==2: j=abs(u)**-4*math.prod(abs(y)**-4 for y in v); u,v=1/u,[1/y for y in v]
        h=(e.value(e.B[k],u,v)*j).real/d[q]; good|=(k!=best)&(abs(h/f[q]-1)<.3)
    return q[~good]

def ten(tag, secs, seed, size=4800):
    e = Eng(tag); s = Ada(e.n + 1, np.random.default_rng(int(seed))); w, bad, big = [], 0, 0.
    for _ in range(6):
        z, d, ok = s.draw(12000); f = np.concatenate([e.corr(z[0, a:a + 4000], list(z[1:, a:a + 4000])) for a in (0, 4000, 8000)]).real / d
        a = np.where(np.isfinite(f) & ok, abs(f), 0); s.learn(np.minimum(a, a.mean() * 200), d)
    t = time.process_time()
    while time.process_time() - t < float(secs):
        z, d, ok = s.draw(size); f = e.corr(z[0], list(z[1:])).real / d; f = np.where(np.isfinite(f) & ok, f, 0); b = other(e, z, d, f); bad += len(b); big += abs(f[b]).sum(); w.append(f)
    f = np.concatenate(w); share = big / abs(f).sum(); f = f / (2 * np.pi * LAM)**(e.n + 1); r = float(f.mean()), float(f.std() / len(f)**.5), len(f)
    print(tag, "seed", seed, "samples", r[2], f"{r[0]:.4f} +- {r[1]:.4f}", "largest samples not confirmed in a second channel", bad, "share", round(float(share), 4), flush=True)
    store("ten", {f"{tag} seed {seed}": r})


def summary():
    d = json.loads(OUT.read_text()); c = [x for x in d["five"].values() if "sigma" in x]
    print("five fields:", len(d["five"]), "classes, computed", len(c), "in the ideal", sum(x["outside"] < .01 for x in c), "outside", sum(x["outside"] >= .01 for x in c), "least sigma of those", round(min(x["sigma"] for x in c if x["outside"] >= .01)))
    f, q = {"r9": 2, "A": 2, "B": 1}, 1.98702 / v.GST / LAM; m = {}
    for t in f:
        r = [x[:2] for k, x in d["ten"].items() if k.split()[0] in (t, t + "1", t + "18")]        # TAG1, TAG18: other arrangements
        if r:                                     # long tails: the error of one run may be short, so the median of the runs goes along with both averages
            a, e, chi = v.mean(r); u = np.array(r)[:, 0] / f[t]; rng = np.random.default_rng(0); h = np.std([np.median(rng.choice(u, len(u))) for _ in range(4000)]); m[t] = a / f[t], e / f[t]
            print(t, "runs", len(r), f"weighted {a / f[t]:.4f} +- {e / f[t]:.4f} chi2 {chi:.1f} | plain {u.mean():.4f} +- {u.std() / (len(u) - 1)**.5:.4f} | median {np.median(u):.4f} +- {h:.4f}")
    print(f"A asked by the equation of 79.0: {q:.4f} x r9 = {q * m['r9'][0]:.4f} +- {q * m['r9'][1]:.4f};  B asked by the equation of 94.1: 0"); store("ten", {"coefficients": m})


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
