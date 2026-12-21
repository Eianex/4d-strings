# ruff: noqa  (scratch)
"""Exhaustive kernel-1 search for A5^4D4 #23 (see circ.py): all positive 7-circuits of the 45 Y = 0
singlets (float enumeration of 6-subsets, exact re-check), conflict filter, then exact all-order
source classification with fast precomputed coordinates.
Stage A: lowest rule-passing degree up to DLOW (cheap). Stage B: circuits with no passing source
up to DLOW get the full k1.K1 classification (congruence classes mod 6 + members up to DMAX)."""
import numpy as np
from math import ceil, gcd, lcm
from a5 import *
from k1 import K1, congruence, full
DLOW = int(sys.argv[1]) if len(sys.argv) > 1 else 6
DMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 40
t0 = time.time()
cm = load(); M = cm.M
c = cm.singlets(E23, Y23); n = len(c)
A = sp.Matrix([[x for x in q] for q in c])
piv = A.rref()[1]
X = np.array([[float(q[j]) for j in piv] for q in c])
cache = VPKL / 'circuits_A54D4_23.pkl'
if cache.exists():
    circ = pickle.load(open(cache, 'rb'))
else:
    combs = np.array(list(itertools.combinations(range(n), 6)), dtype=np.int16)
    found = set()
    for lo in range(0, len(combs), 100000):
        cb = combs[lo:lo + 100000]
        B = X[cb]
        ok = np.abs(np.linalg.det(B)) > 1e-6
        cb, B = cb[ok], B[ok]
        coef = np.einsum('mij,kj->mki', np.linalg.inv(np.transpose(B, (0, 2, 1))), X)
        for m, k in zip(*np.nonzero(np.all(coef < -1e-9, axis=2))):
            found.add(tuple(sorted(list(cb[m]) + [int(k)])))
    circ = sorted(found)
    pickle.dump(circ, open(cache, 'wb'))
print('positive circuits (float)', len(circ), f'{time.time()-t0:.0f}s', flush=True)
# conflicts between candidates
conf = {(a, b) for a, b in itertools.combinations(range(n), 2) if not cm.conflict_free([c[a], c[b]])}
circ = [tuple(int(x) for x in s) for s in circ if not any((a, b) in conf for a, b in itertools.combinations(s, 2))]
print('conflict-free', len(circ), f'{time.time()-t0:.0f}s', flush=True)
# exact coordinates: basis = 6 independent candidates
base = list(sp.Matrix([[x for x in q] for q in c]).T.rref()[1])[:6]
Bm = sp.Matrix([[sp.Rational(c[i][j].numerator, c[i][j].denominator) for j in piv] for i in base]).T   # columns = basis vectors (pivot coords)
Binv = Bm.inv()
Bfull = sp.Matrix([[sp.Rational(c[i][j].numerator, c[i][j].denominator) for i in base] for j in range(22)])
def coords(q):
    qq = [sp.Rational(x.numerator, x.denominator) for x in q]
    a = Binv * sp.Matrix([qq[j] for j in piv])
    if list(Bfull * a) != qq: return None
    return [Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in a]
cc = [coords(q) for q in c]
vs, _ = all_vertices(cm)
fields = sorted(cm.fset)
fco = {}
for q in fields:
    a = coords(tuple(-x for x in q))
    if a is not None: fco[q] = a
print('non-vev fields in the span W:', len(fco), f'{time.time()-t0:.0f}s', flush=True)
VH = {q: vs[q][0].scalar_h for q in cm.fset}; VR = {q: vs[q][0].right for q in cm.fset}
def solve6(cols, rhs):
    """exact solve of a 6x6 system (list of 6 column vectors) by Fractions."""
    m = [[cols[j][i] for j in range(6)] + [rhs[i]] for i in range(6)]
    for i in range(6):
        p = next(r for r in range(i, 6) if m[r][i] != 0)
        m[i], m[p] = m[p], m[i]
        iv = 1 / m[i][i]
        m[i] = [x * iv for x in m[i]]
        for r in range(6):
            if r != i and m[r][i] != 0:
                f = m[r][i]; m[r] = [x - f * y for x, y in zip(m[r], m[i])]
    return [m[i][6] for i in range(6)]
def kernel_vec(sc):
    sol = solve6(sc[1:], [-x for x in sc[0]])   # n0 with first entry 1
    v = [Fr(1)] + sol
    L = lcm(*[x.denominator for x in v]); w = [int(x * L) for x in v]
    g = 0
    for x in w: g = gcd(g, x)
    w = [x // g for x in w]
    return w if w[0] > 0 else [-x for x in w]
def tower(sc, n0, a):
    part = [Fr(0)] + solve6(sc[1:], a)
    j = min(range(7), key=lambda i: n0[i])
    for m in range(n0[j]):
        t = (m - part[j]) / n0[j]
        if all((p + t * b).denominator == 1 for p, b in zip(part, n0)):
            tmin = max(-p / b for p, b in zip(part, n0))
            tt = t + ceil(tmin - t)
            return [int(p + tt * b) for p, b in zip(part, n0)]
    return None
def stageA(idx):
    S = [c[i] for i in idx]; sc = [cc[i] for i in idx]
    n0 = kernel_vec(sc)
    assert min(n0) > 0
    best = None
    # vev-only I^t
    Sset = set(S)
    for q, a in [(None, None)] + list(fco.items()):
        if q in Sset: continue
        if q is None:
            n1 = list(n0)
        else:
            n1 = tower(sc, n0, a)
            if n1 is None: continue
        tt = 0
        while True:
            nn = [x + tt * y for x, y in zip(n1, n0)]
            fs = ([q] if q else []) + [s for s, k in zip(S, nn) for _ in range(k)]
            d = len(fs)
            if d > DLOW or (best is not None and d >= best): break
            if sum(nn) >= (1 if q is None else 2):
                tw = sum(cm.twist[f] for f in fs)
                h = tuple(map(sum, zip(*(VH[f] for f in fs))))
                need = tuple(-sum(r) for r in zip(*(VR[f] for f in fs)))
                if congruence(tw, h, need) is None and (d != 3 or tuple(map(sum, zip(*(cm.hmom[f] for f in fs)))) == (1, 1, 1)) and full(h, need) == 'pass':
                    best = d; break
            tt += 1
    return best, n0
res = []
for i, idx in enumerate(circ):
    b, n0 = stageA(idx)
    res.append((idx, b, n0))
    if i % 2000 == 0: print(i, f'{time.time()-t0:.0f}s', Counter(r[1] for r in res), flush=True)
print('stage A: lowest rule-passing degree (None = none up to', DLOW, '):', Counter(r[1] for r in res), f'{time.time()-t0:.0f}s', flush=True)
pickle.dump(res, open(VPKL / 'circ2_A54D4_23.pkl', 'wb'))
surv = [r for r in res if r[1] is None]
print('stage B on', len(surv), 'circuits', flush=True)
out = []
for idx, _, n0 in surv:
    S = [c[i] for i in idx]
    k = K1(cm, vs, S, n0)
    gi = k.classify([], list(n0), dmax=DMAX, min_vevs=1)
    rows = [k.classify([q], k.tower(q), dmax=DMAX) for q in fco if q not in set(S) and k.tower(q) is not None]
    ccn = Counter(r[0] for r in rows)
    low = sorted(r[1] for r in rows if r[0] == 'pass')
    out.append((idx, n0, gi, dict(ccn), low[:6]))
    print('  ', idx, n0, gi, dict(ccn), low[:6], flush=True)
pickle.dump(out, open(VPKL / 'circ2B_A54D4_23.pkl', 'wb'))
clean = [o for o in out if o[2][0] == 'dead' and set(o[3]) <= {'dead'}]
print('clean (no rule-passing source at any order, all towers dead by congruence):', len(clean))
semiclean = [o for o in out if o[2][0] != 'pass' and 'pass' not in o[3]]
print('no passing source up to degree', DMAX, ':', len(semiclean))
print('done', f'{time.time()-t0:.0f}s')
