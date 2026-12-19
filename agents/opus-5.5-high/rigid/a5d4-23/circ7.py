# ruff: noqa  (scratch)
"""The 68 circuits of circ2 with no rule-passing source up to degree 40. Their live towers (and I^t)
pass the congruences but fail the D4 picture-changing inequality. Asymptotic test: along a tower
the numbers of PCOs in planes 1 and 3 grow by (d1, d3) per step of I and the needed right momentum
by v = (0,0,0, need_D4(I)). If v is outside d1*conv(P1) + d3*conv(P3) (P_i: PCO momenta of plane
i), a functional f separates it, and f(need_t) - max_reachable f = a + g t with g > 0 exactly: every
member with a + g t > 0 fails. The finitely many others are checked one by one with the exact rule.
Result per circuit: 'dead at all orders' (all towers and I) or the first passing member."""
import numpy as np
from scipy.optimize import linprog
from a5 import *
from k1 import K1, congruence, full
from strings4d.niemeier_a5d4_cubic import RIGHT_PHASE_SIXTHS, _right_shell
from strings4d.z6ii_chirality import TWIST_V
roots = _right_shell((0,) * 7, 72)
P = {i: [r for r in roots if (sp.Rational(sum(x * y for x, y in zip(r, RIGHT_PHASE_SIXTHS)), 36) - TWIST_V[i + 1]).is_integer] for i in (0, 2)}
print('PCO momenta: plane 1', len(P[0]), 'plane 3', len(P[2]))
out = pickle.load(open(VPKL / 'circ2B_A54D4_23.pkl', 'rb'))
def lowest(o):
    cand = list(o[4]) + ([o[2][1]] if o[2][0] == 'pass' else [])
    return min(cand) if cand else None
und = [o for o in out if lowest(o) is None]
cm = load(); vs, _ = all_vertices(cm); c = cm.singlets(E23, Y23)

def separate(v, d1, d3):
    """f (Fractions) with f.v > d1 max_P1 f + d3 max_P3 f, or None if v is in the zonotope."""
    nv = 7
    # variables f (7), u1, u3 ; maximize f.v - d1 u1 - d3 u3
    cobj = -np.r_[np.array(v, float), -d1, -d3]
    A, b = [], []
    for p in P[0]: A.append(list(p) + [-1, 0]); b.append(0)
    for p in P[2]: A.append(list(p) + [0, -1]); b.append(0)
    lp = linprog(cobj, A_ub=A, b_ub=b, bounds=[(-1, 1)] * nv + [(None, None)] * 2, method='highs')
    if lp.status != 0 or -lp.fun < 1e-7: return None
    f = [Fr(x).limit_denominator(1000) for x in lp.x[:nv]]
    m1 = max(sum(a * b for a, b in zip(f, p)) for p in P[0]); m3 = max(sum(a * b for a, b in zip(f, p)) for p in P[2])
    g = sum(a * b for a, b in zip(f, v)) - d1 * m1 - d3 * m3
    return (f, m1, m3) if g > 0 else None

def separate2(v, d1, d3, w, e1, e3):
    """f with g = f.v - d1 M1 - d3 M3 >= 0 and a = f.w - e1 M1 - e3 M3 > 0 (M_i = max_Pi f):
    then a + g t > 0 for every t >= 0 (exact recheck); None if not found."""
    nv = 7
    cobj = -np.r_[np.array(w, float), -e1, -e3]
    A, b = [], []
    for p in P[0]: A.append(list(p) + [-1, 0]); b.append(0)
    for p in P[2]: A.append(list(p) + [0, -1]); b.append(0)
    A.append(list(-np.array(v, float)) + [d1, d3]); b.append(0)
    lp = linprog(cobj, A_ub=A, b_ub=b, bounds=[(-1, 1)] * nv + [(None, None)] * 2, method='highs')
    if lp.status != 0 or -lp.fun < 1e-7: return None
    f = [Fr(x).limit_denominator(1000) for x in lp.x[:nv]]
    m1 = max(sum(a * b for a, b in zip(f, p)) for p in P[0]); m3 = max(sum(a * b for a, b in zip(f, p)) for p in P[2])
    g = sum(a * b for a, b in zip(f, v)) - d1 * m1 - d3 * m3
    a = sum(a_ * b for a_, b in zip(f, w)) - e1 * m1 - e3 * m3
    return (f, m1, m3) if g >= 0 and a > 0 else None

def tower_status(k, fields, n1, n0, alive, minv):
    d0, tw0, h0, need0 = k.member(fields, n1)
    d1_, tw1, h1, need1 = k.member(fields, [a + b for a, b in zip(n1, n0)])
    dh = [b - a for a, b in zip(h0, h1)]; dn = [b - a for a, b in zip(need0, need1)]
    v = (0, 0, 0) + tuple(dn[3:])
    sep = separate(v, dh[0], dh[2])
    if sep is None:
        # boundary case: try a functional with g >= 0 and positive offset for every alive start
        starts = [t for t in range(6) if t % 6 in alive]
        okall = True
        for t0 in starts:
            d, tw, h, need = k.member(fields, [a + t0 * b for a, b in zip(n1, n0)])
            w = (0, 0, 0) + tuple(need[3:])
            if all(x >= 1 for x in h) is False and False: pass
            # members t0 + 6j: step is 6 I's
            v6 = tuple(6 * x for x in v)
            if separate2(v6, 6 * dh[0], 6 * dh[2], w, h[0] - 1, h[2] - 1) is None:
                okall = False; break
        return ('dead', 'boundary') if okall else ('inside', None)
    f, m1, m3 = sep
    # member t: fails if f.need_t > (h1_t - 1) m1 + (h3_t - 1) m3
    def margin(t):
        h = [a + t * b for a, b in zip(h0, dh)]; nd = (0, 0, 0) + tuple(a + t * b for a, b in zip(need0[3:], dn[3:]))
        return sum(a * b for a, b in zip(f, nd)) - (h[0] - 1) * m1 - (h[2] - 1) * m3
    g = margin(1) - margin(0)
    assert g > 0
    tstar = max(0, int(-margin(0) / g) + 1)
    for t in range(tstar + 1):
        if t % 6 not in alive: continue
        n = [a + t * b for a, b in zip(n1, n0)]
        if sum(n) < minv: continue
        d, tw, h, need = k.member(fields, n)
        if congruence(tw, h, need) is None and full(h, need) == 'pass':
            return ('pass', d)
    return ('dead', tstar)

res = Counter()
for o in und:
    idx, n0 = o[0], o[1]
    S = [c[i] for i in idx]
    k = K1(cm, vs, S, n0)
    stats = []
    items = [([], list(n0), 1)] + [([q], k.tower(q), 2) for q in sorted(cm.fset - set(S))]
    for fields, n1, minv in items:
        if n1 is None: continue
        r = k.classify(fields, n1, dmax=0, min_vevs=minv)   # residues only
        if r[0] == 'dead': continue
        stats.append(tower_status(k, fields, n1, n0, r[1], minv))
    verdict = 'clean' if all(s[0] == 'dead' for s in stats) else ('pass' if any(s[0] == 'pass' for s in stats) else 'inside')
    res[verdict] += 1
    print(idx, n0, verdict, Counter(s[0] for s in stats), [s[1] for s in stats if s[0] == 'pass'], [s[1] for s in stats if s[0] == 'dead'][:3], flush=True)
print('verdicts', res)
