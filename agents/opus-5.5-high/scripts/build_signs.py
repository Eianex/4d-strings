#!/usr/bin/env python3
# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
"""build-m72vac, part C: whole-number programme with the signs of F = 0 for one place of build-nine31 (report build-m72vac.md)

Needs WORK/place.pkl (build_onesize.py strict) and WORK/W27.pkl (build_m72vac.py exact place.pkl).
Unknowns: which neutral fields are on (as many as possible), and X >= 0 with D = 0 (anomalous charge included).  Every failure becomes a rule and the programme is solved again:
   rank   : a U(1) besides the three that no set can break is left whole -> one field outside the span must be on
   mass   : a kind of loose pair lacks masses with K fields or fewer (Hall) -> one of the products that would mend it must be on
   signs  : the exact equations F = 0 to four fields force a product of values that are on to be zero -> that set is forbidden unless a further product enters
   wait   : products with W fields or fewer that give mass to the coloured pairs without hypercharge (c) or to the weak ones of 6Y = 1 (w) are forbidden
bottom   : one product Q d H_d with B fields or fewer for the doublet of the top
solve K Wc Ww B SECS [nosigns] TAG MISS ; waits : largest sets with waits, and what is lacking ; bottom TAG : tops and bottoms of a set found
"""
import collections
import math
import pathlib
import sys
import time

import numpy as np

sys.path[:0] = [str(pathlib.Path(__file__).resolve().parent)]
from build_m72vac import Products, get, keep  # noqa: E402
from build_onesize import INV, kinds, slope  # noqa: E402
from scipy.optimize import Bounds, LinearConstraint, milp  # noqa: E402
from scipy.sparse import coo_matrix, csr_matrix  # noqa: E402
from scipy.sparse.csgraph import maximum_bipartite_matching as match  # noqa: E402

C = collections.Counter
q = get("place.pkl"); X, G, N, y, c, w = (q[k] for k in ("X", "G", "N", "y", "c", "w")); N = [int(i) for i in N]
PR = Products(dict(Q=np.round(X * 72).astype(np.int32), K=q["lab"][0], h=q["lab"][1], mods=(6, 3)), N, most=4)
at = lambda z, s, v: [int(i) for i in np.flatnonzero((c == z).all(1) & (w == s) & (abs(y - v) < .02))]
EQ = collections.defaultdict(dict)
for f_, v_ in get("W27.pkl").items():
    for f0 in set(f_): r_ = list(f_); r_.remove(f0); EQ[f0][tuple(r_)] = v_ * f_.count(f0)


def pairs():
    """{kind: (I, J, {(a, b): products to four fields})} of the pairs that the U(1) left whole allow"""
    out = {}
    for k, (I, J) in kinds(c, w, y).items():
        p = {(a, b): PR.of(int(i), int(j)) for a, i in enumerate(I) for b, j in enumerate(J) if abs(G[:, i] + G[:, j]).max() < 1e-5}
        if p: out[k] = I, J, p
    return out


def ladder(pk, on, most=4):
    """number of pairs of a kind with a mass of up to 1, 2, 3, 4 fields when ON are on; and what never gets one with four"""
    I, J, p = pk; on = set(on); n = np.full((len(I), len(J)), 99)
    for ab, rs in p.items():
        for r in rs:
            if on.issuperset(r): n[ab] = len(r); break
    allowed = np.zeros(n.shape, bool)
    for ab in p: allowed[ab] = True
    m = [int((match(csr_matrix(n <= k), "column") >= 0).sum()) for k in range(1, most + 1)]
    return m, int((match(csr_matrix(allowed), "column") >= 0).sum()), n


def forced(on, most=4):
    """groups of equations F = 0 that no nonzero values solve (build_m1p76.forced): [(equations, fields)]"""
    on, E = set(on), []
    for f, ps in EQ.items():
        ps = {r: v for r, v in ps.items() if on.issuperset(r) and len(r) < most}
        if not ps: continue
        com = list(next(iter(ps)))
        for r in ps:
            left = list(r); com = [k for k in com if k in left and not left.remove(k)]
        row = {}
        for r, v in ps.items():
            t = list(r); [t.remove(k) for k in com]; row[tuple(t)] = v
        E.append((f, row, set().union(*map(set, ps))))

    def dead(E):
        m = sorted({r for _, row, _ in E for r in row})
        if not m: return False
        A = np.array([[row.get(r, 0.) for r in m] for _, row, _ in E]); _, sv, vt = np.linalg.svd(A); null = vt[int((sv > 1e-9 * sv[0]).sum()):]
        return not len(null) or bool((abs(null).max(0) < 1e-9).any())
    out = []
    while dead(E):
        g = list(E)
        for e in E:
            h = [z for z in g if z is not e]
            if h and dead(h): g = h
        out.append(([z[0] for z in g], set().union(*(z[2] for z in g)))); E = [e for e in E if e is not g[0]]
        if not E: break
    return out


def solve(K="3", Wc="1", Ww="1", B="2", secs="50", sign="signs", tag="0", miss="0"):
    """miss: loose pairs that may stay without a mass of up to K fields (of those that have one with everything on)"""
    K, Wc, Ww, B, t0 = int(K), int(Wc), int(Ww), int(B), time.time(); pk = pairs(); n = len(N); pos = {k: i for i, k in enumerate(N)}
    rows, lo, hi, prod = [], [], [], {}
    basis = np.linalg.svd(X[N])[2][:np.linalg.matrix_rank(X[N], tol=1e-6)]; Pn = X[N] @ basis.T; full = len(basis)
    assert abs(q["t"] - (q["t"] @ basis.T) @ basis).max() < 1e-6
    for j in range(full): rows.append({n + i: Pn[i, j] for i in range(n)}); v = -float(q["t"] @ basis[j]) / 12; lo.append(v); hi.append(v)
    for i in range(n): rows += [{n + i: 1., i: -40.}, {n + i: 1., i: -.02}]; lo += [-np.inf, 0.]; hi += [0., np.inf]

    def y_(r):
        r = tuple(sorted(set(r)))
        if len(r) == 1: return pos[r[0]]
        if r not in prod:
            prod[r] = 2 * n + len(prod)
            for k in r: rows.append({prod[r]: 1., pos[k]: -1.}); lo.append(-np.inf); hi.append(0.)
        return prod[r]

    def off(rs):
        z = {frozenset(r) for r in rs}
        for r in z:
            if not any(s < r for s in z): rows.append({pos[k]: 1. for k in r}); lo.append(-np.inf); hi.append(len(r) - 1.)
    if Wc: off([r for rs in pk["3", 0.][2].values() for r in rs if len(r) <= Wc])
    if Ww: off([r for rs in pk["2", 1.][2].values() for r in rs if len(r) <= Ww])
    if B:
        Q1 = at((1, 0), 1, 1)[0]; ps = [r for d in at((-1, 0), 0, 2) for h in at((0, 0), -1, -3) for r in PR.of(Q1, d, h) if len(r) <= B]
        rows.append(C([y_(r) for r in {tuple(sorted(set(r))) for r in ps}])); lo.append(1.); hi.append(np.inf)
    need = {k: ladder(v, N)[0] for k, v in pk.items() if k[0] == "1"}; less = lambda k: need[k][K - 1] - (int(miss) if k[1] == 2. else 0); st, k_ = C(), 0
    print("K", K, "Wc", Wc, "Ww", Ww, "B", B, sign, "| loose pairs with a mass of up to 1, 2, 3, 4 fields, everything on:", {f"{a}/6": v for (_, a), v in need.items()}, "asked", {f"{a}/6": v[K - 1] for (_, a), v in need.items()}, flush=True)
    while time.time() - t0 < float(secs):
        m = 2 * n + len(prod); I, J, V = zip(*[(i, j, v) for i, r in enumerate(rows) for j, v in r.items()], strict=True)
        integ = np.r_[np.ones(n), np.zeros(m - n)]; ub = np.r_[np.ones(n), np.full(n, 40.), np.ones(m - 2 * n)]
        s = milp(np.r_[-np.ones(n), np.zeros(m - n)], constraints=LinearConstraint(coo_matrix((V, (I, J)), (len(rows), m)).tocsr(), lo, hi), integrality=integ, bounds=Bounds(np.zeros(m), ub), options=dict(time_limit=max(3., float(secs) - time.time() + t0), mip_rel_gap=.02)); k_ += 1
        if s.x is None: print("   ", "IMPOSSIBLE" if s.status == 2 else "clock inside", "| rounds", k_, "rules", dict(st), round(time.time() - t0), "s"); return None
        on = [N[i] for i in range(n) if s.x[i] > .5]; bad = 0; z = np.linalg.svd(X[on])[2][:np.linalg.matrix_rank(X[on], tol=1e-6)]
        if len(z) < full:
            out = [i for i in range(n) if abs(X[N[i]] - (X[N[i]] @ z.T) @ z).max() > 1e-5]; rows.append({i: 1. for i in out}); lo.append(1.); hi.append(np.inf); st["rank"] += 1; bad = 1
        for k in need:
            got, _, t = ladder(pk[k], on)
            if got[K - 1] >= less(k): continue
            # Hall: rows reached from the unmatched ones by alternating paths see too few columns
            M = t <= K; mt = match(csr_matrix(M), "column"); inv = {int(b): a for a, b in enumerate(mt) if b >= 0}; R = {a for a in range(len(mt)) if mt[a] < 0}; S = set(); todo = list(R)
            while todo:
                a = todo.pop()
                for b in np.flatnonzero(M[a]):
                    if int(b) not in S: S.add(int(b)); a2 = inv[int(b)]; R.add(a2); todo.append(a2)
            ps = {tuple(sorted(set(r))) for (a, b), rs in pk[k][2].items() if a in R and b not in S for r in rs if len(r) <= K}
            rows.append(C([y_(r) for r in ps])); lo.append(1.); hi.append(np.inf); st["mass"] += 1; bad = 1
        if sign == "signs" and not bad:
            for fs, u in forced(on):
                more = {tuple(sorted(set(r))) for f in fs for r in EQ[f] if not set(r) <= set(on) and set(r) <= set(N)}
                a = {pos[k]: 1. for k in u}
                for r in more: v = y_(r); a[v] = a.get(v, 0.) - float(len(u))
                rows.append(a); lo.append(-np.inf); hi.append(len(u) - 1.); st["signs"] += 1; bad = 1
        if not bad:
            print("    SET", len(on), "on:", on, "| rounds", k_, "rules", dict(st), round(time.time() - t0), "s", flush=True); keep(f"set.{tag}.pkl", on); score(on, pk); return on
    print("    clock | rounds", k_, "rules", dict(st))


def score(on, pk=None, D=3, Hp=2, loose=None):
    """every pair at M x^n with its least n when ON are on (five for what waits longer), the forbidden ones (D triplet pairs, Hp Higgs pairs besides the light one) at m, hidden pairs with n = 1, 1, 3, 4, 4 as with everything on: least miss by x.  LOOSE = what if: that share of the loose pairs, all with one field"""
    import build_pureworld as B
    pk = pk or pairs(); tab = {}
    for k, v in pk.items():
        m, al, _ = ladder(v, on); m = [0, *m]; f = .5 if k == ("2", 0.) else 1.; tab[k] = {i: (m[i] - m[i - 1]) * f for i in range(1, 5) if m[i] > m[i - 1]} | ({5: (al - m[4]) * f} if al > m[4] else {})
    if loose is not None: tab |= {k: {1: loose * sum(v.values())} for k, v in tab.items() if k[0] == "1"}
    print("      pairs {fields: number}", {f"{a}({b:g}/6)": v for (a, b), v in tab.items()}); B.SIZE_OF_FORCE[0] = 5; wt = 1 / np.array([5 / 3, 1, 1]); res = {}
    for x in (.03, .05, .07, .1, .13, .16, .2, .25, .3):
        L, best = -math.log(x), (99,)
        for yy in np.arange(9, 27, .05):
            for f in (.2, 1., 5.):
                m = B.brake(yy, f) * x**(13 / 5); T = math.log(B.string(yy) / m)
                if m < 1e3: continue
                v = (INV(m) + B.BS * T / B.PI2 - sum(slope(s) * u * min(T, k * L) for s, z in tab.items() for k, u in z.items()) / B.PI2 - (D * slope(("3", 2.)) + Hp * slope(("2", 3.))) * T / B.PI2) * wt - yy
                best = min(best, (float(abs(v).max()), float(yy), f"{m:.0e}", f, np.round(v, 2).tolist()))
        res[x] = best
    print("      least miss by x:", {x: (round(b[0], 2), b[2], b[4]) for x, b in res.items()}, flush=True)


def waits():
    """largest sets with D = 0 in which the coloured pairs without hypercharge wait for more than Wc fields and the weak ones for more than Ww; exact clashes of F = 0; strict count, and the same with one Higgs pair more or one triplet pair less at m"""
    from scipy.optimize import linprog
    pk = pairs()

    def flat(on):
        on = np.array(on); n = len(on); r = linprog(np.r_[np.zeros(n), -np.ones(n)], A_ub=np.hstack([-np.eye(n), np.eye(n)]), b_ub=np.zeros(n), A_eq=np.hstack([X[on].T, np.zeros((X.shape[1], n))]), b_eq=-q["t"] / 12, bounds=[(0, None)] * n + [(0, 1)] * n, method="highs")
        return [int(i) for i in on[r.x[n:] > 1e-6]] if r.status == 0 else None
    for ks in ((0, 0), (1, 0), (0, 1), (1, 1), (1, 2), (2, 3)):
        b = [set(r) for k, W in zip((("3", 0.), ("2", 1.)), ks, strict=True) for rs in pk[k][2].values() for r in rs if len(r) <= W]; left = set(N)
        while b: z = max(C(i for r in b for i in r).items(), key=lambda t: (t[1], t[0]))[0]; left.discard(z); b = [r for r in b if z not in r]
        a = flat(sorted(left)); print("wait: colour", ks[0], "weak", ks[1], "| off", sorted(set(N) - set(a or [])), "| on", a and len(a), "| rank", a and int(np.linalg.matrix_rank(X[a], tol=1e-6)), "of 11 | clashes of F = 0", a and [[int(i) for i in u[0]] for u in forced(a)], flush=True)
        if a:
            score(a, pk)
            if ks in ((0, 0), (1, 0), (1, 1)): print("     one Higgs pair more at m:"); score(a, pk, 3, 3); print("     one triplet pair less at m:"); score(a, pk, 2, 2)
            for z in (1., .5, 0.) if ks in ((0, 0), (1, 0), (1, 1)) else (): print("     what if the loose pairs weigh with one field and are", z, "of what they are:"); score(a, pk, 3, 2, z)


def bottom(tag="0"):
    on = set(get(f"set.{tag}.pkl")); f = lambda *t: next((len(r) for r in PR.of(*t) if on.issuperset(r)), 9)
    d, h = at((-1, 0), 0, 2), at((0, 0), -1, -3); print("   d", d, "H_d or L", h)
    for a in at((1, 0), 1, 1): print("   Q", a, "with u, by H_u", {k: [f(a, u, k) for u in at((-1, 0), 0, -4)] for k in at((0, 0), -1, 3)}, "| with d, by H_d", {k: [f(a, e, k) for e in d] for k in h})


if __name__ == "__main__": {"solve": solve, "bottom": bottom, "waits": waits}[sys.argv[1]](*sys.argv[2:])
