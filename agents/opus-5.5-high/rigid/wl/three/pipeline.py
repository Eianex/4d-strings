# ruff: noqa
"""Full pipeline for one model: exact hypercharge faces (|free| <= K) -> minimal flats -> stabiliser
of all candidates ('all') and of the D-flat ones ('D', FI included) -> for every Standard-Model-
compatible vacuum (colour = SU(3), weak = SU(2), exactly one U(1)) the F-term MILP with cubic
sources (twist, H, block rule). argv: model, K, [node limit]."""
import sys, time, itertools, pickle
from collections import Counter, namedtuple
import numpy as np
import sympy as sp
from scipy.optimize import milp, LinearConstraint, Bounds
from common import *
from strings4d.class_v_sources import factor_allowed
from strings4d.niemeier_a5d4_cubic import PhaseVertices
sys.setrecursionlimit(10000)
t0 = time.time()
mi, K = int(sys.argv[1]), int(sys.argv[2])
LIMIT = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
dyn, a = THREE[mi]
M, d = load(dyn, a)
chains, embs = M.embeddings()
L = tuple(sum(q[i] for q in M.fields) for i in range(22))
anom = any(L)
print('==', mi, dyn, a, 'anomalous', anom, 'fields', len(M.fields), [len(c) for c in chains], flush=True)
twist = {tuple(fr(x) for x in q): t for (q, t, r), n in d['fields'].items()}
hmom = {tuple(fr(x) for x in q): tuple(fr(x) for x in r) for (q, t, r), n in d['fields'].items()}
fset = set(M.fields)
rs = set(M.roots)
_vert = {}


def vertices():
    if not _vert:
        m = W.model('A8^3', d['u'], d['w'])
        b1, g1 = W.invariant_data(m)
        left = b1[:, :24]
        ph = PhaseVertices(m, sp.Matrix([a]) * left / 6)
        for k in range(1, 6):
            for v in ph.matter_vertices(k):
                _vert[tuple(fr(x) for x in sp.Matrix([v.left]) * m.form[:24, :24] * left.T)] = v
        assert set(_vert) == fset
    return _vert


def rules(fields):
    if sum(twist[q] for q in fields) % 6:
        return 'twist'
    if len(fields) == 3 and tuple(map(sum, zip(*(hmom[q] for q in fields)))) != (1, 1, 1):
        return 'H'
    if len(fields) >= 3 and not factor_allowed([vertices()[q] for q in fields]):
        return 'block'
    return 'pass'


def f_milp(e, C, keep_roots, fi):
    """Is there a support among C, D-flat (FI fi), breaking every root outside keep_roots, with no
    cubic source pair? Returns (status, support)."""
    n = len(C)
    bad = []
    for i in range(n):
        for j in range(i, n):
            q = tuple(-(x + y) for x, y in zip(C[i], C[j]))
            if q in fset and rules([q, C[i], C[j]]) == 'pass':
                bad.append((i, j))
    RATIO = 1000.0
    nv = 2 * n
    A, lo, hi = [], [], []
    G = np.array([[float(x) for x in M.gvec(c)] for c in C]).T
    rhs = -np.array([float(x) for x in M.gvec(fi)]) if fi is not None else np.zeros(22)
    for row, b in zip(G, rhs):
        A.append(np.r_[np.zeros(n), row]); lo.append(b); hi.append(b)
    for i in range(n):
        r = np.zeros(nv); r[i] = -1; r[n + i] = 1; A.append(r); lo.append(0); hi.append(np.inf)
        r = np.zeros(nv); r[i] = -RATIO; r[n + i] = 1; A.append(r); lo.append(-np.inf); hi.append(0)
    xb = np.ones(n)
    for i, j in bad:
        if i == j:
            xb[i] = 0
        else:
            r = np.zeros(nv); r[i] = 1; r[j] = 1; A.append(r); lo.append(-np.inf); hi.append(1)
    seen = set()
    for rt in M.roots:
        if rt in keep_roots: continue
        idx = tuple(i for i in range(n) if M.ip(rt, C[i]) != 0)
        if idx in seen: continue
        seen.add(idx)
        r = np.zeros(nv); r[list(idx)] = 1; A.append(r); lo.append(1); hi.append(np.inf)
    res = milp(np.r_[np.ones(n), np.zeros(n)], constraints=LinearConstraint(np.array(A), lo, hi),
               integrality=np.r_[np.ones(n), np.zeros(n)],
               bounds=Bounds(np.zeros(nv), np.r_[xb, RATIO * np.ones(n)]), options=dict(time_limit=300))
    S = [C[i] for i in range(n) if res.x is not None and res.x[i] > 0.5]
    return res.status, len(bad), S


def flats(F, coords, p0, dirs, S):
    k = len(dirs)
    forms = []
    for c in S:
        kc = F.kappa[F.index[c]]
        x = [kc[j] for j in coords]
        forms.append((sum(pj * xj for pj, xj in zip(p0, x)),
                      tuple(sum(dk[j] * x[j] for j in range(len(x))) for dk in dirs)))
    out, seen = [], set()

    def rec(eqs):
        sol = T.solve_affine(eqs, k)
        if sol is None:
            return
        t0_, nb = sol
        key = (tuple(t0_), tuple(map(tuple, T._rref(nb, k)[0])) if nb else ())
        if key in seen:
            return
        seen.add(key)
        ext = False
        for c0, cw in forms:
            if any(sum(a_ * b_[i] for i, a_ in enumerate(cw)) for b_ in nb):
                ext = True
                rec(eqs + [(cw, -c0)])
        if not ext:
            out.append([p0[j] + sum(t0_[i] * dirs[i][j] for i in range(k)) for j in range(len(p0))])

    rec([])
    return out


summary = Counter()
records = []
for (f, g), e in embs.items():
    basis, its = T.items(M, e)
    col = Counter()
    for rho, x, m in its:
        if rho[:2] != (0, 0): col[rho] += m
    n3 = col.get((1, 0, 1), 0)
    if abs(n3) != 3 or dict(col) != {(1, 0, 1): n3, (1, 0, 0): -2 * n3}: continue
    tgt = T.target(3, 1 if n3 > 0 else -1)
    F = T.Frame(M, e)
    F.index = {q: i for i, q in enumerate(M.fields)}
    S_all = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
    ok0, alive0, h0 = T.d_flat_support(M, S_all, L if anom else None)
    st0 = T.stabiliser(M, e, alive0) if ok0 else None
    print(f'  emb {f},{g}: H-rank {F.ns}; Y-independent: singlet weights {len(S_all)}, D-flat {ok0}, stab {st0}', flush=True)
    nsol, capped, keys = 0, 0, Counter()
    doneY = set()
    for k in range(K + 1):
        for free in itertools.combinations(range(F.ns), k):
            coords, it2, ineq = F.items(free)
            try:
                sols, nodes = T.hypercharges(it2, tgt, len(coords), limit=LIMIT, ineq=ineq)
            except RuntimeError:
                capped += 1
                continue
            for Sp in T.maximal(sols):
                nsol += 1
                for p in flats(F, coords, Sp.point(), Sp.directions(), S_all):
                    Y = F.y(coords, p)
                    if Y in doneY:
                        continue
                    doneY.add(Y)
                    C = [q for q in S_all if M.ip(q, Y) == 0]
                    sa = T.stabiliser(M, e, C)
                    ok, alive, h = T.d_flat_support(M, C, L if anom else None)
                    sd = T.stabiliser(M, e, alive) if ok else None
                    sm = sd is not None and sd[0] == 6 and sd[1] == 2 and sd[2] == 1
                    key = (sa, ok, sd)
                    keys[key] += 1
                    rec = dict(emb=(f, g), free=free, Y=Y, kY=2 * M.ip(Y, Y), cand=len(C), all=sa, D=sd, ok=ok)
                    if sm:
                        keep = set(r for r in M.roots if all(M.ip(r, q) == 0 for q in alive))
                        st, nbad, Sf = f_milp(e, alive, keep, L if anom else None)
                        rec.update(fmilp=st, nbad=nbad, Fsupport=Sf)
                        print(f'    SM-compatible: free {free} k_Y {rec["kY"]} cand {len(C)} D {sd} cubic-bad {nbad} F-MILP status {st} ({"infeasible" if st == 2 else "FEASIBLE" if st == 0 else "?"}) {time.time()-t0:.0f}s', flush=True)
                    records.append(rec)
        print(f'    k<={k}: hypercharge subspaces {nsol}, distinct Y points {len(doneY)}, capped faces {capped} {time.time()-t0:.0f}s', flush=True)
    for key, c in sorted(keys.items(), key=lambda kv: -kv[1]):
        print('    vacuum bound', key, c)
pickle.dump(records, open(HERE / f'pipe_{mi}_K{K}.pkl', 'wb'))
print('done', f'{time.time()-t0:.0f}s')
