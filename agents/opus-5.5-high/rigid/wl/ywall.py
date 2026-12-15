# ruff: noqa  (scratch analysis)
"""Three-family regular embeddings of the Wilson-line models: exact hypercharge search (the solver of
tests/test_rigid_vi_u1.py, re-pointed at this model's Gram matrix) and the D-term bound.

For each model in spectra.pkl (filter by argv[1] substring) and each regular embedding with
family-type index n = 3 (colour = an A2 of one factor, weak = a root orthogonal to it):
  1. every hypercharge Y (exact, complete for the embedding) giving exactly n SM families;
  2. candidates = massless field weights that are SM singlets with Y = 0;
  3. LP: w >= 0 with sum w_c c = -lam L (lam = 1 if the model has an anomalous U(1) L = sum q,
     lam = 0 otherwise), maximising the number of candidates allowed to be nonzero;
  4. unbroken roots = roots orthogonal to every allowed candidate; report the colour and weak
     components ('SM' if they are exactly SU(3) and SU(2))."""
import sys, pickle, itertools
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / 'tests'))
import test_rigid_vi_u1 as U
import strings4d.rigid_wilson_lines as W
sys.path.insert(0, str(Path(__file__).parent))
from index import mult

here = Path(__file__).parent
D = pickle.load(open(here / 'spectra.pkl', 'rb'))
filt = sys.argv[1] if len(sys.argv) > 1 else ''
fr = lambda x: Fr(int(sp.Rational(x).p), int(sp.Rational(x).q))


def setup(name, d):
    m = W.model(name, d['u'], d['w'])
    _, g1 = W.invariant_data(m)
    gi = g1.inv()
    giF = [[fr(gi[i, j]) for j in range(22)] for i in range(22)]
    roots = [tuple(fr(x) for x in r) for r in W.root_charges(name, m).tolist()]
    U._model_vi = lambda: (None, None, giF, roots)
    U._gvec.cache_clear()
    qs = [tuple(fr(x) for x in q) for q, _, _ in d['fields']]
    return m, giF, roots, qs


def restricted_hypercharges(qs, col, lroots):
    """Hypercharges giving exactly n SM families where only the COLOURED net states branch over
    roles (SM value or cancel against a conjugate-type coloured state); the leptons are checked
    exactly at a generic point of each resulting affine space (special lepton points missed)."""
    ip = U._ip
    gt = [U._gvec(tuple(v)) for v in list(col) + list(lroots)]
    basis = U._nullspace(gt, 22)
    d = len(basis)
    raw = Counter()
    for q in qs:
        tau = (int(ip(q, col[0])), int(ip(q, col[1])), sum(ip(q, r) for r in lroots) / 2)
        raw[tau, tuple(ip(q, b) for b in basis)] += 1
    net = Counter()
    for (tau, x), m in raw.items():
        net[tau, x] += m
        net[(-tau[0], -tau[1], -tau[2]), U._neg(x)] -= m
    states = [(k, m) for k, m in net.items() if m > 0 and (any(k[0]) or any(k[1]))]
    # one representative per SU(3) x SU(2) multiplet: the top weight (Y is constant on it)
    colst = [i for i, ((tau, _), _) in enumerate(states) if tau[:2] in ((1, 0), (0, 1)) and tau[2] >= 0]
    print("    sizes d", d, "states", len(states), "coloured", len(colst), Counter(states[i][0][0] for i in colst), flush=True)
    out, found = [], set()
    for sign, tg in enumerate(U._targets(1)):
        allowed = {}
        for a, b, t, y in tg:
            allowed.setdefault((a, b, t), set()).add(y)
        conj = lambda tau: (tau[1], tau[0], tau[2])   # the top weight of the conjugate multiplet
        A0 = U._Aff(d)
        for w in (lambda t: 1, lambda t: t[2] ** 2, lambda t: t[0] ** 2):
            vec = [sum(m * w(tau) * x[i] for (tau, x), m in states) for i in range(d)]
            assert A0.add(vec, Fr(0))
        visited = set()

        def rec(A, k):
            key = (A.key(), k)
            if key in visited:
                return
            visited.add(key)
            if k == len(colst):
                p = A.generic_point()
                nc = U._net_sm(states, p)
                for n in range(1, 13):
                    if nc == {kk: n * mm for kk, mm in tg.items()}:
                        y = tuple(sum(pk * b[i] for pk, b in zip(p, basis, strict=True)) for i in range(22))
                        if y not in found:
                            found.add(y); out.append((n, 1 - 2 * sign, y))
                return
            i = colst[k]
            (tau, x), _ = states[i]
            v = A.value(x)
            opts = [(x, y) for y in allowed.get(tau, ())]
            opts += [(U._add(x, states[j][0][1]), Fr(0)) for j in colst if states[j][0][0] == conj(tau)]
            if v is not None:
                if v in allowed.get(tau, ()) or any(A.value(states[j][0][1]) in (None, -v) for j in colst if states[j][0][0] == conj(tau)):
                    rec(A, k + 1)
                return
            for xx, c in opts:
                B = A.copy()
                if B.add(xx, c):
                    rec(B, k + 1)

        rec(A0, 0)
    return out


def comps(rs, ip):
    rs = list(rs); n = len(rs); comp = [-1] * n; c = 0
    for i in range(n):
        if comp[i] >= 0: continue
        st = [i]; comp[i] = c
        while st:
            x = st.pop()
            for y in range(n):
                if comp[y] < 0 and ip(rs[x], rs[y]) != 0:
                    comp[y] = c; st.append(y)
        c += 1
    return [[rs[i] for i in range(n) if comp[i] == k] for k in range(c)]


def run(name, dyn, a, d):
    m, giF, roots, qs = setup(name, d)
    print("  setup done", flush=True)
    ip = U._ip
    gif = np.array([[float(x) for x in r] for r in giF])
    Qf = np.array([[float(x) for x in q] for q in qs])
    Rf = np.array([[float(x) for x in r] for r in roots])
    L = Qf.sum(0)
    anomalous = np.abs(L).max() > 1e-9
    g = np.random.default_rng(3).normal(size=22)
    pos = [r for r, rf in zip(roots, Rf) if rf @ gif @ g > 0]
    facs = comps(pos, ip)
    net = Counter()
    for q in qs:
        net[q] += 1; net[U._neg(q)] -= 1
    keys = [k for k, v in net.items() if v]
    NQ = np.array([[float(x) for x in k] for k in keys]); NV = np.array([net[k] for k in keys])
    for fi, P in enumerate(facs):
        col = next(((x, y) for x, y in itertools.combinations(P, 2) if ip(x, y) == -1), None)
        if col is None: continue
        for ga in pos:
            if ip(ga, col[0]) or ip(ga, col[1]): continue
            la, lb, lc = (np.rint(NQ @ gif @ np.array([float(t) for t in v])).astype(int) for v in (col[0], col[1], ga))
            M = Counter()
            for x, y, z, v in zip(la, lb, lc, NV): M[(int(x), int(y), int(z))] += int(v)
            cols = {}
            for (x, y, z) in list(M):
                if x >= 0 and y >= 0 and z >= 0 and (x, y) != (0, 0):
                    mm = mult(M, x, y, z)
                    if mm: cols[(x, y, z)] = mm
            nq = cols.get((1, 0, 1), 0)
            if abs(nq) != 3 or cols != {(1, 0, 1): nq, (0, 1, 1): -nq, (0, 1, 0): 2 * nq, (1, 0, 0): -2 * nq}:
                continue
            wf = next(k for k, P2 in enumerate(facs) if ga in P2)
            V = dict(vev=[], fields=qs)
            sols = restricted_hypercharges(qs, col, [ga])
            sols = [s for s in sols if s[0] == 3]
            print(f'  emb colour f{fi} weak f{wf}: {len(sols)} hypercharges with 3 families', flush=True)
            seen = set()
            for n, sgn, y in sols:
                yf = np.array([float(t) for t in y])
                lab = np.rint(Qf @ gif @ np.array([[float(t) for t in v] for v in (col[0], col[1], ga)]).T)
                yv = Qf @ gif @ yf
                cand = [i for i in range(len(qs)) if not lab[i].any() and abs(yv[i]) < 1e-9]
                n_c = len(cand)
                Cm = (Qf[cand] @ gif).T if n_c else np.zeros((22, 0))
                rhs = -(L @ gif) if anomalous else np.zeros(22)
                lp = linprog(np.r_[np.zeros(n_c), -np.ones(n_c)],
                             A_ub=np.hstack([-np.eye(n_c), np.eye(n_c)]), b_ub=np.zeros(n_c),
                             A_eq=np.hstack([Cm, np.zeros_like(Cm)]), b_eq=rhs,
                             bounds=[(0, 1e4)] * n_c + [(0, 1)] * n_c, method='highs')
                if lp.status != 0:
                    key = ('no D-flat SM vacuum (FI not cancellable)',)
                else:
                    alive = [cand[j] for j in range(n_c) if lp.x[n_c + j] > 0.5]
                    def ub_of(idx):
                        keep = np.all(np.abs(Rf @ gif @ Qf[idx].T) < 1e-9, axis=1) if idx else np.ones(len(Rf), bool)
                        rs = [roots[i] for i in range(len(roots)) if keep[i]]
                        cs = comps(rs, ip)
                        cc = next((len(c) for c in cs if col[0] in c), 0)
                        wc = next((len(c) for c in cs if ga in c), 0)
                        return cc, wc, len(rs)
                    key = ('all', ub_of(cand), 'D', ub_of(alive))
                if key not in seen:
                    seen.add(key)
                    ksq = None
                    print('    Y', sgn, 'cand', n_c, key, flush=True)


if __name__ == '__main__':
    for (name, dyn, a), d in D.items():
        if not d['chiral'] or filt not in f'{name} {dyn} {a}':
            continue
        print('==', name, dyn, a, 'chiral', d['chiral'], 'anomalous', d['anomalous'], flush=True)
        run(name, dyn, a, d)
