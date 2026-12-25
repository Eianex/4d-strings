# ruff: noqa: B023, E501, E741
r"""Exact count of F equations against flat directions over every subset of the gamma-invariant vevs (task z4r-e16b).

terms    monomials X S^k, k <= K, that pass the label group, the half turn and fl.allowed (H-momentum, right momentum, N rule); minimal supports for each X
program  min (active equations) - (vevs on) + 11 over all subsets with D = 0 (Fayet-Iliopoulos term included), all vevs on strictly positive.
         An equation is active when one of its minimal supports is on. Counting only k <= K makes the count smaller: it favours "yes".
Lazy cuts, all exact because the conditions are monotone in the set of vevs: charge rank 11; every extra pair massive and Yukawa ranks 3 by charges at any
order (label of the missing vevs in the group and in the cone of the set). A failing set is enlarged to a maximal failing set M; the cut asks for a vev outside M.
Run: python FILE PHASES.pkl GAMMAS.pkl CLASS K OUT.json [nomass]
"""

import itertools
import json
import pickle
import sys
import time

import a2cubed_lattices as al
import numpy as np
import plane_exchange_flat as pf
import plane_exchange_vacuum as pv
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix, lil_matrix
from z4r_e16b_gamma import load

CAP = 190
RNG = np.random.default_rng(11)


def guard():
    if al.memory() > CAP:
        raise MemoryError(f"{al.memory():.0f} MB")


class Terms:
    def __init__(self, d, fl):
        self.d, self.fl = d, fl
        self.lab = np.hstack([d["free"], d["tor"]]).astype(np.int64)
        self.mod = d["mod"]
        n = self.lab.shape[1]
        self.w = RNG.integers(-(2**62), 2**62, n - len(self.mod))
        self.tensor = tensor(d)

    def hash(self, x):
        nf = len(self.w)
        with np.errstate(over="ignore"):
            h = x[:, :nf] @ self.w
            for k, m in enumerate(self.mod):
                h = h * 1000003 + x[:, nf + k] % m
        return h

    def run(self, S, targets, K, cap=4000000):
        """{target key: {k: [multisets of positions in S]}} for sums of k labels of S equal to the target."""
        lab = self.lab[S]
        half = {0: (np.zeros((1, 0), np.int8), np.zeros((1, lab.shape[1]), np.int64))}
        for k in range(1, (K + 1) // 2 + 1):
            c = np.array(list(itertools.combinations_with_replacement(range(len(S)), k)), np.int8)
            half[k] = c, lab[c].sum(1).astype(np.int32)
            guard()
        out = {t: {} for t in targets}
        for k in range(0, K + 1):
            a, b = k // 2, k - k // 2
            (ca, la), (cb, lb) = half[a], half[b]
            hb = self.hash(lb.astype(np.int64))
            o = np.argsort(hb, kind="stable")
            hb = hb[o]
            for t, v in targets.items():
                ha = self.hash(v[None] - la.astype(np.int64))
                lo, hi = np.searchsorted(hb, ha), np.searchsorted(hb, ha, "right")
                m = hi - lo
                if not m.any() or m.sum() > cap:
                    if m.sum() > cap:
                        raise MemoryError("too many joins")
                    continue
                i = np.repeat(np.arange(len(ca)), m)
                j = o[np.concatenate([np.arange(x, y) for x, y in zip(lo[m > 0], hi[m > 0], strict=True)])]
                z = np.hstack([ca[i], cb[j]])
                if a:                                        # ordered split: first part <= second part
                    z = z[z[:, a - 1] <= z[:, a]]
                if len(z):
                    out[t][k] = np.unique(np.sort(z, 1), axis=0)
            guard()
        return out

    def equations(self, S, X, K):
        """{X: {k: exponent lists}}, all rules applied."""
        w = self.lab[-1]
        r = self.run(S, {x: w - self.lab[x] for x in X}, K)
        eta = self.d["eta"]
        out = {}
        for x, v in r.items():
            out[x] = {}
            for k, z in v.items():
                if k < 2:
                    continue
                good = []
                for m in z.tolist():
                    ids = [x, *(S[p] for p in m)]
                    assert (sum(eta[i] for i in ids) - self.d["etaW"]).denominator == 1
                    if x in self.tensor and not self.tensor[x] & set(ids):
                        continue                               # one zero-weight triplet component with hidden singlets only: no invariant
                    if self.fl.allowed(ids):
                        good.append(tuple(m))
                if good:
                    out[x][k] = good
        return out


def tensor(d):
    """{zero-weight component of a hidden triplet: fields with weight under that SU(2)}. The other components and doublets that a gamma with
    odd root phases leaves in one monomial are extremal weights, whose coefficient never vanishes by the hidden symmetry alone."""
    from z4r_e16b_gamma import hidden, joins

    out = {}
    for r in hidden(d):
        wt = np.round(2 * (d["q"] @ d["gram"] @ r) / (r @ d["gram"] @ r)).astype(int)
        for i in {i for p in joins(d, r) for i in p if wt[i] == 0}:
            out[i] = set(np.flatnonzero(wt).tolist())
    return out


def minimal(eq):
    """Minimal supports as sorted tuples."""
    sup = sorted({tuple(sorted(set(m))) for v in eq.values() for m in v}, key=len)
    out = []
    for s in sup:
        if not any(set(t) <= set(s) for t in out):
            out.append(s)
    return out


class Mass:
    """Masses of all extra pairs and Yukawa ranks by charges, any order; monotone in the set of vevs."""

    def __init__(self, st, y):
        self.st, self.full, self.y = st, st.full, y
        at, ph = st.lb.at, st.phases(y)["phases Q, u, d, L, e, H_u, H_d"]
        fl, self.t, w = st.fl, {}, np.array(pf.W)
        lab = lambda *i: w - sum(self.full.lab[k] for k in i)  # noqa: E731
        self.blocks = []                                        # (name, entries matrix, rank wanted)
        for k in sorted(at):
            if min(k[:3]) < 0 or k == pv.ONE or pv.bar(k) not in at or k > pv.bar(k):
                continue
            conj = [i for i, f in enumerate(fl.f) if f.lab == tuple(-v for v in k)]
            want = len(at[k]) if pv.bar(k) == k else min(len(at[k]), len(conj)) - (k == pv.L)
            if want:
                self.add(str(k), [[(i, j) for j in conj] for i in at[k]], want)
        hu, hd = ph[5], ph[6]
        um = [i for i, f in enumerate(fl.f) if f.lab == (0, -1, 0, -4)]
        ups = [h for h, f in enumerate(fl.f) if f.lab == (0, 0, -1, 3) and y[h] == hu]
        downs = [h for h, f in enumerate(fl.f) if f.lab == (0, 0, -1, -3) and y[h] == hd]
        self.yuk = {"up": [[[(i, j, h) for j in um] for i in at[pv.Q]] for h in ups],
                    "down": [[[(i, j, h) for j in st.dweight(i)] for i in at[pv.Q]] for h in downs],
                    "lepton": [[[(i, j, h) for j in at[pv.E]] for i in at[pv.L]] for h in downs]}
        self.lab = lab
        self.cache, self.every = {}, [i for i in at[pv.ONE] if y[i] == 0]

    def add(self, name, ent, want):
        self.blocks.append((name, ent, want))

    def ok(self, idx, S, fs, g, cone):
        t = self.lab(*idx)
        k = t.tobytes()
        c = self.cache.setdefault(k, [])
        for good, z in c:
            if good and z <= fs:
                return True
            if not good and fs <= z:
                return False
        z = fs
        good = pf.inside(g, t)
        if good:                                               # keep the small support of the rational solution when its group is enough
            r = linprog(np.zeros(cone.shape[1]), A_eq=cone[:33], b_eq=np.array(t[:33], float), method="highs-ds")
            good = r.status == 0
            if good:
                s = [S[i] for i in range(len(S)) if r.x[i] > 1e-9]
                if s and pf.inside(self.full.group(s), t):
                    z = frozenset(s)
            else:                                              # covector that forbids the entry: valid for every vev on its good side
                y = linprog(np.array(t[:33], float), A_ub=-cone[:33].T, b_ub=np.zeros(cone.shape[1]), bounds=(-1, 1), method="highs-ds")
                if y.status == 0 and y.fun < -1e-6:
                    z = frozenset(i for i in self.every if self.full.lab[i][:33] @ y.x > -1e-9) | fs
        c.append((good, z))
        return good

    def fail(self, S):
        """Name of the first condition that fails for the vevs S (field indices), or None."""
        g, cone, fs = self.full.group(S), self.full.cone(S), frozenset(S)
        for name, ent, want in self.blocks:
            if pf.rank([[self.ok(e, S, fs, g, cone) for e in r] for r in ent]) < want:
                return name
        for name, hs in self.yuk.items():
            if not any(pf.rank([[self.ok(e, S, fs, g, cone) for e in r] for r in ent]) >= 3 for ent in hs):
                return name
        return None


def solve(q, tr, eq, ncut, cuts, rank_cuts, fixed=11, limit=600, dflat=True, forbid=()):
    """Integer program. q: charges of the vevs (n x 11 reduced), eq: {X: supports}. Returns (excess, set) or None."""
    n, X = len(q), list(eq)
    sup = [(j, s) for j, x in enumerate(X) for s in eq[x]]
    nv = 2 * n + len(X)                                        # s, active, x
    A = lil_matrix((len(sup) + 2 * n + len(cuts) + len(rank_cuts) + 1 + len(forbid) + q.shape[1], nv))
    lo, hi, r = [], [], 0
    for j, s in sup:                                           # a_j - sum s >= 1 - |s|
        A[r, n + j] = 1
        for i in s:
            A[r, i] = -1
        lo.append(1 - len(s))
        hi.append(np.inf)
        r += 1
    o = n + len(X)
    for i in range(n):                                         # x_i <= M s_i ; x_i >= eps s_i
        A[r, o + i], A[r, i] = 1, -50
        lo.append(-np.inf)
        hi.append(0)
        A[r + 1, o + i], A[r + 1, i] = 1, -0.002
        lo.append(0)
        hi.append(np.inf)
        r += 2
    for c in [*cuts, *rank_cuts]:
        for i in c:
            A[r, i] = 1
        lo.append(1)
        hi.append(np.inf)
        r += 1
    for c in forbid:                                           # exactly this set is excluded
        for i in range(n):
            A[r, i] = -1 if i in c else 1
        lo.append(1 - len(c))
        hi.append(np.inf)
        r += 1
    for i in range(n):
        A[r, i] = 1
    lo.append(11)
    hi.append(np.inf)
    r += 1
    for k in range(q.shape[1] if dflat else 0):
        for i in range(n):
            A[r, o + i] = q[i, k]
        lo.append(-tr[k])
        hi.append(-tr[k])
        r += 1
    A = csr_matrix(A[:r])
    c = np.concatenate([-np.ones(n), np.ones(len(X)), np.zeros(n)])
    b = Bounds(np.zeros(nv), np.concatenate([np.ones(n + len(X)), np.full(n, 50.0)]))
    res = milp(c, constraints=LinearConstraint(A, lo, hi), bounds=b, integrality=np.concatenate([np.ones(n), np.zeros(len(X)), np.zeros(n)]), options={"time_limit": limit})
    if res.status == 2:
        return None
    if res.x is None:
        return "time", res.message
    on = [i for i in range(n) if res.x[i] > 0.5]
    act = [x for x in X if any(set(s) <= set(on) for s in eq[x])]
    return len(act) - len(on) + fixed, on, act, res.status, None if res.mip_dual_bound is None else res.mip_dual_bound + fixed


def reduced(d, S):
    """Charges of the vevs and the trace in 11 coordinates (scaled)."""
    q = d["q"][S].astype(float) / 432
    tr = d["q"].sum(0).astype(float) / 432
    u, s, vh = np.linalg.svd(np.vstack([q, tr[None]]), full_matrices=False)
    k = int((s > 1e-9 * s[0]).sum())
    t = tr @ vh[:k].T
    return q @ vh[:k].T, t / np.abs(t).max(), k


def extend(ok, S, order):
    """Maximal superset of S for which ok(superset) stays true (= still failing)."""
    M = set(S)
    for i in order:
        if i not in M and ok(sorted(M | {i})):
            M.add(i)
    return M


def main(phases, gam, cls, K, out, mode="mass"):
    d, fl, act = load(phases)
    st = pf.Study(act, pv.Labels(act))
    T, K, rec = Terms(d, fl), int(K), []
    for g in (x for x in pickle.load(open(gam, "rb"))["gammas"] if x["class"] == cls):
        t0 = time.time()
        S, X, y = g["S"], g["X"], g["y"]
        eq = T.equations(S, X, K)
        sup = {x: minimal(v) for x, v in eq.items() if v}
        q, tr, k = reduced(d, S)
        low = sorted(min(v) for v in eq.values() if v)
        print("\ngamma: vevs", len(S), "equations", len(X), "with a term up to", K, "vevs:", len(sup), "first orders", low, "minimal supports", sum(map(len, sup.values())), "charge rank", k,
              f"{time.time() - t0:.0f} s {al.memory():.0f} MB", flush=True)
        M = Mass(st, y)
        f = M.fail(S)
        print("  all vevs on: first failing condition", f, flush=True)
        n, cuts, rc, log = len(S), [], [], []
        while True:
            r = solve(q, tr, sup, 0, cuts, rc)
            if r is None or r[0] == "time":
                break
            ex, on, ac, status, bound = r
            rk = lambda s: np.linalg.matrix_rank(q[s], 1e-8) < k  # noqa: E731
            if rk(on):
                m = extend(rk, on, range(n))
                rc.append([i for i in range(n) if i not in m])
                continue
            if mode == "mass":
                bad = lambda s: M.fail([S[i] for i in s]) is not None  # noqa: E731
                why = M.fail([S[i] for i in on])
                if why:
                    m = extend(bad, on, RNG.permutation(n).tolist())
                    cuts.append([i for i in range(n) if i not in m])
                    log.append((ex, why))
                    if not len(cuts) % 5:
                        print("   cut", len(cuts), "excess", ex, "bound", bound, "vevs", len(on), "fails", why, "outside", cuts[-1], f"{time.time() - t0:.0f} s {al.memory():.0f} MB", flush=True)
                    guard()
                    continue
            break
        res = "infeasible" if r is None else r
        print("  RESULT: least excess (equations - directions)", res if r is None or r[0] == "time" else (r[0], "vevs", len(r[1]), [S[i] for i in r[1]], "active", r[2], "status", r[3], "bound", r[4]),
              "| cuts", len(cuts), len(rc), f"{time.time() - t0:.0f} s", flush=True)
        rec.append({"S": S, "X": X, "number": g["number"], "K": K, "first orders": low, "excess": r[0] if r else None, "on": [S[i] for i in r[1]] if r and r[0] != "time" else None,
                    "active": r[2] if r and r[0] != "time" else None, "bound": r[4] if r and r[0] != "time" else None, "cuts": [[S[i] for i in c] for c in cuts]})
        json.dump(rec, open(out, "w"), default=int)


if __name__ == "__main__":
    main(*sys.argv[1:])
