# ruff: noqa: E501, E731, E741, N803, N806
"""build-lifetime: life of the vacuum against the fall through the odd-box scalars (report build-lifetime.md)
V = g^2 [ sum mu_i X_i + sum A_ij X_i X_j ], X_i = |phi_i|^2, canonical complex fields, M_s^2 = 1/alpha'; needs the files of build_onetest12.py

matrix NAME [x]  : A of string NAME of order twelve (and the rule masses) to local/lifetime/; checks
pairs NAME...    : the pairs that the old criterion calls falling, with every brake
steep NAME       : largest f = - min of X.A.X on sum X = 1, by set of fields
"""
import pickle
import sys
import time

import numpy as np

DIR = "local/lifetime/"


def matrix(name="73:0", other=""):
    import build_onetest as O
    if other:                                                              # two operations of order six; needs build_noright.py (branch build-noexo) on the path
        from build_choose import Rule
        from build_noright import where
        s, pl = where(name)
        Q, s.sel = Rule(s), pl.S
    else:
        import build_onetest12 as Z
        s = Z.string(name)
        Q = Z.Rule12(s)
    m, comp = O.rule_masses(s, Q)
    a, z = np.flatnonzero(Q.hand == 6), np.array([j for j in np.flatnonzero(Q.hand == 0) if j < Q.conj[j]])
    G = (Q.p[a] @ Q.p[a].T + Q.root[np.ix_(a, a)]) / 2 + Q.N[np.ix_(a, a)]
    G[np.diag_indices(len(a))] = 1.                                        # so that A_ii = 1/2
    B = np.array([Q.contact(i, a) for i in z])
    c = Q.conj[z]
    E = np.array([Q.contact(i, z) for i in z])
    raw = E.copy()
    same = np.eye(len(z), dtype=bool)
    E = E + 1.5 * (Q.root[np.ix_(z, z)] | Q.root[np.ix_(z, c)]) + 3. * same
    D = (Q.p[z] @ Q.p[z].T + Q.root[np.ix_(z, z)]) / 2
    print("odd-odd: contact of a field with itself", sorted(set(np.round(np.diag(raw), 4))), "corrected", sorted(set(np.round(np.diag(E), 4))), "| D term alone gives", sorted(set(np.round(np.diag(D), 3))))
    off = ~same
    E[same] /= 2                                                           # self contact counts X^2 four times, others X_i X_j twice
    print("   others: corrected", sorted(set(np.round(E[off], 3))), "| D terms alone", sorted(set(np.round(D[off], 3))), "| symmetric", np.abs(E - E.T).max().round(6))
    N = np.r_[a, z]
    A = np.block([[G, B.T], [B, E]]) / 2
    ch = np.round(2 * Q.p @ s.sel.T).astype(int)
    from build_choose import strong
    neutral = (ch[a] == 0).all(1) & (np.abs(Q.p[a] @ strong(s).T).max(1) < 1e-6)
    pickle.dump(dict(A=A, D=D, mu=m[N], n=len(a), neutral=neutral, idx=N, comp=comp[N], conj=comp[Q.conj[N]], p=Q.p[N], ch=ch[N], sec=Q.sec[N][:, 0]), open(DIR + name.replace(":", "_") + ".pkl", "wb"))
    print(name, "ordinary", len(a), "odd", len(z), "neutral", int(neutral.sum()), "| least K", round(float(B.min()), 4), "with neutral fields", round(float(B[:, neutral].min()), 4))


def ascend(A, x, steps=4000):
    """replicator steps to a local maximum of - X.A.X on the simplex"""
    c = A.max() + .1
    M = c - A
    for _ in range(steps):
        y = M @ x
        n = x * y / (x @ y)
        if np.abs(n - x).max() < 1e-12:
            break
        x = n
    return x


def steep(name="73:0", tries="60"):
    d = pickle.load(open(DIR + name.replace(":", "_") + ".pkl", "rb"))
    A, n, rng, t0 = d["A"], d["n"], np.random.default_rng(1), time.time()
    odd = np.arange(len(A)) >= n
    neu = np.r_[d["neutral"], np.zeros(len(A) - n, bool)]
    assert np.abs(A - A.T).max() < 1e-9
    for what, on in (("ordinary fields only", ~odd), ("odd only", odd), ("neutral and odd", neu | odd), ("everything", odd | True)):
        v = np.flatnonzero(on)
        best = None
        for k in range(int(tries)):
            x = ascend(A[np.ix_(v, v)], rng.dirichlet(np.ones(len(v)) * (1 if k % 2 else .1)) + 1e-9)
            f = -x @ A[np.ix_(v, v)] @ x
            if best is None or f > best[0]:
                best = f, x
        f, x = best
        w = np.flatnonzero(x > 1e-4)
        g2 = 4 * np.pi / 32
        print(name, what, "| largest f", round(float(f), 4), "| lambda at 1/alpha 32:", round(float(f * g2), 4), "action", round(8 * np.pi**2 / 3 / f / g2, 1) if f > 1e-6 else None, "| part of the odd", round(float(x[odd[v]].sum()), 3), "| fields (index, box, X, mu)", [(int(d["idx"][v[i]]), int(d["sec"][v[i]]), round(float(x[i]), 3), round(float(d["mu"][v[i]]), 4)) for i in w][:14], "| mean mu", round(float(x @ d["mu"][v]), 4), "|", round(time.time() - t0), "s", flush=True)


def pairs(*names):
    """each pair (neutral field, odd multiplet) that the criterion K < - sqrt(2 q) of build_choose calls falling, with the whole fourth order of its components: largest f"""
    for name in names:
        d = pickle.load(open(DIR + name.replace(":", "_") + ".pkl", "rb"))
        A, n, p, out, rng = d["A"], d["n"], d["p"], [], np.random.default_rng(3)
        fam = [min(a, b) for a, b in zip(d["comp"], d["conj"], strict=True)]
        for c in sorted(set(fam[n:])):
            v = np.array([i for i in range(n, len(A)) if fam[i] == c])
            G, q = np.round(np.abs(p[v] @ p[v].T), 4), .5
            for a in range(min(len(v), 12)):                                 # the q of that criterion: D terms of a clique of orthogonal weights
                s = [a]
                for b in range(len(v)):
                    if b not in s and (G[b, s] < 1e-6).all():
                        s.append(b)
                q = min(q, 1 / 2 / len(s))
            for i in np.flatnonzero(d["neutral"]):
                K = 2 * A[i, v]
                if K.min() < -np.sqrt(2 * q) - 1e-6:
                    B = A[np.ix_(np.r_[i, v], np.r_[i, v])]
                    f = -9.
                    for k in range(6):
                        x = np.r_[.5, .5 * (rng.dirichlet(np.ones(len(v))) if k else np.ones(len(v)) / len(v))] + 1e-9
                        if k > 2:
                            x = np.r_[.5, .5 * (K < K.min() + 1e-6) / (K < K.min() + 1e-6).sum()] * (1 + .1 * rng.random(len(x)))
                        x = ascend(B, x / x.sum(), 3000)
                        f = max(f, -x @ B @ x)
                    out.append((round(float(f), 4), round(q, 4), round(float(K.min()), 4), int((K < K.min() + 1e-6).sum()), len(v)))
        import collections
        print(name, "pairs below the old limit", len(out), "| (f with all brakes, old q, least K, components with it, components): number", sorted(collections.Counter(out).items(), reverse=True)[:12], flush=True)


class Life:
    """least T^2 / (4 |W|) over O(4) profiles of two real fields x1 (neutral, rest value b) and x2 (odd), times g^2; v = (mu x2^2 + nu x1^2) / 2 + (K x1^2 x2^2 + q x2^4 + p x1^4) / 4, lengths in 1 / (g M_s); any profile is an upper bound of the action"""
    def __init__(self, K, q, p, mu, nu=0., n=140, t=(-3.5, 4.5)):
        self.c, self.r = (K, q, p, mu, nu), np.exp(np.linspace(*t, n))
        r = self.r
        self.k = 2 * np.pi**2 * (r[1:]**4 - r[:-1]**4) / 4 / np.diff(r)**2 / 2      # T = sum k (dx)^2, x linear between nodes
        e = np.r_[0, np.sqrt(r[1:] * r[:-1]), r[-1]]
        self.w = 2 * np.pi**2 * np.diff(e**4) / 4

    def v(self, a, b):
        K, q, p, mu, nu = self.c
        return (mu * b * b + nu * a * a) / 2 + (K * a * a * b * b + q * b**4 + p * a**4) / 4, nu * a + K * a * b * b / 2 + p * a**3, mu * b + K * a * a * b / 2 + q * b**3

    def value(self, z, rest):
        n = len(self.r)
        a, b = np.r_[z[:n - 1], rest], np.r_[z[n - 1:], 0.]
        da, db = np.diff(a), np.diff(b)
        T = self.k @ (da**2 + db**2)
        v, va, vb = self.v(a, b)
        v0 = self.v(rest, 0.)[0]
        W = self.w @ (v - v0)
        ga, gb = np.zeros(n), np.zeros(n)
        for g, d in ((ga, da), (gb, db)):
            g[1:] += 2 * self.k * d
            g[:-1] -= 2 * self.k * d
        if W >= -1e-12:
            return 1e9, np.zeros(2 * n - 2)
        S = T * T / (-4 * W)
        g = lambda gt, vt: (T / (-2 * W)) * gt + T * T / (4 * W * W) * self.w * vt
        return S, np.r_[g(ga, va)[:-1], g(gb, vb)[:-1]]

    def least(self, cap, rest=0., starts=((1., .6), (1., .9))):
        """fields below CAP"""
        from scipy.optimize import minimize
        best = None
        for h1, h2 in starts:
            for size, m in ((.7, 2), (4., 2), (8., 5), (16., 6), (30., 8)):
                s = 1 / (1 + (self.r / size)**m)
                z = np.r_[(rest + (h1 * cap - rest) * s)[:-1], (h2 * cap * s)[:-1]]
                u = minimize(lambda y: self.value(y * cap, rest)[0], z / cap, jac=lambda y: self.value(y * cap, rest)[1] * cap, method="L-BFGS-B", bounds=[(0, 1)] * len(z), options=dict(maxiter=3000, maxfun=6000, ftol=1e-10))
                if u.fun < 1e8 and (best is None or u.fun < best[0]):
                    best = u.fun, u.x * cap
        return best


def profile(K="-1.375", q=".25", p="0", mu=".0802", nu="0", caps="1,1.5,2,3,5,10,30"):
    K, q, p, mu, nu = map(float, (K, q, p, mu, nu))
    k, s = -K, np.linspace(0, 1, 100001)
    f = (k * s * (1 - s) - q * s * s - p * (1 - s)**2).max()
    print("f", round(f, 4), "| g^2 S without masses", round(8 * np.pi**2 / 3 / f, 2), "| needed 550 g^2:", {a: round(550 * 4 * np.pi / a, 1) for a in (20, 25, 32, 40)}, flush=True)
    if mu:
        o = Life(K, q, p, 0., 0.).least(1.)
        print("   control: program without masses", round(o[0], 2), flush=True)
    for x in map(float, caps.split(",")):
        o = Life(K, q, p, mu, nu).least(x)
        n = 139
        print("   fields below", x, "M_s:", "no way out" if o is None else f"g^2 S = {o[0]:.1f}, S at 1/alpha 32 = {o[0] * 32 / 4 / np.pi:.0f}, heights {o[1][:n].max():.2f} {o[1][n:].max():.2f}", flush=True)


def shifted(K="-.375", q=".5", mu=".0802", parts="0,.3,.6,.8,.9,.95", cap="2"):
    """flat neutral direction (p = nu = 0) resting at |phi|^2 = PART mu / |K|: least g^2 S with fields below CAP"""
    K, q, mu, cap = map(float, (K, q, mu, cap))
    for a in map(float, parts.split(",")):
        P0, n = a * mu / -K, 139
        L = Life(K, q, 0., mu, 0.)
        o = L.least(cap, rest=np.sqrt(2 * P0), starts=((1., .5),))
        print(f"   K {K} part {a} |phi|^2 {P0:.3f}:", "no way out" if o is None else f"g^2 S = {o[0]:.1f}, S at 1/alpha 20, 32, 40 = {[round(o[0] * x / 4 / np.pi) for x in (20, 32, 40)]}, heights {o[1][:n].max():.2f} {o[1][n:].max():.2f}", flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
