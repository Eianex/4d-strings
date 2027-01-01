# ruff: noqa: E501, E731, E741, N803, N806
"""build-pot20: the potential of D20 and of 9:0 along their scalars (report build-pot20.md)

V / g^2 = 1/4 |sum p u|^2 + sum |F|^2 + sum mu u, in units M_s = 1: p the left charges (p^2 = 2), F the products of three fields of one hand (size exactly g),
mu the one-loop masses of build_loop20.py (local/loop20/masses_K_0_8_0.pkl).

facts K POINT : hands, products of three, flat directions (D = 0) and their slope
"""
import collections
import itertools
import pickle
import sys

import numpy as np
from build_nolock import D, Gate, Mother, NoSusy, Place, readings
from scipy.optimize import linprog

C = collections.Counter
ONE = 6 * np.r_[np.zeros(6, int), 1, 1, 1]


class Pot:
    def __init__(self, k, mother=False):
        k = int(k)
        M = Mother(k)
        _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[0]
        self.s = s = NoSusy(M, d, *e).spectrum()
        self.p = p = Place(s, readings(s)[three[0]])
        self.g = g = Gate(p, 4).order()
        if mother:                                                          # the string with superpartners that W (-1)^F cuts: our scalars and forces, and the partners of our fermions (not the eights)
            from types import SimpleNamespace
            h, u = p.fr[:, 6:].sum(1), np.r_[np.zeros(6, int), 3, 3, 3]
            good = p.br[:, 6:].sum(1) == 6
            self.cut = int(good.sum()), len(s.roots)
            self.s = SimpleNamespace(roots=np.vstack([s.roots, p.f[h == -9]]))
            self.p = p = SimpleNamespace(b=np.vstack([p.b[good], -p.f[h == 3]]), br=np.vstack([p.br[good], u - p.fr[h == 3]]), S=p.S)
        mu = np.full(len(p.b), np.nan)
        for z in [] if mother else pickle.load(open(f"local/loop20/masses_{k}_0_8_0.pkl", "rb")):
            mu[z["members"]] = mu[z["conj"]] = z["m2"]
        mu = 0 * np.ones(len(mu)) if mother else mu
        assert not np.isnan(mu).any()
        self.hel = p.br[:, 6:].sum(1)
        self.F = np.flatnonzero(self.hel == 6)                               # fields of the good hand
        self.P, self.R, self.mu = p.b[self.F], p.br[self.F], mu[self.F]
        self.at = {int(i): n for n, i in enumerate(self.F)}
        self.w = np.round(72 * self.P).astype(int)
        self.lab = np.round(self.P @ g.all.T).astype(int)
        self.eight = np.abs(self.P @ g.H.T).max(1) > 1e-6
        self.neutral = (np.abs(self.lab) == 0).all(1)
        self.key = {tuple(a) + tuple(b): i for i, (a, b) in enumerate(zip(self.w, self.R, strict=True))}
        self.three = []
        for i, j in itertools.combinations(range(len(self.F)), 2):
            k_ = self.key.get(tuple(-self.w[i] - self.w[j]) + tuple(ONE - self.R[i] - self.R[j]))
            if k_ is not None and k_ > j:
                self.three.append((i, j, k_))

    def name(self, i):
        """multiplet of a field, by its highest weight"""
        l = self.lab[i]
        c, H = tuple(l[:3]), l[5:]
        dim = {(0, 0, 0): "1", (0, 1, 0): "6"}
        q = self.P[i]
        g = self.g
        su4 = np.round(q @ g.all[:3].T).astype(int)
        # label the SU(4) part by its length^2 and triality
        t = (su4 @ np.array([1, 2, 3])) % 4
        a = dim.get(c, {0: "1", 2: "6", 1: "4", 3: "4b"}[int(t)])
        return f"({a},{1 + abs(int(l[3]))},{1 + abs(int(l[4]))}{';8s' if np.any(H) else ''})"


class Full(Pot):
    """V / g^2 as a function of the 318 complex fields, with every sign from the cocycle of the lattice (p; K, r; picture) and the D terms of all the roots"""
    def __init__(self, k, mu=True, mother=False):
        super().__init__(k, mother)
        import cypari2
        from build_nolock import T10
        pari = cypari2.Pari()
        _, _, e6, _c6, r6 = T10.lat()
        S = T10.simple(r6, np.random.default_rng(3).normal(size=6))
        Ci = np.linalg.inv(S @ S.T)
        n = len(self.F)
        X = np.vstack([np.c_[self.w, self.R, np.ones(n, int)], np.c_[np.round(72 * self.s.roots).astype(int), np.zeros((len(self.s.roots), 10), int)]])
        H = pari.mathnf(pari.matrix(*X.shape, [int(z) for z in X.ravel()]).mattranspose())
        m = int(H.matsize()[1])
        Bm = np.array([[float(H[i, j]) for i in range(X.shape[1])] for j in range(m)])
        met = np.zeros((43, 43))
        met[:33, :33], met[33:39, 33:39], met[39:42, 39:42], met[42, 42] = np.eye(33) / 72**2, -Ci / 36, -np.eye(3) / 36, 1
        G = np.round(Bm @ met @ Bm.T).astype(int)
        assert np.abs(Bm @ met @ Bm.T - G).max() < 1e-3 and (np.diag(G) % 2 == 0).all()
        c = np.linalg.solve(Bm @ Bm.T, Bm @ X.T).T
        co = np.round(c).astype(int)
        assert np.abs(co @ Bm - X).max() < 1e-4
        T = np.tril(G, -1) % 2
        self.eps = lambda a, b: 1 - 2 * ((a @ T * b).sum(-1) % 2)
        cf, cr = co[:n], co[n:]
        self.co = cf
        t3 = np.array(self.three, int).reshape(-1, 3)
        self.t3, self.y = t3, self.eps(cf[t3[:, 0]], cf[t3[:, 1]]) * self.eps(cf[t3[:, 0]] + cf[t3[:, 1]], cf[t3[:, 2]])
        half = np.random.default_rng(0).normal(size=33)
        self.E = []
        for a, root in enumerate(self.s.roots):
            if root @ half < 0:
                continue
            w = np.round(72 * root).astype(int)
            e = [(self.key[tuple(self.w[i] + w) + tuple(self.R[i])], i) for i in range(n) if tuple(self.w[i] + w) + tuple(self.R[i]) in self.key]
            if e:
                j, i = np.array(e).T
                self.E.append((j, i, self.eps(np.broadcast_to(cr[a], (len(i), m)), cf[i]), root))
        self.use = self.mu if mu else 0 * self.mu

    def W(self, f):
        t, y = self.t3, self.y
        out = np.zeros(len(f), complex)
        for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            np.add.at(out, t[:, a], y * f[t[:, b]] * f[t[:, c]])
        return out

    def value(self, f, grad=False):
        u = np.abs(f)**2
        d = u @ self.P / 2
        F = self.W(f)
        v = d @ d + (np.abs(F)**2).sum() + self.use @ u
        g = (self.P @ d + self.use) * f                                    # dV / d(conjugate of f)
        t, y = self.t3, self.y
        for a, b, c in itertools.permutations(range(3)):
            np.add.at(g, t[:, a], y * f[t[:, b]].conj() * F[t[:, c]])
        for j, i, e, _r in self.E:
            z = (e * f[j].conj() * f[i]).sum()
            v += abs(z)**2 / 2
            np.add.at(g, j, e * f[i] * z.conjugate() / 2)
            np.add.at(g, i, e * f[j] * z / 2)
        return (v, g) if grad else v

    def hessian(self, f):
        """masses^2 (units g^2) of the 636 real fields at f"""
        n, h = len(f), 1e-5
        H = np.zeros((2 * n, 2 * n))
        for k in range(2 * n):
            e = np.zeros(n, complex)
            e[k % n] = h if k < n else 1j * h
            g = (self.value(f + e, True)[1] - self.value(f - e, True)[1]) / 2 / h
            H[k] = np.r_[g.real, g.imag]
        return (H + H.T) / 2


def signs(k):
    """controls: gauge invariance of the products of three under every root, gradient, V of the string with superpartners not negative"""
    V = Full(k)
    rng = np.random.default_rng(1)
    f = rng.normal(size=len(V.F)) + 1j * rng.normal(size=len(V.F))
    dW, top = V.W(f), 0
    for j, i, e, _r in V.E:
        top = max(top, abs((dW[j] * e * f[i]).sum()) / (np.abs(dW[j] * f[i]).sum()))
    print("roots that move scalars", len(V.E), "| products", len(V.t3), "signs", C(V.y.tolist()), "| change of W under a root, relative, largest", top)
    v, g = V.value(f, True)
    d = rng.normal(size=len(f)) + 1j * rng.normal(size=len(f))
    print("gradient", (V.value(f + 1e-5 * d) - V.value(f - 1e-5 * d)) / 2e-5, 2 * (g.conj() @ d).real)
    x = 0.1
    for j, i, e, _r in V.E[:3]:
        h = f.copy()                                                         # finite rotation by the SU(2) of this root: V must not move
        from scipy.linalg import expm
        M = np.zeros((len(f), len(f)))
        M[j, i] += e
        M[i, j] -= e
        print("finite rotation: V", V.value(h), "->", V.value(expm(x * M) @ h))


def flat(k, path, out):
    """energy of the point at tree level, least over the phases and sizes with D = 0; then its largest part with D = 0 and no product with two fields on (F = 0)"""
    from scipy.optimize import Bounds, LinearConstraint, milp, minimize
    V = Full(k)
    on, br, l = pickle.load(open(path, "rb"))
    a = np.array([V.at[i] for i in on])
    n = len(a)
    V.use = 0 * V.mu
    rng = np.random.default_rng(0)
    best = []
    for _ in range(12):                                                     # sizes^2 free above 0.25 of the largest allowed, 1: F cannot hide by switching a field off
        def fun(x):
            h = np.zeros(len(V.F), complex)
            s = .25 + .75 * np.sin(x[:n])**2
            h[a] = np.sqrt(s) * np.exp(1j * x[n:])
            v, g = V.value(h, True)
            ga = 2 * g[a] * np.exp(-1j * x[n:])
            return v, np.r_[ga.real / 2 / np.sqrt(s) * .75 * np.sin(2 * x[:n]), ga.imag * np.sqrt(s)]
        r = minimize(fun, rng.uniform(0, 6, 2 * n), jac=True, method="L-BFGS-B", options=dict(maxiter=5000))
        best.append(r.fun)
    print(path, "| tree-level V / g^2 with all", n, "values^2 between 0.25 and 1 (times t^2 if they are between 0.25 t and t): least of 12 searches", np.sort(best)[:4].round(4))
    pr = [(i, j) for t in V.three for i, j in itertools.combinations(t, 2) if i in a and j in a]
    pos = {int(z): q for q, z in enumerate(a)}
    A = np.zeros((len(pr), 2 * n))
    for q, (i, j) in enumerate(pr):
        A[q, n + pos[i]] = A[q, n + pos[j]] = 1
    con = [LinearConstraint(np.c_[V.P[a].T, np.zeros((33, n))], -1e-9, 1e-9), LinearConstraint(np.c_[np.eye(n), -np.eye(n)], -np.inf, 0), LinearConstraint(np.c_[np.eye(n), -.02 * np.eye(n)], 0, np.inf)]
    con += [LinearConstraint(A, -np.inf, 1)] if pr else []
    r = milp(-np.r_[np.zeros(n), np.ones(n)], constraints=con, integrality=np.r_[np.zeros(n), np.ones(n)], bounds=Bounds(0, 1), options=dict(time_limit=60))
    y = r.x[n:] > .5
    on2 = [int(i) for i in np.array(on)[y]]
    rank = lambda o: np.linalg.matrix_rank(V.p.b[o], tol=1e-6)
    mu = V.mu[a][y]
    w = linprog(mu, A_eq=np.vstack([V.P[a][y].T, np.ones(y.sum())]), b_eq=np.r_[np.zeros(33), 1], method="highs")
    print("pairs of fields on inside a product", len(pr), "| largest part with D = 0 and F = 0:", len(on2), "rank", rank(on), "->", rank(on2), "| mean mu", mu.mean().round(4), "least slope", round(w.fun, 4), on2)
    roots = lambda o: int((np.abs(V.s.roots @ V.p.b[np.r_[o, br]].T).max(1) < 1e-6).sum())
    print("roots left with the breakers", roots(on), "->", roots(on2), "| roots without them", int((np.abs(V.s.roots @ V.p.b[on].T).max(1) < 1e-6).sum()), int((np.abs(V.s.roots @ V.p.b[on2].T).max(1) < 1e-6).sum()))
    pickle.dump((on2, br, l), open(out, "wb"))


def settle(V, a, x, wall=0., total=None, tries=4000):
    """minimum of V on the fields a, from x; total: sum of u kept near 1 by a penalty; wall: u of each field pushed back above WALL (stands for the higher orders)"""
    from scipy.optimize import minimize
    n = len(a)

    def fun(z):
        h = np.zeros(len(V.F), complex)
        h[a] = z[:n] + 1j * z[n:]
        v, g = V.value(h, True)
        g = g[a]
        u = np.abs(h[a])**2
        if total:
            v += (u.sum() - total)**2
            g = g + 2 * (u.sum() - total) * h[a]
        if wall:
            o = np.maximum(u - wall, 0)
            v += 5 * (o**2).sum()
            g = g + 10 * o * h[a]
        return v, 2 * np.r_[g.real, g.imag]
    r = minimize(fun, x, jac=True, method="L-BFGS-B", options=dict(maxiter=tries, maxfun=2 * tries, ftol=1e-16, gtol=1e-11))
    h = np.zeros(len(V.F), complex)
    h[a] = r.x[:n] + 1j * r.x[n:]
    return h, r.fun


def zero(k, path, out, tries="40"):
    """points with D = 0 and F = 0, cancellations between products included, on the fields of PATH: all tree-level zeros found from random starts with sum u = 1, and the rank of the charges they break"""
    V = Full(k)
    V.use = 0 * V.mu
    on, br, l = pickle.load(open(path, "rb"))
    a, rng, seen = np.array([V.at[i] for i in on]), np.random.default_rng(5), {}
    for _ in range(int(tries)):
        h, v = settle(V, a, rng.normal(size=2 * len(a)) * .2, total=1.)
        u = np.abs(h)**2
        s = tuple(int(V.F[i]) for i in np.flatnonzero(u > 1e-5))
        rk = np.linalg.matrix_rank(V.p.b[list(s)], tol=1e-6) if s else 0
        if v < 1e-9 and (s not in seen or seen[s][1] > V.mu @ u):
            seen[s] = rk, float(V.mu @ u), h
    print(path, "| fields", len(a), "rank", np.linalg.matrix_rank(V.P[a], tol=1e-6), "| different zeros", len(seen), "of", tries, "| ranks", C(z[0] for z in seen.values()))
    for s, (rk, sl, _h) in sorted(seen.items(), key=lambda z: (-z[1][0], z[1][1]))[:6]:
        print("   rank", rk, "slope", round(sl, 4), "fields", len(s), s)
    pickle.dump((seen, br, l), open(out, "wb"))


def left(k, path, out):
    """what each zero of zero() leaves with the breakers of the point: rank of everything broken (22 = no force too many), roots (64 = ours and SU(8)); the best one goes to OUT as a point"""
    V = Full(k)
    seen, br, l = pickle.load(open(path, "rb"))
    base = np.vstack([V.p.S, V.g.H])
    best = None
    for s, (rk, sl, _h) in sorted(seen.items(), key=lambda z: (-z[1][0], z[1][1]))[:12]:
        o = np.r_[list(s), br].astype(int)
        r = np.linalg.matrix_rank(np.vstack([base, V.p.b[o]]), tol=1e-6)
        n = int((np.abs(V.s.roots @ V.p.b[o].T).max(1) < 1e-6).sum())
        print("   fields", len(s), "rank alone", rk, "| with ours and breakers", r, "of 22 | roots left", n, "| slope", round(sl, 4))
        if r == 22 and n == 64 and best is None:
            best = s
    if best:
        pickle.dump((list(best), br, l), open(out, "wb"))
        print("   kept", best)


def sharp(k, path, s=None):
    """the zero kept by left() refined by Newton (least squares on D, off-diagonal D and F), products that join a field on with a breaker, and the least slope on the same set of zeros"""
    V = Full(k)
    seen, br, _l = pickle.load(open(path, "rb"))
    base = np.vstack([V.p.S, V.g.H])
    full = [z for z in seen if np.linalg.matrix_rank(np.vstack([base, V.p.b[np.r_[list(z), br].astype(int)]]), tol=1e-6) == 22]
    s = sorted(full, key=lambda z: (-seen[z][0], seen[z][1]))[int(s or 0)]
    h = seen[s][2].copy()
    a = np.array([V.at[i] for i in s])
    h[np.setdiff1d(np.arange(len(h)), a)] = 0
    n, N = len(a), len(h)

    def parts(h):
        u = np.abs(h)**2
        rows = [u @ V.P / 2, V.W(h).real, V.W(h).imag]
        for j, i, e, _r in V.E:
            z = (e * h[j].conj() * h[i]).sum()
            rows.append([z.real, z.imag])
        return np.concatenate(rows)

    def jac(h):
        J = []
        for q in range(2 * n):
            d = np.zeros(N, complex)
            d[a[q % n]] = 1 if q < n else 1j
            J.append((parts(h + 1e-6 * d) - parts(h - 1e-6 * d)) / 2e-6)
        return np.array(J).T
    for _ in range(12):
        r = parts(h)
        x = np.linalg.lstsq(jac(h), -r, rcond=1e-9)[0]
        h[a] += x[:n] + 1j * x[n:]
        if np.abs(r).max() < 1e-15:
            break
    u = np.abs(h)**2
    print("zero", s[:3], "...", n, "fields: largest D or F", f"{np.abs(parts(h)).max():.1e}", "| values^2 (sum", u.sum().round(3), ")", {int(V.F[i]): round(float(u[i] / u.sum()), 4) for i in a}, "| slope", round(float(V.mu @ u / u.sum()), 4))
    b = {V.at[i] for i in br}
    print("products of a field on with a breaker:", [tuple(int(V.F[i]) for i in t) for t in V.three if len(set(t) & b) == 1 and len(set(t) & set(a.tolist())) >= 1][:12], "| two breakers", [tuple(int(V.F[i]) for i in t) for t in V.three if len(set(t) & b) >= 2])
    al = np.array([V.at[i] for z in seen for i in z])
    al = np.unique(al)
    rng, best = np.random.default_rng(2), []
    for big in (1, 30, 1000):
        V.use = V.mu / big
        x0 = [np.r_[h[al].real, h[al].imag]] if big == 1 else [np.r_[z[0][al].real, z[0][al].imag] for z in best[-6:]]
        new = []
        for x in x0 + ([rng.normal(size=2 * len(al)) * .15 for _ in range(11)] if big == 1 else []):
            new.append(settle(V, al, x, total=1.))
        best = sorted(new, key=lambda z: -z[1])
    V.use = 0 * V.mu
    for f_, _v in best[::-1][:4]:
        w = np.abs(f_)**2
        o = [int(V.F[i]) for i in np.flatnonzero(w > 1e-4 * w.sum())]
        print("   least slope on the zeros:", round(float(V.mu @ w / w.sum()), 4), "tree part", f"{V.value(f_):.1e}", "fields", len(o), "rank", np.linalg.matrix_rank(np.vstack([base, V.p.b[np.r_[o, br].astype(int)]]), tol=1e-6), {int(V.F[i]): round(float(w[i]), 2) for i in np.flatnonzero(w > .01)})


def bottom(k, wall="0.1", tries="6", which="all", seed="0", show="2"):
    """least V with all the fields free, charged ones too; WHICH: all, neutral, or the file of a point (its fields only).  WALL: size u where the higher orders are supposed to stop the directions that run.  What is on, what forces are left, masses of the others"""
    V = Full(k)
    n, rng, wall = len(V.F), np.random.default_rng(int(seed)), float(wall)
    a, runs = np.arange(n) if which == "all" else np.flatnonzero(V.neutral) if which == "neutral" else np.array([V.at[i] for i in pickle.load(open(which, "rb"))[0]]), []
    for _ in range(int(tries)):
        runs.append(settle(V, a, rng.normal(size=2 * len(a)) * .05, wall=wall, tries=3000))
    runs.sort(key=lambda z: z[1])
    names = [V.name(i) for i in range(n)]
    print("string", k, "fields", which, len(a), "wall", wall, "| V / g^2 of the searches", [round(z[1], 5) for z in runs])
    for h, v in runs[:int(show)]:
        u = np.abs(h)**2
        o = np.flatnonzero(u > 1e-4)
        Q = V.P[o]
        cart = 22 - np.linalg.matrix_rank(Q, tol=1e-6)
        print("  V", round(v, 5), "| sum of u by kind", {m: round(float(s), 3) for m, s in sorted({m: u[[i for i in range(n) if names[i] == m]].sum() for m in set(names)}.items(), key=lambda z: -z[1]) if s > 1e-4}, "| fields above 1e-4:", len(o), "| Cartan left at least", cart, "| roots that keep every value", int((np.abs(V.s.roots @ Q.T).max(1) < 1e-6).sum()), "| sum mu u", round(float(V.mu @ u), 4))
        big = sorted(o, key=lambda i: -u[i])[:14]
        print("    largest", [(int(V.F[i]), names[i], round(float(u[i]), 3)) for i in big])
        d = u @ V.P / 2
        # weak force, SU(4), SU(2)R, SU(8): a root vector is massless if it moves no value
        for nm, R_ in (("SU(4)", V.g.all[:3]), ("SU(2)L", V.g.all[3:4]), ("SU(2)R", V.g.all[4:5])):
            m2 = [float(((V.P[o] @ r)**2 * u[o]).sum() / 2) for r in R_]
            print("    ", nm, "mass^2 / g^2 of its Cartan vectors from the values:", np.round(m2, 4).tolist())
        H = V.hessian(h)
        w, X = np.linalg.eigh(H)
        own = np.array(names)
        kind = [C({m: round(float((X[:, q]**2 * np.r_[own == m, own == m]).sum()), 2) for m in set(names)}).most_common(1)[0] for q in range(len(w))]
        print("     masses^2 (g^2 M_s^2, walls not counted): least of each kind", {m: round(float(min(w[q] for q in range(len(w)) if kind[q][0] == m)), 4) for m in sorted({z[0] for z in kind})}, "| negative", C(kind[q][0] for q in np.flatnonzero(w < -1e-3)), "| shift p.d at most", round(float(np.abs(V.P @ d).max()), 4))
    pickle.dump(runs, open(f"local/pot20/bottom_{k}_{wall}_{len(a)}.pkl", "wb"))


def held(k, path, zero_file="none"):
    """charged scalars at a point: which pairs get a mass from products of the fields on (up to four of them), and the best least mass^2 that free D shifts can give to the kind, and to those without partner; dual = the D = 0 direction that forbids more"""
    from build_loop20_forces import Hol
    V = Pot(k)
    on, br, _l = pickle.load(open(path, "rb"))
    O = Hol(V.p.b[on], V.p.br[on], 4)
    hi = (V.P @ V.g.all.T > -1e-6).all(1)
    rest = V.P - V.P @ V.g.span.T @ V.g.span if V.g.span.shape[0] == 33 and V.g.span.shape[1] != 33 else V.P - V.P @ np.linalg.pinv(V.g.all) @ V.g.all
    names = np.array([V.name(i) for i in range(len(V.F))])
    print("string", k, path, len(on), "fields on")

    def best(idx):
        comp = [j for i in idx for j in np.flatnonzero((np.abs(rest - rest[i]).max(1) < 1e-6) & (V.R == V.R[i]).all(1) & (names == names[i]))]
        m = len(comp)
        r = linprog(np.r_[np.zeros(33), -1], A_ub=np.c_[-V.P[comp], np.ones(m)], b_ub=V.mu[comp], bounds=[(None, None)] * 33 + [(None, 1)], method="highs")
        return None if r.x is None else round(-r.fun, 4)
    for A, B_ in (("(1,2,2)", "(1,2,2)"), ("(6,1,1)", "(6,1,1)"), ("(4,2,1)", "(4b,2,1)"), ("(4,1,2)", "(4b,1,2)")):
        I, J = [np.flatnonzero(hi & (names == n)) for n in (A, B_)]
        T = np.full((len(I), len(J)), 9)
        for x, i in enumerate(I):
            for y, j in enumerate(J):
                # component of j opposite to i under our forces
                c = np.flatnonzero((np.abs(rest - rest[j]).max(1) < 1e-6) & (V.R == V.R[j]).all(1) & (np.abs((V.P + V.P[i]) @ V.g.all.T).max(1) < 1e-6))
                if len(c):
                    T[x, y] = O.least(-(V.P[i] + V.P[c[0]]), -(V.R[i] + V.R[c[0]] - ONE))
        lone = [int(i) for x, i in enumerate(I) if (T[x] == 9).all()] + ([int(j) for y, j in enumerate(J) if (T[:, y] == 9).all()] if A != B_ else [])
        every = list(I) + ([] if A == B_ else list(J))
        from scipy.optimize import linear_sum_assignment
        x, y = linear_sum_assignment(T)
        print("  ", A, B_, "fields", [(int(V.F[i]), round(V.mu[i], 4)) for i in every], "| orders of the products that join them", T.tolist(), "| pairs joined", int((T[x, y] < 9).sum()) // (2 if A == B_ else 1), "without any product", [int(V.F[i]) for i in lone])
        print("       best least mass^2 with free D shifts: all", best(every), "| those without partner", best(lone) if lone else "-")
    al = [i for n in ("(1,2,2)",) for i in np.flatnonzero(hi & (names == n))]
    q = np.flatnonzero(names == "(1,2,2)")
    r = linprog(V.mu[q], A_eq=np.vstack([V.P[q].T, np.ones(len(q))]), b_eq=np.r_[np.zeros(33), 1], method="highs")
    print("   D = 0 directions with Higgs only: slope", None if r.x is None else [round(r.fun, 4), round(-linprog(-V.mu[q], A_eq=np.vstack([V.P[q].T, np.ones(len(q))]), b_eq=np.r_[np.zeros(33), 1], method="highs").fun, 4)], len(al), "doublet pairs")


def rays(P, mu, names, cap=1.):
    """flat directions D = 0: the one of least slope for each field, normalised to sum u = 1"""
    n, out = len(mu), {}
    for i in range(n):
        r = linprog(mu, A_eq=np.vstack([P.T, np.ones(n)]), b_eq=np.r_[np.zeros(P.shape[1]), 1], bounds=[(1e-3 if j == i else 0, None) for j in range(n)], method="highs")
        out[names[i]] = None if r.x is None else round(float(r.fun), 4)
    return out


def facts(k, path):
    V = Pot(k)
    print("scalars", len(V.p.b), "of each hand", C(V.hel.tolist()), "fields", len(V.F), "neutral", V.neutral.sum())
    sid = np.flatnonzero(np.abs(V.p.b @ V.g.H.T).max(1) > 1e-6)
    print("scalars that feel SU(8):", C((int(V.hel[i]), round(float((V.p.b[i] @ V.g.H.T @ np.linalg.pinv(V.g.H @ V.g.H.T)) @ (V.g.H @ V.p.b[i])), 3)) for i in sid), "hand of 67, 70, 78, 87:", V.hel[[67, 70, 78, 87]].tolist() if int(k) == 10 else "")
    print("products of three fields:", len(V.three), "| by kind", C(tuple(sorted(V.name(i) for i in t)) for t in V.three).most_common(30))
    on, br, _l = pickle.load(open(path, "rb"))
    a, b = [V.at[i] for i in on], [V.at[i] for i in br]
    print("point", path, len(a), "values", len(b), "breakers")
    print("F terms inside the point: products with two fields on", [(tuple(int(V.F[i]) for i in t), sum(i in a for i in t)) for t in V.three if sum(i in a + b for i in t) >= 2])
    P, mu = V.P[a], V.mu[a]
    n = len(a)
    even = linprog(np.r_[np.zeros(n), -1], A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), A_eq=np.vstack([np.c_[P.T, np.zeros(33)], np.r_[np.ones(n), 0]]), b_eq=np.r_[np.zeros(33), 1], method="highs")
    print("most even values: least u / sum", round(even.x[-1], 4), "slope sum mu u / sum u", round(float(mu @ even.x[:-1]), 4), "| least and largest slope over D = 0", *[round(s * linprog(s * mu, A_eq=np.vstack([P.T, np.ones(n)]), b_eq=np.r_[np.zeros(33), 1], method="highs").fun, 4) for s in (1, -1)])
    r = rays(P, mu, [int(i) for i in on])
    print("least slope of a D = 0 direction that has each field on (0.001 at least):", r)
    N = np.flatnonzero(V.neutral)
    left = list(N)
    print("all neutral fields:", len(N), "negative", int((V.mu[N] < 0).sum()))
    # take the negative flat directions one after another
    while True:
        r = linprog(V.mu[left], A_eq=np.vstack([V.P[left].T, np.ones(len(left))]), b_eq=np.r_[np.zeros(33), 1], method="highs")
        if r.x is None or r.fun > 0:
            print("   no other negative D = 0 direction among the", len(left), "left; least slope", None if r.x is None else round(r.fun, 4))
            break
        z = [left[i] for i in np.flatnonzero(r.x > 1e-9)]
        print("   D = 0 direction with slope", round(r.fun, 4), "fields", [(int(V.F[i]), round(V.mu[i], 4)) for i in z], "u", r.x[r.x > 1e-9].round(3).tolist(), "| right", V.R[z][:, 6:].tolist(), "F inside", [t for t in V.three if sum(i in z for i in t) >= 2])
        left.remove(z[int(np.argmin(V.mu[z]))])
    everything = linprog(V.mu, A_eq=np.vstack([V.P.T, np.ones(len(V.mu))]), b_eq=np.r_[np.zeros(33), 1], method="highs")
    z = np.flatnonzero(everything.x > 1e-9)
    print("all fields, charged too: least slope", round(everything.fun, 4), [(int(V.F[i]), V.name(i), round(V.mu[i], 4)) for i in z])


if __name__ == "__main__":
    dict(facts=facts, held=held, bottom=bottom, sharp=sharp, left=left, zero=zero, flat=flat, signs=signs)[sys.argv[1]](*sys.argv[2:])
