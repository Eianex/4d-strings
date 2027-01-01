# ruff: noqa: E501, E731, E741, N803, N806
"""build-base: the string 10:19 followed to its own vacuum (report build-base.md).  Run from the root; needs local/nolock/good*.pkl and build_choose.py, build_eleven.py, build_loop20.py of branch build-nosusytop on the path

halves, half_order K:NUM MOST  : masses of the half charges (fields with SU(8)) from neutral scalars and the 28: least order, which fields
first, stairs K:NUM            : steepest direction, cost of the 28; direction after direction (too optimistic: F terms can cancel)
rest K:NUM SIZES TRIES CAP     : energy followed down with the first pairs held; orientation of the breaker of the right-handed force
state K:NUM FILE               : negative directions at a point of build_eleven follow
orient                         : energy of the two orientations of the breaker, symbolic
align, sextets                 : products breaker.breaker.sextet in the best strings, in all the stored ones
deep K:NUM TOP                 : orders of those products in 10:19 and of the products of the first pairs
forces K:NUM SETS              : pairs that the fields on make heavy, and the miss
The positions 105-108 (first pairs) are those of 10:19.
"""
import collections
import itertools
import sys

import numpy as np

C = collections.Counter


def halves(nm="10:19", most="4"):
    import build_choose as B
    from build_nolock import Gate, Orders
    s, p = B.place(*nm.split(":"))
    g = Gate(p, 2).order()
    eight = np.abs(p.b @ g.H.T).max(1) > 1e-6
    vis = (np.abs(p.b @ np.vstack([g.C, g.L, g.R]).T).max(1) < 1e-6)
    h = p.br[:, 6:].sum(1)
    non = (p.lb == 0).all(1)                                                 # also the neutral member of the (4,1,2) that break the right-handed force
    F = [(g.name(lab), i, v) for lab, i, v in g.M if any(lab[5:])]
    for what, ok in (("neutral under SU(4) x SU(2) x SU(2)", vis), ("with the right-handed breakers", non)):
        for hand in (6, -6, 0):
            w = (h == hand) if hand else (h != 0)
            on = np.flatnonzero(ok & w)
            O = Orders(p.b[on], p.br[on], int(most))
            O.PP = [set(x.tolist()) for x in O.P]
            # Orders adds the conjugates; to keep one hand only, its sets of one and two are built again
            if hand:
                with np.errstate(over="ignore"):
                    U = np.c_[O.left(p.b[on]), p.br[on] @ O.q]
                    O.S = {1: U, 2: np.unique((U[:, None] + U[None]).reshape(-1, 2), axis=0)}
                    O.at = {n: collections.defaultdict(set) for n in (1, 2)}
                    for n in (1, 2):
                        for a, b in O.S[n].tolist():
                            O.at[n][a].add(b)
            out = {}
            for (a, ia, va), (b, ib, vb) in itertools.combinations_with_replacement(F, 2):
                # every pair of weights with our charges cancelled
                best = 9
                T = p.f[va][:, None] + p.f[vb][None]
                good = np.argwhere(np.abs(T @ np.vstack([g.C, g.L, g.R]).T).max(2) < 1e-6)
                seen = set()
                for x, y in good:
                    t = T[x, y]
                    lab = tuple(sorted(np.round(t @ np.linalg.pinv(g.H) @ g.H * 72).astype(int).tolist()))
                    if lab in seen:
                        continue
                    seen.add(lab)
                    best = min(best, O.least(t, p.fr[ia] + p.fr[ib]))
                out.setdefault((a, b), []).append((int(ia), int(ib), best))
            print(nm, what, "| scalars of hand", hand or "both", len(on), "with SU(8)", int(eight[on].sum()))
            for k, v in out.items():
                print("    ", *k, "number of scalars in the product (9: none up to", most + "):", [z[2] for z in v])
        sys.stdout.flush()


class Str:
    """string with its ordinary scalars of hand 6, masses by the rule (or exact ones if stored in local/loop20)"""
    def __init__(self, nm):
        import build_eleven as E
        from build_nolock import Gate
        self.V, self.Q, self.m, self.exact = E.anyfull(*nm.split(":"))
        self.p = self.V.p
        self.g = Gate(self.p, 2).order()
        b = self.V.P
        self.S = np.round(2 * b @ np.array(self.p.S).T).astype(int)
        self.lab = np.round(b @ self.g.all.T).astype(int)
        self.names = np.array([self.name(i) for i in range(len(b))])

    def name(self, i):
        """name of the multiplet, from the lengths of its parts"""
        g, q = self.g, self.V.P[i]
        part = lambda r: float((q @ np.linalg.pinv(r) @ r) @ q)
        c = round(part(g.C), 2)
        a = {0: "1", 1: "6"}.get(c) or ("4" if (self.lab[i][:3] @ np.array([1, 2, 3])) % 4 == 1 else "4b")
        return f"({a},{1 + abs(int(self.lab[i][3]))},{1 + abs(int(self.lab[i][4]))}{';28' if part(g.H) > .1 else ''})"


def first(nm="10:19"):
    """the steepest direction, what it leaves, the D terms it fixes and the effective masses of everything else; cost of the 28; companions of the 28 in the masses of the doublets"""
    import build_choose as B
    from scipy.optimize import linprog
    T = Str(nm)
    V, n = T.V, len(T.V.F)
    N = np.flatnonzero(V.neutral)
    print(nm, "ordinary scalars", n, "neutral", len(N), "masses", "exact" if T.exact else "by the rule")
    d = B.least(T.Q, np.where(T.Q.hand == 6, T.m, np.nan), np.flatnonzero(T.Q.hand == 6)[[i for i in range(n)]] if 0 else T.Q.conj[V.F], 400)
    back = {int(T.Q.conj[j]): i for i, j in enumerate(V.F)}
    on = [back[int(i)] for i, x in zip(d.at, d.x, strict=True) if x > 1e-9]
    u = [round(float(x), 3) for x in d.x if x > 1e-9]
    print("  steepest", [(i, T.names[i], round(float(V.mu[i]), 4), x) for i, x in zip(on, u, strict=True)], "mean", round(float(d.fun), 4))
    for i in on:
        print("    charges under the other forces:", {f"{a}@{w}{k}": np.round(r @ V.P[i], 2).tolist() for k, (a, r, w) in enumerate(V.s.G) if np.abs(r @ V.P[i]).max() > 1e-6})
    e8 = np.array([x.endswith(";28)") for x in T.names])
    al = np.flatnonzero(V.neutral | e8)
    for share in (0, .05, .1, .2, .4):
        r = linprog(V.mu[al], A_eq=np.vstack([V.P[al].T, np.ones(len(al)), e8[al] * 1.]), b_eq=np.r_[np.zeros(33), 1, share], bounds=(0, None), method="highs")
        print("  share of the 28", share, "least mean mass^2 with D = 0 (products of three not looked at)", None if r.x is None else round(float(r.fun), 4), [] if r.x is None else [(int(i), T.names[i], round(float(V.mu[i]), 4), round(float(x), 3)) for i, x in zip(al, r.x, strict=True) if x > 1e-9 and not e8[i]])



def charge(T):
    """colour triality with sign, weak doublet, electric charge x 6 of every ordinary scalar"""
    a, b, x, c = T.p.S
    col = (2 * a + b) / 3, (a + 2 * b) / 3
    y = x - (x @ a) * col[0] - (x @ b) * col[1] - (x @ c) * c / 2
    l = np.round(T.V.P @ np.array([a, b, c]).T).astype(int)
    q = np.round(6 * T.V.P @ y).astype(int)
    return np.c_[(l[:, 0] - l[:, 1]) % 3, np.abs(l[:, 2]), q, (l[:, :2] != 0).any(1)]


def state(nm, path, show="1"):
    """a point of build_eleven follow: fields on, and every negative direction of the energy of the ordinary scalars there, by charges"""
    import pickle
    T = Str(nm)
    V, n = T.V, len(T.V.F)
    f, t, _z = pickle.load(open(path, "rb"))
    u = np.abs(f)**2
    q = charge(T)
    print(path, "| on:")
    for i in np.argsort(-u):
        if u[i] > 1e-3 * u.sum():
            print("    ", int(i), T.names[i], "6Y", int(q[i, 2]), "mass^2", round(float(V.mu[i]), 4), "phi^2", round(float(u[i]), 4))
    d = u @ V.P / 2
    print("   sizes of D terms along every field: from", round(float((V.P @ d).min()), 4), "to", round(float((V.P @ d).max()), 4), "| division", round(float(np.sum(t)), 4))
    w, v = np.linalg.eigh(V.hessian(f))
    k = np.flatnonzero(w < -1e-4)
    out = C()
    for j in k:
        s = v[:n, j]**2 + v[n:, j]**2
        by = collections.defaultdict(float)
        for i in range(n):
            by[T.names[i], "colour" if q[i, 3] else "", "weak" if q[i, 1] else "", abs(int(q[i, 2]))] += s[i]
        out[max(by, key=by.get), round(float(w[j]), 3)] += 1
    for z, m in sorted(out.items(), key=lambda x: x[0][1]):
        print("     negative", z[1], "x", m, *z[0])



def stairs(nm="10:19", sets="neutral,all", steps="6"):
    """direction after direction: the steepest one is switched on, every field with a product of three with it becomes heavy and leaves, and the next steepest is looked for among the others"""
    import build_choose as B
    T = Str(nm)
    V, n = T.V, len(T.V.F)
    q = charge(T)
    up, back = T.Q.conj[V.F], {int(T.Q.conj[j]): i for i, j in enumerate(V.F)}
    for what in sets.split(","):
        free = V.neutral.copy() if what == "neutral" else np.ones(n, bool) if what == "all" else ~q[:, 1].astype(bool)
        on = []
        print(nm, what)
        for _ in range(int(steps)):
            d = B.least(T.Q, np.where(T.Q.hand == 6, T.m, np.nan), up[np.flatnonzero(free)], 60)
            if d is None or d.fun > -1e-6:
                print("   no more falling directions", None if d is None else round(float(d.fun), 4))
                break
            new = [(back[int(i)], float(x)) for i, x in zip(d.at, d.x, strict=True) if x > 1e-9]
            on += [i for i, _ in new]
            heavy = {i for t in V.three for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) for i in (t[b], t[c]) if t[a] in on}
            kept = V.s.roots[(np.abs(V.s.roots @ V.P[on].T) < 1e-6).all(1)]
            o = np.round(2 * kept @ np.array(T.p.S).T).astype(int)
            print("   mean", round(float(d.fun), 4), [(i, T.names[i], int(q[i, 2]), "colour" if q[i, 3] else "", round(float(V.mu[i]), 4), round(x, 2)) for i, x in new], "| roots left: colour", int((o[:, :2].any(1) & ~o[:, 3].astype(bool)).sum()), "weak", int((o[:, 3] != 0).sum()), "| heavy", len(heavy), flush=True)
            free &= ~np.isin(np.arange(n), list(heavy | set(on)))



def align(*names):
    """fields (4,1,2), (4b,1,2) that can break the right-handed force: mass, and the products of three breaker.breaker.(6,1,1), the only ones of first order that make the orientation that breaks colour dearer"""
    from scipy.sparse.csgraph import connected_components
    for nm in names:
        T = Str(nm)
        V = T.V
        j = T.Q.conj[V.F]
        comp = connected_components(T.Q.root)[1][j]
        tr = collections.defaultdict(C)
        for t in V.three:
            k = [T.names[i] for i in t]
            b = [i for i, x in zip(t, k, strict=True) if x in ("(4,1,2)", "(4b,1,2)")]
            if len(b) == 2 and "(6,1,1)" in k:
                tr[comp[b[0]]][comp[b[1]]] += 1
                if comp[b[0]] != comp[b[1]]:
                    tr[comp[b[1]]][comp[b[0]]] += 1
        out = []
        for c in sorted(set(comp), key=lambda c: V.mu[np.flatnonzero(comp == c)[0]]):
            v = np.flatnonzero(comp == c)
            if T.names[v[0]] in ("(4,1,2)", "(4b,1,2)"):
                out.append((T.names[v[0]], round(float(V.mu[v[0]]), 4), "copies joined by a hidden force", len(v) // 8, "products with a sextet: with itself", tr[c][c], "with others", sum(m for e, m in tr[c].items() if e != c)))
        print(nm, "sextets", sorted({(int(comp[i]), round(float(V.mu[i]), 4)) for i in range(len(V.F)) if T.names[i] == "(6,1,1)"}))
        for o in out:
            print("    ", *o, flush=True)


class Fast:
    """build_eleven.Right as an integer programme: any order in milliseconds"""
    def __init__(self):
        import build_eleven as E
        self.R = E.Right(3)
        self.memo = {}

    def ok(self, r, n):
        from scipy.optimize import Bounds, LinearConstraint, milp
        x = tuple(int(v) for v in r - self.R.one)
        if (x, n) not in self.memo:
            c = self.R.c
            z = milp(np.zeros(len(c)), constraints=LinearConstraint(np.vstack([c.T, np.ones(len(c))]), np.r_[x, n - 3], np.r_[x, n - 3]), integrality=np.ones(len(c)), bounds=Bounds(0, n - 3))
            self.memo[x, n] = z.status == 0
        return self.memo[x, n]


def least_product(V, R, ask, neutral, top, sizes=None):
    """shortest product of the fields ASK (positions) with the fields NEUTRAL allowed by all charges and right labels: integer programme over powers and picture changes together; returns order and powers, or None up to order TOP"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    c, m, k = R.R.c, len(neutral), len(ask)
    w, r = V.w[ask].sum(0), V.R[ask].sum(0) - R.R.one
    A = np.zeros((33 + 9 + 1, m + len(c)))
    A[:33, :m], A[33:42, :m], A[33:42, m:] = V.w[neutral].T, V.R[neutral].T, -c.T
    A[42, :m], A[42, m:] = 1, -1                                             # order - 3 picture changes
    b = np.r_[-w, -r, 3 - k]
    z = milp(np.r_[np.ones(m), np.zeros(len(c))], constraints=[LinearConstraint(A, b, b), LinearConstraint(np.r_[np.ones(m), np.zeros(len(c))], 0, top - k)], integrality=np.ones(m + len(c)), bounds=Bounds(0, top), options=dict(time_limit=8))
    if z.x is None:
        return None if z.status == 2 else "clock"
    n = np.round(z.x[:m]).astype(int)
    return k + int(n.sum()), {int(neutral[i]): int(n[i]) for i in np.flatnonzero(n)}


def deep(nm="10:19", top="16"):
    """with the integer programme: products breaker.breaker.(6,1,1) with any neutral fields; products of the pairs that fall first alone, and with one or two other neutral fields"""
    T = Str(nm)
    V, R = T.V, Fast()
    on, N = np.array([105, 106, 107, 108]), np.flatnonzero(V.neutral)
    b, s6 = np.flatnonzero(T.names == "(4,1,2)"), np.flatnonzero(T.names == "(6,1,1)")
    for what, al in (("the four that fall first", on), ("all the neutral ones", N)):
        out = C()
        for i, j in itertools.combinations(b, 2):
            for l in s6:
                if not np.abs(V.p.S @ (V.P[i] + V.P[j] + V.P[l])).max() > 1e-6:
                    z = least_product(V, R, [i, j, l], al, int(top))
                    out[round(float(V.mu[l]), 4), str(z)] += 1
        print(nm, "breaker breaker sextet with", what, dict(out), flush=True)
    print("   the pairs alone:", {2 * k: [R.ok(a * (V.R[105] + V.R[108]) + (k - a) * (V.R[106] + V.R[107]), 2 * k) for a in range(k + 1)] for k in range(2, 9)}, flush=True)
    out = []
    for i in range(len(V.F)):
        if i not in on:
            z = least_product(V, R, [i], on, int(top))
            if z:
                out.append((z, i, T.names[i], round(float(V.mu[i]), 4)))
    print("   one other field times the four:", sorted(out, key=str)[:12])



def orient():
    """tree energy of one breaker M (4 x 2) alone, with D terms of SU(4) x SU(2)_R and a product with a sextet of strength y (in units of g): orientations of rank one and two, and the mass of the second column at the minimum of rank one"""
    import sympy as sp
    u, v, m, y = sp.symbols("u v m y", positive=True)                       # squares of the two singular values; energy / g^2, mass^2 = -m
    V = -m * (u + v) + sp.Rational(1, 2) * ((u**2 + v**2) - sp.Rational(3, 8) * (u + v)**2) + y**2 * u * v
    one = sp.solve(sp.diff(V.subs(v, 0), u), u)[0]
    two = sp.solve(sp.diff(V.subs(v, u), u), u)[0]
    print("rank one: size", one, "energy", sp.simplify(V.subs({v: 0, u: one})), "| rank two: size of each", sp.simplify(two), "energy", sp.factor(sp.simplify(V.subs({v: two, u: two}))))
    print("mass^2 of the second column where rank one stops, over g^2 u:", sp.simplify(sp.diff(V, v).subs({v: 0, m: sp.solve(sp.diff(V.subs(v, 0), u), m)[0]}) / u))


def rest(nm="10:19", sizes="0,0.1,0.4", tries="3", cap="0.05"):
    """the pairs that fall first held at a total size, every other scalar free up to a sum of phi^2 CAP: neutral ones; with colour but no doublets; all"""
    from build_eleven import labels, moved
    from scipy.optimize import minimize
    T = Str(nm)
    V, n, lab, q = T.V, len(T.V.F), labels(T.V), charge(T)
    pair = np.array([105, 106, 107, 108])
    row = {x: i for i, x in enumerate(sorted({tuple(np.round(T.g.C @ V.P[x]).astype(int).tolist()) for x in np.flatnonzero(T.names == "(4,1,2)")}))}
    print(nm, "masses", "exact" if T.exact else "by the rule")
    for s in map(float, sizes.split(",")):
        for what, free in (("neutral", V.neutral), ("with colour, no doublets", q[:, 1] == 0), ("all", np.ones(n, bool))):
            a = np.setdiff1d(np.flatnonzero(free), pair)
            best = None
            for sd in range(int(tries)):
                rng = np.random.default_rng(sd)
                h0 = np.zeros(n, complex)
                h0[pair] = np.sqrt(s / 4)

                def fun(x, a=a, h0=h0):
                    h = h0.copy()
                    h[a] = x[:len(a)] + 1j * x[len(a):]
                    v, g = V.value(h, True)
                    o = max((np.abs(h[a])**2).sum() - float(cap), 0)
                    g = g[a] + 10 * o * h[a]
                    return v + 5 * o * o, 2 * np.r_[g.real, g.imag]
                r = minimize(fun, .03 * rng.normal(size=2 * len(a)), jac=True, method="L-BFGS-B", options=dict(maxiter=600, ftol=1e-13), bounds=[(-1, 1)] * (2 * len(a)))
                if best is None or r.fun < best[0]:
                    h = h0.copy()
                    h[a] = r.x[:len(a)] + 1j * r.x[len(a):]
                    best = r.fun, h
            v, h = best
            h0 = np.zeros(n, complex)
            h0[pair] = np.sqrt(s / 4)
            h[np.abs(h)**2 < 1e-6] = 0
            m = h[np.flatnonzero(T.names == "(4,1,2)")]
            mm = np.zeros((4, 2), complex)
            for x, z in zip(np.flatnonzero(T.names == "(4,1,2)"), m, strict=True):
                o = (V.P[x] @ T.g.C.T, T.lab[x][4])
                mm[row[tuple(np.round(o[0]).astype(int).tolist())], (1 - o[1]) // 2] = z
            sv = np.linalg.svd(mm, compute_uv=False)**2
            out = {}
            for k, (y, w) in lab.items():
                R = moved(V, h, y, np.linalg.qr(w.T)[0].T)
                out[k] = f"{len(R) - int((np.linalg.svd(R, compute_uv=False) > 1e-3).sum())}/{2 * len(y) + len(w)}"
            by = collections.defaultdict(float)
            for i in np.flatnonzero(h):
                if i not in pair:
                    by[str(T.names[i]), round(float(V.mu[i]), 4)] += float(abs(h[i])**2)
            M = V.hessian(h)
            k = np.setdiff1d(np.arange(n), pair)
            w = np.linalg.eigvalsh(M[np.ix_(np.r_[k, k + n], np.r_[k, k + n])])
            print(f"  pairs {s} {what}: energy gained / g^2 {v - V.value(h0):.6f} | phi^2", {a: round(b, 4) for a, b in by.items()}, "| squares of the two values of the breaker matrix", sv.round(4).tolist(), "| generators untouched", out, "| negative directions of all fields but the pairs", int((w < -1e-4).sum()), "least", round(float(w[0]), 4), flush=True)



def half_order(nm="10:19", most="8", hands="pure,both"):
    """least product (integer programme over charges and right labels) that gives mass to every pair of half charged multiplets, from scalars without our charges and the 28, and the fields in it.  Pure: scalars of the hand that a string with superpartners allows"""
    import build_choose as B
    from build_nolock import Gate, changes
    from scipy.optimize import Bounds, LinearConstraint, milp
    s, p = B.place(*nm.split(":"))
    g = Gate(p, 2).order()
    ours = np.vstack([g.C, g.L, g.R])
    hs, cs = p.br[:, 6:].sum(1), changes().astype(int)
    vis = np.abs(p.b @ ours.T).max(1) < 1e-6
    e8 = np.abs(p.b @ g.H.T).max(1) > 1e-6
    F = [(g.name(lab), i, v) for lab, i, v in g.M if any(lab[5:]) and lab[5:].count(0) == 6 and g.name(lab).split(";")[1] in ("8)", "8b)")]
    w = lambda x: np.round(72 * x).astype(int)
    for hand in hands.split(","):
        for (a, ia, va), (b, ib, vb) in itertools.combinations_with_replacement(F, 2):
            T = p.f[va][:, None] + p.f[vb][None]
            good = [(x, y) for x, y in np.argwhere(np.abs(T @ ours.T).max(2) < 1e-6)]
            if not good:
                continue
            x, y = next(((x, y) for x, y in good if va[x] != vb[y] and np.abs(T[x, y] @ g.H.T).max() < 1.5 and abs(p.f[va[x]] @ g.H.T @ np.linalg.pinv(g.H @ g.H.T) @ (g.H @ p.f[vb[y]])) < .5), good[0])
            t, r = w(T[x, y]), p.fr[ia] + p.fr[ib]
            on = np.flatnonzero(vis & ((hs == (-6 if r[6:].sum() > 0 else 6)) if hand == "pure" else hs != 0))
            m = len(on)
            A = np.zeros((43, m + len(cs)))
            A[:33, :m], A[33:42, :m], A[33:42, m:] = w(p.b[on]).T, p.br[on].T, cs.T
            A[42, :m], A[42, m:] = 1, -1
            z = milp(np.r_[np.ones(m), np.zeros(len(cs))], constraints=[LinearConstraint(A, np.r_[-t, -r, 1], np.r_[-t, -r, 1]), LinearConstraint(np.r_[np.ones(m), np.zeros(len(cs))], 0, int(most))], integrality=np.ones(m + len(cs)), bounds=Bounds(0, int(most)), options=dict(time_limit=10))
            if z.x is None:
                print("  ", hand, a, int(ia), b, int(ib), "none up to" if z.status == 2 else "clock", most, flush=True)
                continue
            k = np.round(z.x[:m]).astype(int)
            print("  ", hand, a, int(ia), b, int(ib), "scalars in the product", int(k.sum()), [("28" if e8[on[q]] else "neutral", int(on[q]), "hand", int(hs[on[q]]), "x", int(k[q])) for q in np.flatnonzero(k)], flush=True)



def forces(nm="10:19", sets="105,106,107,108;105,106,107,108,triple"):
    """extra pairs of fermions that the fields that turn on make heavy at first order (the charged part of a (4,1,2) neutral member included), and the miss of the three forces with the others free between 1 TeV and the string scale; also with every pair that stays light kept light"""
    import build_nofall as NF
    T = Str(nm)
    V, p = T.V, T.p
    a, b, x, c = p.S
    col = (2 * a + b) / 3, (a + 2 * b) / 3
    y = x - (x @ a) * col[0] - (x @ b) * col[1] - (x @ c) * c / 2
    l = np.round(p.f @ np.array([a, b, c]).T).astype(int)
    hi, q = (l >= 0).all(1), np.round(6 * p.f @ y).astype(int)
    d = {(0, 0): 1, (1, 0): 3, (0, 1): -3, (1, 1): 8}
    e8 = np.abs(p.f @ T.g.H.T).max(1) > 1e-6
    import build_choose as B
    up, back = T.Q.conj[V.F], {int(T.Q.conj[j]): i for i, j in enumerate(V.F)}
    nu = int(np.flatnonzero((T.names == "(4,1,2)") & V.neutral)[0])
    m = np.where(T.Q.hand == 6, T.m, np.nan)
    m[up[nu]] -= 1                                                           # the steepest direction that holds the breaker
    r = B.least(T.Q, m, up[np.flatnonzero(V.neutral)], 400)
    k = [(back[int(i)], float(x)) for i, x in zip(r.at, r.x, strict=True) if x > 1e-9]
    print("   flat direction with the breaker:", [(i, str(T.names[i]), round(float(V.mu[i]), 4), round(x, 2)) for i, x in k], "mean mass^2", round(sum(V.mu[i] * x for i, x in k), 4))
    sets = sets.replace("triple", ",".join(str(i) for i, _ in k))
    for st in sets.split(";"):
        H = [int(V.F[int(i)]) for i in st.split(",")]
        b_ = p.b[H]
        conj = [k for h in H for k in np.flatnonzero((np.abs(p.b + p.b[h]).max(1) < 1e-6) & (p.br == -p.br[h]).all(1))]
        al = np.arange(len(p.f))
        M = np.zeros((len(al),) * 2)
        rng = np.random.default_rng(0)
        for i, j, _l in p.terms(al, al, H + conj):
            if i < j:
                M[i, j] = M[j, i] = rng.uniform(.5, 1.5)
        n, heavy = C(), C()
        for k in {(tuple(l[i].tolist()), int(q[i])) for i in np.flatnonzero(hi & ~e8)}:
            v = np.flatnonzero((l == k[0]).all(1) & (q == k[1]) & ~e8)
            n[d[k[0][:2]], k[0][2] + 1, k[1]] = len(v)
            heavy[d[k[0][:2]], k[0][2] + 1, k[1]] = np.linalg.matrix_rank(M[v])
        light, all_ = {}, {}
        for (c3, w, h), m in n.items():
            k = (-c3 if abs(c3) == 3 else c3, w, -h)
            if (c3, w, h) < k or (c3, w, h) == k:
                continue
            f = 1
            light[abs(c3), w, abs(h)] = light.get((abs(c3), w, abs(h)), 0) + f * (min(m, n[k]) - heavy[c3, w, h])
            all_[abs(c3), w, abs(h)] = all_.get((abs(c3), w, abs(h)), 0) + f * min(m, n[k])
        print(nm, "on", [str(T.names[int(i)]) for i in st.split(",")], np.abs(b_.sum(0)).max() < 1e-6, "| pairs", all_, "| heavy at first order", {k: all_[k] - light[k] for k in all_ if all_[k] != light[k]})
        print("    miss, 1 / alpha, pairs at work: others free", NF.miss(light), "| all pairs at the string scale", NF.miss({(1, 2, 3): 1e-9}), flush=True)


def sextets(k0="0", k1="20"):
    """the stored strings with lock and right-handed force: does any field that breaks the right-handed force enter a product breaker.breaker.sextet at first order? (rule y^2 > 1 of orient)"""
    import pickle

    import build_choose as B
    from build_nolock import D, Gate, Place, lock, readings
    for k in range(int(k0), int(k1)):
        try:
            L = pickle.load(open(D + f"good{k}.pkl", "rb"))
        except FileNotFoundError:
            continue
        seen = set()
        for num, r in enumerate(L):
            if not r[4]:
                continue
            s = B.string(k, num)
            R = readings(s)
            p = None
            for v in s.three:
                if "A7@2" in lock(s, R[v][2]):
                    try:
                        p = Place(s, R[v])
                        g = Gate(p, 2).order()
                        break
                    except StopIteration:
                        p = None
            if p is None:
                continue
            part = lambda r, b=p.b: ((b @ np.linalg.pinv(r) @ r)**2).sum(1).round(2)
            c, a, z, e = part(g.C), part(g.L), part(g.R), part(g.H)
            h = p.br[:, 6:].sum(1)
            br = np.flatnonzero((h == 6) & (c == .75) & (a == 0) & (z == .5) & (e == 0))
            sx = np.flatnonzero((h == 6) & (c == 1) & (a == 0) & (z == 0) & (e == 0))
            key = (len(s.out["f"][0]), len(s.out["s"][0]), len(br), len(sx), tuple(sorted(x for x, _, _ in s.G)))
            w = np.round(72 * p.b).astype(int)
            at = C(tuple((-w[i]).tolist()) + tuple((6 * np.r_[np.zeros(6, int), 1, 1, 1] - p.br[i]).tolist()) for i in sx)
            m = sum(at[tuple((w[i] + w[j]).tolist()) + tuple((p.br[i] + p.br[j]).tolist())] for i, j in itertools.combinations(br, 2))
            if (key, m) in seen:
                continue
            seen.add((key, m))
            print(f"{k}:{num}", "breaker fields", len(br), "sextet fields", len(sx), "| products breaker breaker sextet", m, flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
