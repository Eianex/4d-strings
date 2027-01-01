# ruff: noqa: E501, E731, E741
"""build-own: the vacuum that 9:0 chooses by itself (report build-own.md).  Run from the root, needs local/nolock, local/loop20

needs build_phi4.py (branch build-nosusytop).  Order: lists, brakes, tensor all, fourth, charged; then the rest
brakes K TOP : products allowed in W and the first brake of each set;  tensor WHICH, charged, fourth, first, quartic, rule K : doublets of the division;  left : charges that stay
sizes, colour, down : the energy followed down
lists K CLOCK : every minimal set of neutral fields with D = F = 0 and negative mean one-loop mass^2 (branch and bound on the vertices of D = 0), with its weights n_i, its product and the first brake
"""
import collections
import itertools
import pickle
import sys
import time

import numpy as np
from scipy.optimize import linprog

SIX = (46, 52, 595, 610, 673, 679)


def bans(V, ne):
    """pairs of neutral fields that cost energy alone: two fields of one product of three, or two fields that differ in a root"""
    at = {int(i): n for n, i in enumerate(ne)}
    B = np.zeros((len(ne),) * 2, bool)
    for t in V.three:
        for i, j in itertools.combinations(t, 2):
            if i in at and j in at:
                B[at[i], at[j]] = B[at[j], at[i]] = True
    roots = {tuple(x) for x in np.round(72 * V.s.roots).astype(int)}
    for i, j in itertools.combinations(range(len(ne)), 2):
        if tuple(V.w[ne[i]] - V.w[ne[j]]) in roots and (V.R[ne[i]] == V.R[ne[j]]).all():
            B[i, j] = B[j, i] = True
    return B


def lists(k="9", clock="55"):
    from build_pot20 import Pot
    t0 = time.time()
    V = Pot(int(k))
    ne = np.flatnonzero(V.neutral)
    B, mu, name = bans(V, ne), V.mu[ne], [int(V.F[i]) for i in ne]
    u, s, vt = np.linalg.svd(V.P[ne].T, full_matrices=False)
    A = np.vstack([vt[s > 1e-6], np.ones(len(ne))])
    b = np.r_[np.zeros(len(A) - 1), 1.]
    found, nodes, todo = {}, 0, [(frozenset(), frozenset())]                 # (fields that must be on, fields off)
    print("string", k, "neutral", len(ne), "rank", len(A) - 1, "banned pairs", int(B.sum()) // 2, "setup", round(time.time() - t0), "s")
    while todo and time.time() - t0 < float(clock):
        on, off = todo.pop()
        nodes += 1
        free = np.ones(len(ne), bool)
        free[list(off)] = False
        for i in on:
            free &= ~B[i]
        if any(not free[i] for i in on):
            continue
        o = linprog(mu[free], A_eq=A[:, free], b_eq=b, bounds=(0, None), method="highs-ds")
        if o.status != 0 or o.fun > -1e-5:
            continue
        x = np.zeros(len(ne))
        x[free] = o.x
        S = [int(i) for i in np.flatnonzero(x > 1e-7)]
        bad = next(((i, j) for i, j in itertools.combinations(S, 2) if B[i, j]), None)
        if bad:
            i, j = bad
            if i in on or j in on:                                           # the other one is banned already by on; cannot happen
                raise AssertionError
            todo += [(on, off | {i}), (on | {i}, off | {j})]
            continue
        found[tuple(S)] = o.fun, x[S]
        rest = [i for i in S if i not in on]
        for q, i in enumerate(rest):
            todo.append((on | set(rest[:q]), off | {i}))
    print("nodes", nodes, "left", len(todo), "| minimal sets with negative mean", len(found), round(time.time() - t0), "s")
    pickle.dump((name, {tuple(name[i] for i in S): v for S, v in found.items()}, len(todo)), open(f"local/own_{k}.pkl", "wb"))
    print("lengths", sorted(collections.Counter(len(S) for S in found).items()), "| all ten charges" if 0 else "")
    for S, (v, x) in sorted(found.items(), key=lambda z: z[1][0])[:25]:
        n = x / x.min()
        m = next((q for q in range(1, 13) if np.abs(q * n - np.round(q * n)).max() < 1e-4), 0)
        print(round(v, 4), {name[i]: int(round(m * y)) for i, y in zip(S, n, strict=True)}, "order", int(round(m * n.sum())))


def products(V, ne, top=6):
    """every product of neutral fields of order 4 to TOP allowed in W: zero charge, right labels ONE + n - 3 picture changes of one hand.  Lists of positions in V"""
    from build_nolock import changes
    from build_pot20 import ONE
    rng = np.random.default_rng(4)
    hw, hr = rng.integers(1, 2**61, 33, dtype=np.int64), rng.integers(1, 2**61, 9, dtype=np.int64)
    w, r = V.w[ne].astype(np.int64) @ hw, V.R[ne].astype(np.int64) @ hr
    c = changes()
    c = c[c[:, 6:].sum(1) == 6] @ hr
    P = [np.array([0], np.int64)]
    for _ in range(top - 3):
        P.append(np.unique((P[-1][:, None] + c[None]).ravel()))
    one = np.int64(ONE.astype(np.int64) @ hr)
    N = len(ne)
    I2 = np.array(list(itertools.combinations_with_replacement(range(N), 2)))
    I3 = np.array(list(itertools.combinations_with_replacement(range(N), 3)))
    I = {1: np.arange(N)[:, None], 2: I2, 3: I3}
    S = {k: w[x].sum(1) for k, x in I.items()}
    out = {}
    for n in range(4, top + 1):
        a = I[3] if n > 4 else I[2]
        b = n - a.shape[1]
        o = np.argsort(S[b])
        sb = S[b][o]
        sa = -S[a.shape[1]]
        lo, hi = np.searchsorted(sb, sa), np.searchsorted(sb, sa, side="right")
        k = np.flatnonzero(hi > lo)
        q = np.repeat(k, (hi - lo)[k])
        j = np.concatenate([o[lo[i]:hi[i]] for i in k])
        m = np.c_[a[q], I[b][j]]
        m = np.unique(np.sort(m, 1), axis=0)
        ok = np.isin(r[m].sum(1) - one, P[n - 3])
        print("order", n, "| products of zero charge", len(m), "| allowed by the right labels", int(ok.sum()), flush=True)
        out[n] = ne[m[ok]]
    return out


def brakes(k="9", top="6"):
    """products of W among the neutral fields; for each minimal set of lists(): its first brake (all fields, or all but one, inside the set) and its size a = g phi for coefficient one"""
    from build_pot20 import Pot
    t0 = time.time()
    V = Pot(int(k))
    ne = np.flatnonzero(V.neutral)
    W = products(V, ne, int(top))
    pickle.dump(W, open(f"local/own_W_{k}.pkl", "wb"))
    _, found, left = pickle.load(open(f"local/own_{k}.pkl", "rb"))
    pos = {int(i): n for n, i in enumerate(V.F)}
    print("minimal sets", len(found), "branches left", left, round(time.time() - t0), "s")
    res = []
    for S, (v, x) in found.items():
        u = np.zeros(len(V.F))
        u[[pos[i] for i in S]] = x
        size = None
        for n, m in W.items():
            z = u[m]
            inside = (z > 0).sum(1)
            h = m[inside >= n - 1]
            if len(h):
                F = collections.Counter()
                for t in h:
                    for q in set(t.tolist()):
                        rest = list(t)
                        rest.remove(q)
                        if all(u[rest] > 0):
                            F[q] += 0
                            F[q, tuple(rest)] = (list(t).count(q)**2) * float(np.prod(u[rest]))
                f = sum(y for y in F.values())
                a2 = (-v * .37 / (n - 1) / f) ** (1 / (n - 2))               # V = v s + f s^(n-1) / g^2, s = sum a^2
                gain = -v * a2 * (1 - 1 / (n - 1))
                size = n, len(h), a2**.5, gain
                break
        res.append((v, S, size))
    c = collections.Counter(r[2][0] if r[2] else 0 for r in res)
    print("first brake by order (0: none up to", top + ")", dict(c))
    for v, S, z in sorted(res, key=lambda r: -(r[2][3] if r[2] else 9))[:14]:
        print("  slope", round(v, 4), S, "| brake order, products, a = root of sum a^2, energy won:", z and (z[0], z[1], round(z[2], 3), round(z[3], 5)))
    for v, S, z in res:
        if set(S) == set(SIX):
            print("the six:", round(v, 4), z)


def tensor(which="six", clock="100"):
    """tree coupling chi+ phi phi+ chi of the four doublets (1,2,1;8) with the neutral fields: T[i, j, a, b], a and b over fields and their conjugates; part that is the same for chi and its conjugate (the rest is the D term).  build_phi4.Four"""
    from build_phi4 import Four
    Q = Four(9)
    V, p = Q.V, Q.V.p
    lab = np.round(p.b @ V.g.all.T).astype(int)
    e0 = np.flatnonzero((p.br[:, 6:].sum(1) == 0) & (p.b @ V.g.all.T > -1e-6).all(1))
    G = [int(i) for i in e0 if (lab[i] == lab[e0[0]]).all()]
    G2 = [int(Q.conj[i]) for i in G]
    fields = [*SIX, 20, 582] if which == "six" else [int(V.F[i]) for i in np.flatnonzero(V.neutral)]
    a = [V.at[i] for i in fields]
    f = np.zeros(len(V.F), complex)
    f[a] = 1
    n, t0 = len(a), time.time()
    slot = {int(i): (m, 0) for m, i in enumerate(fields)} | {int(Q.conj[i]): (m, 1) for m, i in enumerate(fields)}
    T = np.zeros((2, 2, 4, 4, 2 * n, 2 * n), complex)
    for s, size in enumerate((1e-4, -1e-4)):
        for c, H in enumerate((G, G2)):
            parts = []
            Q.matrix(f, H, size=size, parts=parts)
            for i, j, J, K_, z in parts:
                (x, r), (y, q) = slot[J], slot[K_]
                T[s, c, i, j, x + n * r, y + n * q] += z
            print("size", size, "chi" if not c else "conjugate", "parts", len(parts), round(time.time() - t0), "s", flush=True)
    pickle.dump(dict(T=T, G=G, fields=fields, sign=Q.sign[a], p=p.b[G]), open(f"local/own_T_{which}.pkl", "wb"))
    print("eights", G, "charges", np.round(p.b[G] @ p.b[G].T, 3).tolist(), "two limits differ", np.abs(T[0] - T[1]).max())
    six = [fields.index(i) for i in SIX]
    h = np.zeros(2 * n, complex)
    h[six] = Q.sign[[V.at[i] for i in SIX]] / 6**.5
    h[n:] = h[:n].conj()
    for nm, X in (("chi", T[0, 0]), ("conjugate", T[0, 1]), ("mean of limits", T[:, 0].mean(0))):
        M = np.einsum("ijab,a,b->ij", X, h, h)
        print("six fields, sum phi^2 = 1,", nm, np.linalg.eigvalsh((M + M.conj().T) / 2).round(4).tolist())


def pair(Q, i, J, sizes=(1e-4, -1e-4)):
    """energy between two single fields, E in u_i u_J E: from the four-scalar amplitude at zero momentum; p.p/2 + |F|^2 for ordinary fields"""
    from types import SimpleNamespace
    V, s = Q.V, Q.sign
    Q.V, Q.sign = SimpleNamespace(F=np.array([J])), np.ones(1)
    z = [np.diag(Q.matrix(np.ones(1, complex), [q], size=x))[0].real for q in (i, int(Q.conj[i])) for x in sizes]
    Q.V, Q.sign = V, s
    return float(np.mean(z)), z


def fourth():
    """fourth-order energy among the doublets of the division: E for every pair of weights; control: ordinary fields against p.p/2 + |F|^2 of V"""
    from build_phi4 import Four
    Q = Four(9)
    V, p = Q.V, Q.V.p
    rng = np.random.default_rng(1)
    F3 = {frozenset(x) for t in V.three for x in itertools.combinations(t, 2)}
    bad, n = 0, [0, 0]
    for k in range(40):
        i, j = (V.three[rng.integers(len(V.three))][:2] if k % 2 else rng.integers(0, len(V.F), 2))
        if i == j:
            continue
        e, _ = pair(Q, int(V.F[i]), int(V.F[j]))
        want = float(frozenset((i, j)) in F3) + float(p.b[V.F[i]] @ p.b[V.F[j]]) / 2
        if abs(p.b[V.F[i]] @ p.b[V.F[j]]) > 1.01 or abs(V.P[i] @ V.P[j] - 1) < 1e-6:
            continue                                                         # same charges or one root apart: the force exchange counts twice
        n[int(frozenset((i, j)) in F3)] += 1
        bad = max(bad, abs(e - want))
        if k < 6:
            print("control", int(V.F[i]), int(V.F[j]), "amplitude", round(e, 4), "p.p/2 + |F|^2", round(want, 4))
    print("control pairs without and with a product:", n, "largest difference", round(bad, 5))
    G = [264, 280, 296, 312]
    # a second weight of the same doublets: down one root of SU(2)L and one of SU(8), orthogonal to the first
    L2 = V.g.all[3]
    up = np.array([int(i) for i in np.flatnonzero(p.br[:, 6:].sum(1) == 0)])
    lab = {}
    for g in G:
        same = [i for i in up if (p.br[i] == p.br[g]).all() and np.abs((p.b[i] - p.b[g]) - V.g.all.T @ np.linalg.lstsq(V.g.all.T, p.b[i] - p.b[g], rcond=None)[0]).max() < 1e-6]
        lab[g] = [g, next(i for i in same if abs(p.b[i] @ L2 + p.b[g] @ L2) < 1e-6 and abs(p.b[i] @ p.b[g]) < 1e-6)], next(i for i in same if abs(p.b[i] @ L2 + p.b[g] @ L2) < 1e-6 and abs(p.b[i] @ p.b[g] - 1) < 1e-6), next(i for i in same if abs(p.b[i] @ L2 - p.b[g] @ L2) < 1e-6 and abs(p.b[i] @ p.b[g] - 1) < 1e-6)
    print("weights", lab)
    w = [x for g in G for x in lab[g][0]]
    E = np.array([[pair(Q, i, j)[0] for j in w] for i in w])
    print("E between weights", w)
    print(E.round(3))
    print("p.p / 2 (force exchange):")
    print((p.b[w] @ p.b[w].T / 2).round(3))
    for g in G:
        print(g, "other weights, same doublet or same eight:", round(pair(Q, g, lab[g][1])[0], 4), round(pair(Q, g, lab[g][2])[0], 4))
    pickle.dump(dict(w=w, E=E, p=p.b[w]), open("local/own_four.pkl", "wb"))


class Own:
    """V / g^2 in units M_s = 1: D (all U(1) and roots), F of order three with signs, products of order four to six with coefficient LAM g^(n-3) and signs of the draw SEED, one-loop masses of the empty point, and the doublets of the division (two orthogonal weights of each of the four species)"""
    def __init__(self, seed=0, lam=1., g=.37**.5, eight=True, top=6, mu8=.088):
        from build_pot20 import Full
        self.V = V = Full(9)
        self.n = len(V.F)
        z, q = pickle.load(open("local/own_T_all.pkl", "rb")), pickle.load(open("local/own_four.pkl", "rb"))
        self.a = a = np.array([V.at[i] for i in z["fields"]])
        self.sg = z["sign"]
        self.m, self.pe = len(a), q["p"]                                     # weights in pairs: 264, 252, 280, 268, ...
        T = z["T"][:, 0].mean(0)                                             # the conjugate states give the transposed matrix
        m = self.m
        ex = z["p"] @ V.P[a].T / 2                                           # force exchange is counted in D
        for i in range(4):
            T[i, i, np.arange(m), m + np.arange(m)] -= ex[i] / 2
            T[i, i, m + np.arange(m), np.arange(m)] -= ex[i] / 2
        self.T, self.eight, self.mu8 = T, eight, mu8
        self.Ex = pickle.load(open("local/own_Ex.pkl", "rb"))                # eight weights x fields with charge: what the force part leaves out
        rng = np.random.default_rng(seed)
        W = pickle.load(open("local/own_W_9.pkl", "rb"))
        self.W = [(x, lam * g**(k - 3) * rng.choice([-1., 1.], len(x))) for k, x in W.items() if k <= top] if lam else []

    def slopes(self, f, s):
        """dW/dphi of the orders four to six, and its change along s"""
        n, F, G = self.n, np.zeros(self.n, complex), np.zeros(self.n, complex)
        add = lambda i, z: np.bincount(i, z.real, n) + 1j * np.bincount(i, z.imag, n)
        for x, co in self.W:
            h, k = f[x], x.shape[1]
            e = s[x] if s is not None else None
            one = np.ones(len(x), complex)
            L, R_, dL, dR = [one], [one], [0 * one], [0 * one]
            for j in range(k - 1):
                if s is not None:
                    dL.append(dL[j] * h[:, j] + L[j] * e[:, j])
                    dR.append(dR[j] * h[:, k - 1 - j] + R_[j] * e[:, k - 1 - j])
                L.append(L[j] * h[:, j])
                R_.append(R_[j] * h[:, k - 1 - j])
            for j in range(k):
                if s is None:
                    F += add(x[:, j], co * L[j] * R_[k - 1 - j])
                else:
                    G += add(x[:, j], co * (dL[j] * R_[k - 1 - j] + L[j] * dR[k - 1 - j]))
        return F, G

    def value(self, f, c):
        """f: 318 fields, c: 4 species x 2 weights; value and derivatives by the conjugates"""
        V, n = self.V, self.n
        v, g = V.value(f, True)
        if self.W:
            F, _ = self.slopes(f, None)
            F3 = V.W(f)
            v += (np.abs(F)**2).sum() + 2 * (F3.conj() @ F).real
            t, y = V.t3, V.y                                                 # conj(d2W) . total: cubic part with the cubic F is inside V already
            for a, b, d in itertools.permutations(range(3)):
                z = y * f[t[:, b]].conj() * F[t[:, d]]
                g += np.bincount(t[:, a], z.real, n) + 1j * np.bincount(t[:, a], z.imag, n)
            g += self.slopes(f, (F + F3).conj())[1].conj()
        gc = np.zeros_like(c)
        if self.eight:
            uc, u = np.abs(c)**2, np.abs(f)**2
            dc = uc.ravel() @ self.pe / 2
            d = u @ V.P / 2
            v += dc @ dc + 2 * d @ dc + self.mu8 * uc.sum()
            v += uc.ravel() @ self.Ex @ u
            g += (V.P @ dc + uc.ravel() @ self.Ex) * f
            gc += (self.Ex @ u).reshape(4, 2) * c
            gc += ((self.pe @ (d + dc)) + self.mu8).reshape(4, 2) * c
            m = self.m
            h = f[self.a] * self.sg
            H = np.r_[h, h.conj()]
            TH = np.tensordot(self.T, H, (3, 0))                             # i j a
            M = TH @ H
            M = (M + M.conj().T) / 2
            v += np.einsum("iw,ij,jw->", c.conj(), M, c).real
            gc += M @ c
            Dn = c.conj() @ c.T                                              # conj(c_i) c_j
            Dn = (Dn + Dn.conj().T) / 2
            Y = np.einsum("ij,ija->a", Dn, TH) + np.einsum("ij,ijab,a->b", Dn, self.T, H)     # d/dH
            g[self.a] += self.sg * (Y[m:] + Y[:m].conj()) / 2
        return v, g, gc

    def settle(self, free, f, c, wall=0., tries=1500):
        from scipy.optimize import minimize
        free = np.asarray(free)
        k = len(free)

        def split(z):
            h = np.zeros(self.n, complex)
            h[free] = z[:k] + 1j * z[k:2 * k]
            e = z[2 * k:].reshape(2, 4, 2)
            return h, e[0] + 1j * e[1]

        def fun(z):
            h, e = split(z)
            v, g, ge = self.value(h, e)
            g = g[free]
            if wall:
                u = np.abs(h[free])**2
                o = np.maximum(u - wall, 0)
                v += 5 * (o**2).sum()
                g = g + 10 * o * h[free]
                oe = np.maximum(np.abs(e)**2 - wall, 0)
                v += 5 * (oe**2).sum()
                ge = ge + 10 * oe * e
            if not self.eight:
                ge = 0 * ge
            return v, 2 * np.r_[g.real, g.imag, ge.real.ravel(), ge.imag.ravel()]
        x0 = np.r_[f[free].real, f[free].imag, c.real.ravel(), c.imag.ravel()]
        r = minimize(fun, x0, jac=True, method="L-BFGS-B", options=dict(maxiter=tries, maxfun=2 * tries, ftol=1e-13, gtol=1e-8))
        return (*split(r.x), r.fun, r.nit)


def check():
    """derivatives of Own.value against differences"""
    O, rng = Own(), np.random.default_rng(0)
    f, c = np.zeros(O.n, complex), .2 * (rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2)))
    f[O.a] = .2 * (rng.normal(size=O.m) + 1j * rng.normal(size=O.m))
    _, g, gc = O.value(f, c)
    d, e = np.zeros(O.n, complex), rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    d[O.a] = rng.normal(size=O.m) + 1j * rng.normal(size=O.m)
    num = (O.value(f + 1e-5 * d, c + 1e-5 * e)[0] - O.value(f - 1e-5 * d, c - 1e-5 * e)[0]) / 2e-5
    print("slope by differences and by formula", num, 2 * (g.conj() @ d).real + 2 * (gc.conj() * e).sum().real)
    O.W = []
    f[:] = 0
    f[[O.V.at[i] for i in SIX]] = 6**-.5
    M = np.array([O.value(f, 1e-3 * np.outer(np.eye(4)[i], [1, 0]).astype(complex))[2][:, 0] / 1e-3 for i in range(4)]).T
    print("six fields, sum phi^2 = 1: doublets", np.linalg.eigvalsh(M - .088 * np.eye(4)).round(4))


def quartic(tries="6", clock="60"):
    """tree energy of fourth order alone (no masses, no products of order four or more): is it bounded below?  Least value on sum phi^2 = 1, for the six with the doublets and for all neutral fields with the doublets; control: without the doublets it is never negative"""
    from scipy.optimize import minimize
    O, t0 = Own(lam=0., mu8=0.), time.time()
    V, rng = O.V, np.random.default_rng(2)
    V.use = 0 * V.mu
    for nm, free in (("six", [V.at[i] for i in SIX]), ("thirty of N30", None), ("124 neutral", O.a)):
        if free is None:
            from build_hold import ON
            free = [V.at[i] for i in ON]
        free, k, best = np.asarray(free), len(free), []
        for eight in (False, True):
            O.eight, res = eight, []
            for _ in range(int(tries)):
                if time.time() - t0 > float(clock):
                    break

                def fun(z, free=free, k=k):
                    s = z @ z
                    h = np.zeros(O.n, complex)
                    h[free] = z[:k] + 1j * z[k:2 * k]
                    e = z[2 * k:].reshape(2, 4, 2)
                    v, g, ge = O.value(h, e[0] + 1j * e[1])
                    d = 2 * np.r_[g[free].real, g[free].imag, ge.real.ravel(), ge.imag.ravel()]
                    return v / s**2, d / s**2 - 4 * v / s**3 * z
                z = rng.normal(size=2 * k + 16)
                if not eight:
                    z[2 * k:] = 0
                r = minimize(fun, z, jac=True, method="L-BFGS-B", options=dict(maxiter=600, ftol=1e-14, gtol=1e-9))
                res.append((r.fun, r.x / np.linalg.norm(r.x)))
            res.sort(key=lambda x: x[0])
            print(nm, "with the doublets" if eight else "without them", "| least V4 / (sum phi^2)^2", [f"{x[0]:.5f}" for x in res])
            best = res[0][1]
        u, e = best[:k]**2 + best[k:2 * k]**2, best[2 * k:].reshape(2, 4, 2)
        print("    there:", {int(V.F[i]): round(float(x), 3) for i, x in zip(free, u, strict=True) if x > 2e-3}, "doublets", (e**2).sum(0).round(3).tolist(), round(time.time() - t0), "s", flush=True)


def charged():
    """the same extra energy between the eight weights and every field that feels SU(4), SU(2)L or SU(2)R (diagonal part only)"""
    from build_phi4 import Four
    Q = Four(9)
    V, p = Q.V, Q.V.p
    w = pickle.load(open("local/own_four.pkl", "rb"))["w"]
    Ex = np.zeros((8, len(V.F)))
    for j in np.flatnonzero(~V.neutral):
        for i, g in enumerate(w):
            Ex[i, j] = pair(Q, g, int(V.F[j]), sizes=(1e-4,))[0] - float(p.b[g] @ p.b[V.F[j]]) / 2
    names = np.array([V.name(i) for i in range(len(V.F))])
    for m in sorted(set(names)):
        print(m, "extra energy, values", sorted(collections.Counter(Ex[:, names == m].round(2).ravel().tolist()).items()))
    pickle.dump(Ex, open("local/own_Ex.pkl", "wb"))


def colour(lam="1"):
    """the six and the coloured fields, doublets off: does colour hold?"""
    O = Own(lam=float(lam))
    V, rng = O.V, np.random.default_rng(5)
    names = np.array([V.name(i) for i in range(O.n)]).astype(str)
    col = np.char.startswith(names, "(4") | np.char.startswith(names, "(6")
    six = [V.at[i] for i in SIX]
    f, c = np.zeros(O.n, complex), np.zeros((4, 2), complex)
    f[six] = .5 * np.exp(2j * np.pi * rng.random(6))
    O.eight = False
    f, c, *_ = O.settle(six, f, c)
    for nm, free in (("six and coloured", np.flatnonzero(col | np.isin(np.arange(O.n), six))), ("neutral and coloured", np.flatnonzero(col | V.neutral))):
        z = np.zeros(O.n, complex)
        z[free] = .01 * (rng.normal(size=len(free)) + 1j * rng.normal(size=len(free)))
        a = O.settle(free, f + z, c, wall=.3, tries=250)
        report(O, a[0], a[1], f"{nm}, doublets off: V / g^2 = {a[2]:.5f}")


def left():
    """charges that the six leave: continuous and discrete, over all the fields without group charge and over the fermions"""
    import sympy
    from build_pot20 import Pot
    from sympy.matrices.normalforms import smith_normal_form
    V = Pot(9)
    G = np.vstack([V.s.roots, V.p.S.astype(float), V.g.H])
    def lattice(x):
        """integer coordinates of charges x in a basis of the lattice they span (LLL by pari)"""
        import cypari2
        pari = cypari2.Pari()
        m = pari.matrix(*x.shape, [int(z) for z in x.ravel()]).mattranspose()
        H = pari.mathnf(m)
        B = np.array([[int(H[i, j]) for i in range(x.shape[1])] for j in range(int(H.matsize()[1]))], float)
        return np.round(np.linalg.lstsq(B.T, x.T.astype(float), rcond=None)[0].T).astype(int)
    a = [V.at[i] for i in SIX]
    ne = np.flatnonzero(V.neutral)
    c = lattice(V.w[ne])
    pos = {int(i): n for n, i in enumerate(ne)}
    from build_hold import ON
    for nm, s in (("six", a), ("N30", [V.at[i] for i in ON]), ("four 595 644 679 687", [V.at[i] for i in (595, 644, 679, 687)])):
        D = smith_normal_form(sympy.Matrix(c[[pos[i] for i in s]].tolist()), domain=sympy.ZZ)
        d = [abs(int(D[i, i])) for i in range(min(D.shape))]
        print(nm, "| rank", sum(x > 0 for x in d), "of", c.shape[1], "| discrete rule of orders", [x for x in d if x > 1], G.shape[1])


def rule(k="10"):
    """least K between a doublet of the division and one neutral field in string K: below -1/sqrt(2) the tree energy of the two falls without limit at fourth order, since V4 = u^2/2 + v^2/4 + K u v (two equal weights of the doublet)"""
    from build_phi4 import Four
    Q = Four(int(k))
    V, p = Q.V, Q.V.p
    lab = np.round(p.b @ V.g.all.T).astype(int)
    e0 = np.flatnonzero((p.br[:, 6:].sum(1) == 0) & (p.b @ V.g.all.T > -1e-6).all(1))
    print("string", k, "scalars without hand, highest weights", dict(collections.Counter(tuple(lab[i].tolist()) for i in e0)))
    z = sorted((round(pair(Q, int(g), int(V.F[j]), sizes=(1e-4,))[0], 3), int(g), int(V.F[j]), round(float(V.mu[j]), 4)) for g in e0 for j in np.flatnonzero(V.neutral))
    print("K below -0.707:", sum(x[0] < -.7071 for x in z), "of", len(z), "| least:", z[:8])


def sizes(lams="0.1,1,10", seeds="0,1"):
    """the six with the doublets and nothing else, a stop at phi^2 = 0.3 for every field"""
    for L in map(float, lams.split(",")):
        for sd in map(int, seeds.split(",")):
            O = Own(seed=sd, lam=L)
            V, rng = O.V, np.random.default_rng(sd + 7)
            six = [V.at[i] for i in SIX]
            f, c = np.zeros(O.n, complex), .02 * (rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2)))
            f[six] = .1 * np.exp(2j * np.pi * rng.random(6))
            a = O.settle(six, f, c, wall=.3)
            report(O, a[0], a[1], f"lam {L} draw {sd}: V / g^2 = {a[2]:.4f}")


def first():
    """pairs (doublet, neutral field): tree energy K u u against the force part p.p / 2; lightest state exchanged; and the order of events along the six"""
    from build_phi4 import Four
    Q = Four(9)
    V, p = Q.V, Q.V.p
    ne = np.flatnonzero(V.neutral)
    rows = []
    for g in (264, 280, 296, 312):
        for j in ne:
            a = float(p.b[g] @ p.b[V.F[j]])
            k = pair(Q, g, int(V.F[j]), sizes=(1e-4,))[0]
            rows.append((round(k - a / 2, 3), round(a, 3), round(k, 3), g, int(V.F[j])))
    print("extra energy E = K - p.p/2, by p.p:", {a: sorted(collections.Counter(r[0] for r in rows if abs(r[1]) == a).items()) for a in sorted({abs(r[1]) for r in rows})})
    print("most negative E", sorted(rows)[:12])
    O = Own(lam=0.)
    f = np.zeros(O.n, complex)
    f[[V.at[i] for i in SIX]] = 6**-.5
    for t in (.1, .2, .3, .36, .5, 1., 1.8):
        M = np.array([O.value(f * t**.5, 1e-3 * np.outer(np.eye(4)[i], [1, 0]).astype(complex))[2][:, 0] / 1e-3 for i in range(4)]).T
        print("t", t, "phi", round((t / 6)**.5, 3), "mass^2 / g^2 of the doublets", np.linalg.eigvalsh(M).round(3).tolist())


def report(O, f, c, what=""):
    """what is on, what forces are left, signs"""
    V = O.V
    u, uc = np.abs(f)**2, np.abs(c)**2
    names = np.array([V.name(i) for i in range(O.n)])
    s, sc = np.flatnonzero(u > 1e-3), np.flatnonzero(uc.ravel() > 1e-3)
    Q = np.vstack([V.P[s], O.pe[sc]])
    G = V.g
    own = {"SU(3)+SU(4)": G.all[:3], "SU(2)L": G.all[3:4], "SU(2)R": G.all[4:5], "SU(8)": G.H}
    rank = lambda x: int(np.linalg.matrix_rank(x, tol=1e-6)) if len(x) else 0
    kept = V.s.roots[(np.abs(V.s.roots @ Q.T) < 1e-6).all(1)] if len(Q) else V.s.roots
    print(what, "| sum phi^2 by kind", {str(m): round(float(u[names == m].sum()), 3) for m in sorted(set(names)) if u[names == m].sum() > 1e-3}, "| doublets by species", uc.sum(1).round(3).tolist(), "by weight", uc.sum(0).round(3).tolist())
    print("    fields on", len(s), {int(V.F[i]): round(float(u[i])**.5, 2) for i in s[np.argsort(-u[s])][:40]})
    print("    rank broken", rank(Q), "of 22 | roots that keep every value", len(kept), {k: int((np.abs(kept - kept @ np.linalg.pinv(x) @ x).max(1) < 1e-6).sum()) for k, x in own.items()} if len(kept) else "")
    d = u @ V.P / 2 + uc.ravel() @ O.pe / 2
    print("    largest D", round(float(np.abs(V.P @ d).max()), 4))


def down(seeds="0", lam="1", stage="1", wall="0.3"):
    """from the six fields down.  STAGE 1: only the six, the doublets and the coloured fields free; 2: all neutral fields too; 3: everything"""
    t0 = time.time()
    for L in map(float, lam.split(",")):
        for sd in map(int, seeds.split(",")):
            O = Own(seed=sd, lam=L)
            V, rng = O.V, np.random.default_rng(sd + 7)
            names = np.array([V.name(i) for i in range(O.n)])
            col = np.char.startswith(names.astype(str), "(4") | np.char.startswith(names.astype(str), "(6")
            six = [V.at[i] for i in SIX]
            free = {"1": np.flatnonzero(col | np.isin(np.arange(O.n), six)), "2": np.flatnonzero(col | V.neutral), "3": np.arange(O.n)}[stage]
            f, c = np.zeros(O.n, complex), np.zeros((4, 2), complex)
            f[six] = .1 * np.exp(2j * np.pi * rng.random(6))
            O.eight = False
            a = O.settle(six, f, c)
            report(O, a[0], a[1], f"lam {L} draw {sd} | the six alone: V / g^2 = {a[2]:.5f}")
            O.eight = True
            wl = float(wall)
            b = O.settle(six, a[0], .02 * (rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))), wall=wl)
            report(O, b[0], b[1], f"   with the doublets: V / g^2 = {b[2]:.5f}")
            z = np.zeros(O.n, complex)
            z[free] = .01 * (rng.normal(size=len(free)) + 1j * rng.normal(size=len(free)))
            e = O.settle(free, b[0] + z, b[1], wall=wl, tries=400)
            report(O, e[0], e[1], f"   stage {stage}: V / g^2 = {e[2]:.5f}, steps {e[3]}, {time.time() - t0:.0f} s")
            pickle.dump((e[0], e[1], e[2]), open(f"local/own_down_{stage}_{L}_{sd}.pkl", "wb"))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
