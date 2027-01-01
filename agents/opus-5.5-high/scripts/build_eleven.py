# ruff: noqa: E501, E731, E741, N803, N806
"""build-eleven: the vacuum that the string 11:0 starts by itself (report build-eleven.md)

partner          : charged fields that the five fields leave without partner at every order, and the shortest product of each pair
rest             : what charges the five leave (continuous, discrete), forces, net families, and what the other neutral fields could give to the triplets
down SIZES SEEDS : the energy followed down with sum of phi^2 at most SIZE: the five, the neutral fields, with colour, every ordinary field; division scalars checked at the end
forces FILE ...  : forces left at a point of down or steep, whatever its orientation
steep            : steepest D = F = 0 direction with and without the coloured fields
count STRING ... : the same for any string, with the count C + products - fermion pairs
follow K:NUM SIZES : any string, division scalars included (their couplings with every ordinary field; mixtures of two of them left out)
signs, matter, brake : averages by sign; fermions with the five on; first products that stop the five
"""
import collections
import itertools
import pickle
import sys

import numpy as np
from build_pot20 import Pot

C = collections.Counter
FIVE = (148, 220, 222, 319, 361)




def load():
    """the string and the five fields as positions in V.F; build-choose counts with the other sign of all labels, so the five are found by weights"""
    import build_choose as B
    V = Pot(11)
    Q = B.Rule(V.s)
    return V, [V.at[int(Q.conj[i])] for i in FIVE]


class Right:
    """is a sum of right labels ONE + (N - 3) picture changes of the good hand?"""
    def __init__(self, top=14):
        from build_nolock import changes
        from build_pot20 import ONE
        c = changes()
        self.c, self.one = c[c[:, 6:].sum(1) == 6].astype(int), ONE.astype(int)
        self.P = [{tuple([0] * 9)}]
        for _ in range(top - 3):
            self.P.append({tuple(np.array(a) + b) for a in self.P[-1] for b in self.c} if len(self.P) < 4 else None)

    def ok(self, r, n):
        """n: order of the product"""
        x = tuple(int(v) for v in r - self.one)
        return self.go(x, n - 3, {})

    def go(self, x, k, memo):
        if k < 0:
            return False
        if k < 4 and self.P[k] is not None:
            return x in self.P[k]
        if (x, k) not in memo:
            memo[x, k] = any(self.go(tuple(np.array(x) - b), k - 1, memo) for b in self.c)
        return memo[x, k]


def integer(A, b):
    """one integer solution n of n A = b (rows of A independent), or None"""
    n = np.linalg.lstsq(A.T.astype(float), b.astype(float), rcond=None)[0]
    k = np.round(n).astype(int)
    return k if (k @ A == b).all() and np.abs(n - k).max() < 1e-6 else None


def pairs(V, on, al, R, more=3):
    """for every pair of fields of al whose charges the fields on can cancel: (i, j): (order, powers).  on: independent but for one relation with all powers one"""
    w, r = V.w[on], V.R[on]
    out = {}
    for i, j in itertools.combinations_with_replacement(al, 2):
        k = integer(w[:-1], -V.w[i] - V.w[j])
        if k is None:
            continue
        n = np.r_[k, 0]
        n = n - n.min()
        out[i, j] = None
        for s in range(more):
            N = 2 + int((n + s).sum())
            if R.ok(V.R[i] + V.R[j] + (n + s) @ r, N):
                out[i, j] = N, tuple((n + s).tolist())
                break
    return out


def charged(V):
    S = np.round(2 * V.P @ np.array(V.p.S).T).astype(int)
    return S


def partner():
    V, on = load()
    R = Right()
    S = charged(V)
    print("the five:", [(int(V.F[i]), V.name(i), round(float(V.mu[i]), 4), V.R[i].tolist()) for i in on], "| sum of charges", int(np.abs(V.w[on].sum(0)).max()))
    print("product of the five, each once, allowed in W:", R.ok(V.R[on].sum(0), 5), "| squared:", R.ok(2 * V.R[on].sum(0), 10), "| picture changes", len(R.c))
    col = [i for i in range(len(V.F)) if S[i, :2].any()]
    weak = [i for i in range(len(V.F)) if not S[i, :2].any() and S[i, 3]]
    el = [i for i in range(len(V.F)) if not S[i, [0, 1, 3]].any() and (S[i, 2] or V.eight[i])]
    for nm, al in (("colour", col), ("weak", weak), ("electric or SU(8)", el)):
        P = pairs(V, on, al, R)
        have = {x for p in P for x in p}
        ok = {x for p, v in P.items() if v for x in p}
        print(nm, "| fields", len(al), "| with a partner by charges", len(have), "| and by the right labels", len(ok))
        tab = C()
        for i in al:
            b = min((v for p, v in P.items() if v and i in p), default=None)
            tab[V.name(i), round(float(V.mu[i]), 4), "order", b and b[0], "powers", b and b[1]] += 1
        for a, c in sorted(tab.items(), key=lambda x: x[0][1]):
            print("    ", c, *a)


def rest():
    import sympy
    from sympy.matrices.normalforms import smith_normal_form
    V, on = load()
    S, ne = charged(V), np.flatnonzero(V.neutral)
    import cypari2
    pari = cypari2.Pari()
    al = np.vstack([V.w, np.round(72 * V.p.f).astype(int)])
    H = pari.mathnf(pari.matrix(*al.shape, [int(z) for z in al.ravel()]).mattranspose())
    Bm = np.array([[int(H[i, j]) for i in range(33)] for j in range(int(H.matsize()[1]))], float)
    co = lambda x: np.round(np.linalg.lstsq(Bm.T, x.T.astype(float), rcond=None)[0].T).astype(int)
    for nm, s in (("the five", on), ("all neutral fields", ne)):
        D = smith_normal_form(sympy.Matrix(co(V.w[s]).tolist()), domain=sympy.ZZ)
        d = [abs(int(D[i, i])) for i in range(min(D.shape))]
        print(nm, "| rank", sum(x > 0 for x in d), "of", len(Bm), "| discrete orders", [x for x in d if x > 1])
    kept = V.s.roots[(np.abs(V.s.roots @ V.P[on].T) < 1e-6).all(1)]
    from nosusy_z3_class import algebra
    print("forces left:", sorted((m, len(r)) for m, r, *_ in algebra(kept)), "| of the string:", sorted((m, len(r), w) for m, r, w in V.s.G))
    # the half of the sextet without partner, and any coloured field: charges against the lattice of the neutral fields
    col = [i for i in range(len(V.F)) if S[i, :2].any()]
    LN = co(V.w[ne])
    Hn = pari.mathnf(pari.matrix(*LN.shape, [int(z) for z in LN.ravel()]).mattranspose())
    Ln = np.array([[int(Hn[i, j]) for i in range(LN.shape[1])] for j in range(int(Hn.matsize()[1]))])
    R = Right()
    par = pairs(V, on, col, R)
    have = {x for p in par for x in p}
    left = [i for i in col if i not in have and V.mu[i] < 0]
    c = co(V.w)
    for i in left[:: 3]:
        p = [j for j in col if integer(Ln, -c[i] - c[j]) is not None]
        print("   ", V.name(i), round(float(V.mu[i]), 4), S[i].tolist(), "| partners by the charges of all the neutral fields:", C((V.name(j), round(float(V.mu[j]), 4)) for j in p).most_common(6))


def brake():
    """products with all fields, or all but one, among the five: what each outside field stops"""
    V, on = load()
    R, out = Right(), []
    w, r = V.w[on], V.R[on]
    for j in range(len(V.F)):
        k = integer(w[:-1], -V.w[j])
        if k is None:
            continue
        n = np.r_[k, 0]
        n = n - n.min()
        for s in range(3):
            N = 1 + int((n + s).sum())
            if N > 2 and R.ok(V.R[j] + (n + s) @ r, N):
                out.append((N, int(V.F[j]), V.name(j), round(float(V.mu[j]), 4), tuple((n + s).tolist())))
                break
    for x in sorted(out)[:12]:
        print("order", *x)
    if out:
        N, *_, n = min(out)
        u = np.full(5, .2)
        F = float(np.prod(u ** np.array(n)))
        for lam in (.1, 1, 10):
            s = (.0278 / (N - 1) / F / lam**2) ** (1 / (N - 2))               # V / g^2 = - mu s + lam^2 F s^(N-1)
            print("coefficient", lam, "| stop at sum phi^2 =", round(s, 3), "M_s^2, energy won / g^2", round(.0278 * s * (1 - 1 / (N - 1)), 5))


def down(sizes="0.05,0.43", seeds="0,1", tries="250"):
    from build_choose import Rule
    from build_pot20 import Full
    from scipy.optimize import minimize
    V = Full(11)
    Q = Rule(V.s)
    on = [V.at[int(Q.conj[i])] for i in FIVE]
    S, n = charged(V), len(V.F)
    z = np.flatnonzero((Q.hand == 0) & (np.arange(len(Q.p)) < Q.conj))
    K = np.array([Q.contact(i, Q.conj[V.F]) for i in z])
    mz = .1206
    col = S[:, :2].any(1)
    for size in map(float, sizes.split(",")):
        for sd in map(int, seeds.split(",")):
            rng = np.random.default_rng(sd)
            f = np.zeros(n, complex)
            f[on] = np.sqrt(size / 5) * np.exp(2j * np.pi * rng.random(5))
            for what, free in (("the five", np.array(on)), ("neutral", np.flatnonzero(V.neutral)), ("neutral and colour", np.flatnonzero(V.neutral | col)), ("every ordinary field", np.arange(n))):
                m = len(free)
                f[free] += .02 * np.sqrt(size) * (rng.normal(size=m) + 1j * rng.normal(size=m)) * (what != "the five")

                def fun(x, free=free, m=m, size=size):
                    h = np.zeros(n, complex)
                    h[free] = x[:m] + 1j * x[m:]
                    v, g = V.value(h, True)
                    o = max((np.abs(h)**2).sum() - size, 0)
                    g = g[free] + 10 * o * h[free]
                    return v + 5 * o * o, 2 * np.r_[g.real, g.imag]
                r = minimize(fun, np.r_[f[free].real, f[free].imag], jac=True, method="L-BFGS-B", options=dict(maxiter=int(tries), ftol=1e-12))
                f = np.zeros(n, complex)
                f[free] = r.x[:m] + 1j * r.x[m:]
                u = np.abs(f)**2
                big = np.flatnonzero(u > 1e-3 * size)
                kept = V.s.roots[(np.abs(V.s.roots @ V.P[big].T) < 1e-6).all(1)]
                own = np.round(2 * kept @ np.array(V.p.S).T).astype(int)
                eig = mz + K @ u
                print(f"size {size} draw {sd} {what}: V/g^2 {r.fun:.5f} sum {u.sum():.3f} steps {r.nit} | on {len(big)}", dict(C({a: round(float(u[[i for i in range(n) if V.name(i) == a]].sum()), 3) for a in sorted({V.name(i) for i in big})})), "| roots left", len(kept), "ours: colour", int((own[:, :2].any(1) & ~own[:, 3].astype(bool)).sum()), "weak", int((own[:, 3] != 0).sum()), "| least mass^2 of the division scalars, diagonal", round(float(eig.min()), 4), flush=True)
                pickle.dump(f, open(f"local/eleven/down_{size}_{sd}_{what.replace(' ', '_')}.pkl", "wb"))


def moved(V, f, roots, cartan):
    """rows: change of f under every real generator of the roots given (both directions) and of the directions of CARTAN"""
    T, n = [1j * (V.P @ c) * f for c in cartan], len(f)
    for j, i, e, r in V.E:
        if not any(np.abs(np.abs(r @ x) - 2) < 1e-6 and np.abs(np.abs(r) - np.abs(x)).max() < 1e-6 for x in roots):
            continue
        for ph in (1, 1j):
            d = np.zeros(n, complex)
            np.add.at(d, j, ph * e * f[i])
            np.add.at(d, i, -np.conj(ph) * e * f[j])
            T.append(d)
    T = np.array(T)
    return np.c_[T.real, T.imag]


def forces(*names):
    """forces left at a point of down, whatever its orientation: generators that do not move it"""
    from build_pot20 import Full
    V = Full(11)
    S = np.array(V.p.S)
    r = [x for x in V.s.roots if x @ np.random.default_rng(0).normal(size=33) > 0]
    lab = {}
    for m, x, w in V.s.G:
        sp = np.linalg.pinv(x) @ x
        q = np.round(2 * x @ S.T).astype(int)
        nm = "colour SU(4)" if m == "D3" else "weak" if q[:, 3].any() else "right" if q[:, 2].any() else f"{m}@{w}"
        lab[nm + str(sum(k.startswith(nm) for k in lab))] = [y for y in r if np.abs(y - y @ sp).max() < 1e-6], x
    for p in names:
        f = pickle.load(open(p, "rb"))
        f[np.abs(f) < 1e-3] = 0
        out = {}
        for nm, (y, x) in lab.items():
            if nm.startswith("A7"):
                continue
            T = moved(V, f, y, np.linalg.qr(x.T)[0].T)
            out[nm] = len(T) - int((np.linalg.svd(T, compute_uv=False) > 1e-3).sum()), 2 * len(y) + len(x)
        allT = moved(V, f, [z for nm, (y, x) in lab.items() for z in y], np.linalg.svd(np.vstack([V.P, V.s.roots]), full_matrices=False)[2][:22])
        print(p.split("/")[-1][:-4], "| generators untouched, of", {k: v for k, v in out.items()}, "| all together", len(allT) - int((np.linalg.svd(allT, compute_uv=False) > 1e-3).sum()), "of", len(allT), flush=True)


def steep():
    """least mean mass^2 over directions with D = F = 0, when the coloured weights are allowed too"""
    from build_choose import Rule, least
    V, on = load()
    Q, S = Rule(V.s), charged(V)
    m = np.full(len(Q.p), np.nan)
    m[V.F], m[Q.conj[V.F]] = V.mu, V.mu
    n = np.array([int(Q.conj[i]) for i in V.F])                              # position in V.F -> index of the good hand in Q
    back = {int(j): i for i, j in enumerate(n)}
    col = S[:, :2].any(1)
    from build_pot20 import Full
    X = Full(11)
    for nm, g in (("neutral", V.neutral), ("neutral, colour and electric charge", ~S[:, 3].astype(bool) & ~V.eight), ("every field", ~V.eight | V.eight)):
        d = least(Q, m, n[np.flatnonzero(g)], 1500)
        x = [(back[int(i)], float(u)) for i, u in zip(d.at, d.x, strict=True) if u > 1e-9]
        f = np.zeros(len(V.F), complex)
        for i, u in x:
            f[i] = np.sqrt(u)
        X.use = 0 * X.mu
        print(nm, "| least mean mass^2", round(d.fun, 4), "| tree energy of that direction", round(X.value(f), 4), "| colour on", sum(bool(col[i]) for i, _ in x))
        for (a, c), k in sorted(C(((V.name(i), round(float(V.mu[i]), 4)), round(u, 3)) for i, u in x).items()):
            print("      ", k, "weights", *a, "share", c)
        pickle.dump(f, open(f"local/eleven/steep_{nm.split(',')[0].replace(' ', '_')}{int(',' in nm)}.pkl", "wb"))


def matter():
    """fermions with the five on: masses at first order, light content by kind, top and its partners"""
    V, on = load()
    p = V.p
    H = [int(V.F[i]) for i in on]
    al = np.arange(len(p.f))
    T = p.terms(al, al, H)
    kind = {}
    for k, v in p.F.items():
        for i in v:
            kind[int(i)] = k
    sm = np.round(2 * p.f @ np.array(p.S).T).astype(int)
    col = lambda i: kind.get(int(i), "-")
    print("fermions", len(al), "by kind", {k: len(v) for k, v in p.F.items()})
    M = collections.defaultdict(list)
    for i, j, l in T:
        if i < j:
            M[H.index(l)].append((int(i), int(j)))
    for a, v in sorted(M.items()):
        print("field", FIVE[a], "gives mass to pairs:", C(tuple(sorted((col(i), col(j)))) for i, j in v).most_common(8))
    A = np.zeros((len(al),) * 2)
    rng = np.random.default_rng(0)
    for i, j, _l in T:
        if i < j:
            A[i, j] = A[j, i] = rng.uniform(.5, 1.5)
    for k, v in p.F.items():
        r = np.linalg.matrix_rank(A[v]) if len(v) else 0
        print("   kind", k, len(v), "with mass", r, "light", len(v) - r)
    n, rank, t = p.tops()
    print("top couplings at first order", n, "ranks by Higgs weight", rank)
    by = collections.defaultdict(list)
    for i, j, l in t:
        by[l].append((int(i), int(j)))
    for l, v in sorted(by.items()):  # noqa: B007
        mult = [V.name(x) for x in range(len(V.F)) if V.F[x] == l] or [V.name(V.at[int(l)])] if l in V.at else ["?"]
        print("  Higgs", int(l), mult[0], "mass^2", round(float(V.mu[V.at[int(l)]]), 4) if l in V.at else None, "|", [(i, j, "u heavy" if A[j].any() else "u light", "Q heavy" if A[i].any() else "Q light") for i, j in v])
    # the d of the same (4b,1,2): same charges up to a root of the right-handed force
    R_ = V.g.all[4]
    for j in sorted({j for v in by.values() for _, j in v}):
        d = [int(x) for x in al if (p.fr[x] == p.fr[j]).all() and (np.abs(p.f[x] - p.f[j] - R_).max() < 1e-6 or np.abs(p.f[x] - p.f[j] + R_).max() < 1e-6)]
        print("   u", j, "its d", [(x, col(x), "heavy with " + str([(col(y), int(y)) for y in np.flatnonzero(A[x])]) if A[x].any() else "light") for x in d])
    for k in ("L", "d"):
        for i in p.F[k]:
            if A[i].any():
                print("   ", k, int(i), "heavy with", [(col(y), sm[y].tolist()) for y in np.flatnonzero(A[i])])


def count(*names):
    """for a string K:NUM, K:NUM= (exact masses) or flip:J: steepest D = F = 0 direction with every ordinary field, and its count C + products - fermion pairs"""
    import build_choose as B
    for nm in names:
        k, num = nm.rstrip("=").split(":")
        s, pl = B.flip(num) if k == "flip" else B.place(k, num)
        Q = B.Rule(s)
        n = len(Q.p)
        good = np.flatnonzero(Q.hand == 6)
        m, memo, part = np.full(n, np.nan), {}, {}
        from scipy.sparse.csgraph import connected_components
        _, comp = connected_components(Q.root)
        for i in good:
            if comp[i] not in memo:
                memo[comp[i]] = Q.mass(i)
            m[i], _, part[int(i)] = memo[comp[i]]
        rule_ = m.copy()
        if nm.endswith("="):
            for z in pickle.load(open(f"local/loop20/masses_{k}_{num}_8_0.pkl", "rb")):
                m[z["members"] + z["conj"]] = z["m2"]
        ch = np.round(2 * Q.p @ pl.S.T).astype(int)
        r8 = B.strong(s)
        hid = np.abs(Q.p @ r8.T).max(1) > 1e-6
        zero = (ch == 0).all(1) & ~hid
        out = []
        for g in (good[zero[good]], good):
            d = B.least(Q, m, g, 400)
            if d is None:
                out.append((None, "none"))
                continue
            on, u = d.at[d.x > 1e-9], d.x[d.x > 1e-9]
            what = "".join(a for a, c in (("colour ", ch[on][:, :2].any()), ("weak ", ch[on][:, 3].any()), ("electric or right ", ch[on][:, 2].any()), ("SU(8) ", hid[on].any())) if c)
            tree = Q.root[np.ix_(on, on)].any()
            P = Q.N.sum(1) / 2
            cnt = 2 * float(u @ (Q.C[on] + P[on] - Q.F[on])) + float(u @ np.array([part[int(i)] for i in on]))
            out.append((round(d.fun, 4), what or "neutral only", len(on), "by the rule", round(float(u @ rule_[on]), 4), "2 x (C + products - pairs) + division", round(cnt * B.U, 4), "per field C, products, pairs", [(int(Q.C[i]), int(P[i]), int(Q.F[i])) for i in on][:5], "two joined by a force" if tree else ""))
        print(nm, "| neutral only:", out[0][0], "| every ordinary field:", *out[1], flush=True)


def signs():
    """coloured fields and Higgs of the four strings with exact masses: average C, products and fermion pairs by sign"""
    import build_choose as B
    rows = collections.defaultdict(list)
    for nm in ("9:0", "10:0", "11:0"):
        k, num = nm.split(":")
        s, pl = B.place(k, num)
        Q = B.Rule(s)
        for z in pickle.load(open(f"local/loop20/masses_{k}_{num}_8_0.pkl", "rb")):
            v = np.array(z["members"])
            v = v if Q.hand[v[0]] >= 0 else Q.conj[v]
            if Q.hand[v[0]] == 0:
                continue
            ch = np.round(2 * Q.p[v] @ pl.S.T).astype(int)
            kind = "colour" if ch[:, :2].any() else "Higgs" if ch[:, 3].any() else None
            if kind:
                tot = Q.p[Q.hand == 6].sum(0)
                rows[kind, z["m2"] > 0].append((Q.C[v[0]], Q.N[v[0]].sum() / 2, Q.F[v[0]], Q.p[v[0]] @ tot / 2, Q.scalars(v[0])[1], z["m2"] / B.U))
    for a, r in sorted(rows.items()):
        print(a[0], "positive" if a[1] else "negative", len(r), "| mean C, products, fermion pairs, anomalous part, division part, mass x 48 pi^2:", np.mean(r, 0).round(2).tolist())


def anyfull(k, num):
    """Full potential of build_pot20 for any stored string, one-loop masses exact if they are on disk, by the rule if not"""
    import build_choose as B
    from build_pot20 import ONE, Full, Pot
    s, pl = B.place(k, num)
    Q = B.Rule(s)
    m = np.full(len(Q.p), np.nan)
    try:
        for z in pickle.load(open(f"local/loop20/masses_{k}_{num}_8_0.pkl", "rb")):
            m[z["members"] + z["conj"]] = z["m2"]
    except FileNotFoundError:
        pass
    exact = not np.isnan(m).any()
    if not exact:
        from scipy.sparse.csgraph import connected_components
        _, comp = connected_components(Q.root)
        for c in range(comp.max() + 1):
            v = np.flatnonzero(comp == c)
            m[v] = Q.mass(v[0])[0]
        m = np.where(Q.hand < 0, m[Q.conj], m)

    class Mid(Pot):
        def __init__(self, *_a):
            self.s, self.p = s, pl
            self.F = np.flatnonzero(pl.br[:, 6:].sum(1) == 6)
            self.P, self.R, self.mu = pl.b[self.F], pl.br[self.F], m[self.F]
            self.at = {int(i): n for n, i in enumerate(self.F)}
            self.w = np.round(72 * self.P).astype(int)
            self.key = {tuple(a) + tuple(b): i for i, (a, b) in enumerate(zip(self.w, self.R, strict=True))}
            self.three = []
            for i, j in itertools.combinations(range(len(self.F)), 2):
                l = self.key.get(tuple(-self.w[i] - self.w[j]) + tuple(ONE - self.R[i] - self.R[j]))
                if l is not None and l > j:
                    self.three.append((i, j, l))
            self.S = np.round(2 * self.P @ np.array(pl.S).T).astype(int)
            self.hid = np.abs(self.P @ B.strong(s).T).max(1) > 1e-6
            self.neutral = (self.S == 0).all(1) & ~self.hid

    class Any(Full, Mid):
        pass
    return Any(k), Q, m, exact


def labels(V):
    r = [x for x in V.s.roots if x @ np.random.default_rng(0).normal(size=33) > 0]
    lab = {}
    for m, x, w in V.s.G:
        sp, q = np.linalg.pinv(x) @ x, np.round(2 * x @ np.array(V.p.S).T).astype(int)
        nm = "colour SU(4)" if q[:, :2].any() else "weak" if q[:, 3].any() else "right" if q[:, 2].any() else f"{m}@{w}"
        nm += "'" * sum(k.startswith(nm) for k in lab)
        lab[nm] = [y for y in r if np.abs(y - y @ sp).max() < 1e-6], x
    return lab


def follow(name, sizes="0.05,0.15,0.43", seed="0", tries="250"):
    from scipy.optimize import minimize
    k, num = name.split(":")
    V, Q, m, exact = anyfull(k, num)
    n, S, lab = len(V.F), V.S, labels(V)
    z = np.flatnonzero((Q.hand == 0) & (np.arange(len(Q.p)) < Q.conj))
    K = np.array([Q.contact(i, Q.conj[V.F]) for i in z])
    c = np.array([Q.contact(i, z) for i in z]) + 1.5 * (Q.root[np.ix_(z, z)] | Q.root[np.ix_(z, Q.conj[z])]) + 3 * np.eye(len(z))
    c = (c + c.T) / 2
    own = np.eye(len(z)) * np.diag(c) / 4 + (c - np.diag(np.diag(c))) / 2    # V = sum_ij own u_i u_j
    zs = np.round(2 * Q.p[z] @ np.array(V.p.S).T).astype(int)
    zn = (zs == 0).all(1) & (np.abs(Q.p[z] @ np.vstack([r for _, r, w in V.s.G if w == 2]).T).max(1) < 1e-6)
    print(name, "one-loop masses", "exact" if exact else "by the rule", "| ordinary fields", n, "neutral", int(V.neutral.sum()), "| division scalars", len(z), "neutral", int(zn.sum()), "charged under ours", int((zs != 0).any(1).sum()), "| products", len(V.three), "| K with coloured fields, least", round(float(K[:, S[:, :2].any(1)].min()), 3))
    col = S[:, :2].any(1)
    for size in map(float, sizes.split(",")):
        rng = np.random.default_rng(int(seed))
        for what, free, dv in (("neutral", V.neutral, False), ("neutral + division", V.neutral, True), ("with colour", V.neutral | col, True), ("everything", col | True, True)):
            best = None
            for _ in range(2):
                a = np.flatnonzero(free)
                q, l = len(a), len(z)
                x0 = .3 * np.sqrt(size / q) * rng.normal(size=2 * q + l)

                def fun(x, a=a, q=q, size=size, dv=dv):
                    h = np.zeros(n, complex)
                    h[a] = x[:q] + 1j * x[q:2 * q]
                    e = x[2 * q:] * dv
                    u, t = np.abs(h)**2, e**2
                    v, g = V.value(h, True)
                    v += m[z] @ t + t @ K @ u + t @ own @ t
                    g = g + (t @ K) * h
                    ge = 2 * e * (m[z] + K @ u + 2 * own @ t)
                    o = max(u.sum() + t.sum() - size, 0)
                    g = g[a] + 10 * o * h[a]
                    return v + 5 * o * o, np.r_[2 * g.real, 2 * g.imag, ge + 20 * o * e]
                r = minimize(fun, x0, jac=True, method="L-BFGS-B", options=dict(maxiter=int(tries), ftol=1e-12))
                if best is None or r.fun < best[0]:
                    best = r.fun, r.x, a, q
            v, x, a, q = best
            f = np.zeros(n, complex)
            f[a] = x[:q] + 1j * x[q:2 * q]
            t = x[2 * q:]**2 * dv
            u = np.abs(f)**2
            f[u < 1e-4 * size] = 0
            out = {}
            for nm, (y, w) in lab.items():
                T = moved(V, f, y, np.linalg.qr(w.T)[0].T)
                left = len(T) - int((np.linalg.svd(T, compute_uv=False) > 1e-3).sum())
                hit = [i for i in np.flatnonzero(t > 1e-4 * size) if np.abs(Q.p[z[i]] @ w.T).max() > 1e-6]
                out[nm] = f"{left}/{2 * len(y) + len(w)}" + ("*" if hit else "")
            # the coloured and weak fields that stay off: diagonal mass
            d = u @ V.P / 2
            dm = V.mu + V.P @ d + t @ K
            off = lambda g, dm=dm, u=u, size=size: round(float(dm[g & (u < 1e-4 * size)].min()), 4)
            print(f"  size {size} {what}: V/g^2 {v:.5f} | ordinary {u.sum():.3f} (right breakers {u[col & True].sum():.3f} Higgs {u[~col & (S[:, 3] != 0)].sum():.3f}) division {t.sum():.3f} | generators untouched", out, "| least diagonal mass^2 of fields off: colour", off(col), "weak", off(~col & (S[:, 3] != 0)), flush=True)
            pickle.dump((f, t, z), open(f"local/eleven/follow_{k}_{num}_{size}_{what.replace(' ', '')}.pkl", "wb"))


if __name__ == "__main__":
    dict(partner=partner, rest=rest, brake=brake, down=down, forces=forces, steep=steep, matter=matter, count=count, signs=signs, follow=follow)[sys.argv[1]](*sys.argv[2:])
