# ruff: noqa: E501, E731, E741, N803, N806
"""build-fallen: a string of two operations after its first fall (report build-fallen.md)

content K:NUM       : every scalar multiplet (ordinary and of the division) and fermion multiplet by forces, with masses
hand K:NUM          : breakers of SU(4): what they carry, columns, who pulls them; products that tell top from bottom; the extra sextets
fall K:NUM CAPS SEEDS : the descent, scalars of the division included
flow K:NUM SEEDS STOPS SMALL FREEZE : the same by steepest descent in time, without a cap
higgs K:NUM SIZES   : masses of Higgs, breakers and charged fields along the first group
split K:NUM         : fourth-order products that tell top from bottom
brake K:NUM         : pair of breakers with one and two columns; order of the product of the first group
lowest K:NUM        : exact against rule, and what the first group breaks
"""
import collections
import os
import pickle
import sys

import numpy as np
from build_readafter import first, name, places, simple

C = collections.Counter
DIR = "local/fallen/"


def load(nm):
    """string, rule object, masses (exact where on disk, copied to multiplets with the same labels), set of multiplets that are exact, multiplet of each scalar"""
    import build_onetest as O
    from build_choose import Rule, string
    s = string(*nm.split(":"))
    Q = Rule(s)
    r, comp = O.rule_masses(s, Q)
    cp = np.array([min(comp[i], comp[Q.conj[i]]) for i in range(len(r))])
    m, done, t = r.copy(), set(), s.out["f"][0].sum(0)
    rep = {c: np.flatnonzero(cp == c) for c in sorted(set(cp))}
    sig = {c: (len(v), round(float(r[v[0]]), 4), round(abs(float(Q.p[v[0]] @ t)), 2), abs(int(Q.hand[v[0]]))) for c, v in rep.items()}
    L = []
    for part in (0, 7):                                                     # 7: run of this pass
        f = f"local/loop20/masses_{nm.replace(':', '_')}_8_{part}.pkl"
        L += pickle.load(open(f, "rb")) if os.path.exists(f) else []
    own = {cp[z["i"]]: z["m2"] for z in L}
    for c, v in rep.items():
        x = own.get(c, next((y for d, y in own.items() if sig[d] == sig[c]), None))
        if x is not None:
            m[v] = x
            done.add(c)
    return s, Q, m, r, cp, done


def site(s, Q, on):
    """first place with three families whose colour is an SU(4) or SU(3) out of SU(8), charge allowed inside an SU(2)"""
    for x in places(s, Q.p[on] if len(on) else None, True)[0]:
        if x[4] is not None and x[4][3].sol and x[0] != "A7":
            a, b, c, P = x[4]
            k = [2 * float(y @ y) for y, _ in P.sol]
            return a, b, c, P.sol[int(np.argmin(k))][0], P.total
    return None


def blocks(s, a, c, y):
    """simple factors with our names"""
    out = []
    for X in simple(np.array(s.roots)):
        n = "4c" if np.abs(X - a).max(1).min() < 1e-6 else "L" if np.abs(X - c).max(1).min() < 1e-6 else "R" if len(X) == 2 and abs(y @ X[0]) > .1 else name(X)
        out.append((n + "'" * sum(z[0].startswith(n) for z in out), X))
    return out


DIM = {"A3": {0: "1", 1: "4", 2: "6"}}


def rep(v, B):
    """multiplet with weights v (rows), as dimension under each block it feels"""
    out = []
    for n, X in B:
        k = {tuple(np.round(x @ np.linalg.pinv(X) @ X, 4) + 0.) for x in v}
        if len(k) > 1:
            out.append(f"{n}:{len(k)}")
    return " ".join(out) or "singlet"


def content(nm):
    from scipy.sparse.csgraph import connected_components
    s, Q, m, r, cp, done = load(nm)
    N = np.flatnonzero(Q.hand == 6)
    bad = (Q.N[np.ix_(N, N)] > 0) | Q.root[np.ix_(N, N)]
    g = first(Q.p[N], m[N], bad)
    on = N[np.flatnonzero(g[2] > 1e-6)]
    a, b, c, y, tot = site(s, Q, on)
    B = blocks(s, a, c, y)
    print("STRING", nm, "| forces", [(n, len(X)) for n, X in B], "| first group", round(g[0], 5), [(int(i), round(float(m[i]), 4)) for i in on], "| k_Y", round(2 * float(y @ y), 3))
    hyp = lambda v: sorted({round(float(x), 2) + 0. for x in v @ y})
    K = sum(u * Q.contact(i, np.arange(len(Q.p))) for i, u in zip(on, g[2][np.searchsorted(N, on)], strict=True))
    for k, what in ((6, "ordinary scalars"), (0, "scalars of the division")):
        print(what)
        C_ = C()
        for c_ in sorted(set(cp[Q.hand == k]), key=lambda c_: m[cp == c_][0]):
            v = np.flatnonzero((cp == c_) & (Q.hand == k))
            v = [i for i in v if k or i <= Q.conj[i] or True]
            n0 = int(((np.abs(Q.p[v] @ y) < 1e-6) & (np.abs(Q.p[v] @ np.array([a, b, c]).T).max(1) < 1e-6)).sum())
            C_[rep(Q.p[v], B), round(float(m[v[0]]), 4), "exact" if c_ in done else "rule", len(v), n0, tuple(int(x) for x in Q.sec[v[0]]), tuple(sorted({round(float(x), 3) + 0. for x in K[v]})) if not k else ""] += 1
        for z, n in sorted(C_.items(), key=lambda q: q[0][1]):
            print("   ", n, "x", z[0], "| mass^2", z[1], z[2], "| states", z[3], "neutral", z[4], "| sector", z[5], "| K along the group" if z[6] else "", z[6])
    f, rf, sf = s.out["f"]
    w = np.round(72 * f).astype(int)
    at = {tuple(a_) + tuple(b_): i for i, (a_, b_) in enumerate(zip(w.tolist(), rf.tolist(), strict=True))}
    M = np.zeros((len(f), len(f)), bool)
    for x in np.round(72 * np.array(s.roots)).astype(int):
        for i in range(len(f)):
            j = at.get(tuple((w[i] + x).tolist()) + tuple(rf[i].tolist()))
            if j is not None:
                M[i, j] = True
    _, cf = connected_components(M)
    print("fermions of one hand")
    D = C((rep(f[cf == j], B), int((cf == j).sum()), tuple(int(x) for x in sf[cf == j][0]), str(hyp(f[cf == j]))) for j in range(cf.max() + 1))
    for z, n in sorted(D.items(), key=str):
        print("   ", n, "x", z[0], "| states", z[1], "| sector", z[2], "| Y", z[3])


def table(Q, z):
    """quartic among the division scalars z as build_eleven.follow takes it: V = sum own_ij u_i u_j (units g^2), sizes^2 u, without mixtures of two different pairs"""
    c = np.array([Q.contact(i, z) for i in z]) + 1.5 * (Q.root[np.ix_(z, z)] | Q.root[np.ix_(z, Q.conj[z])]) + 3 * ((z[:, None] == z) | (Q.conj[z][:, None] == z))
    c = (c + c.T) / 2
    return np.eye(len(z)) * np.diag(c) / 4 + (c - np.diag(np.diag(c))) / 2


def pull(Q, K, v, ban=None, limit=20):
    """least sum u K on fields v with charge zero, sum u = 1, and no two fields in BAN together: (value, bound, u)"""
    bad = np.zeros((len(v), len(v)), bool) if ban is None else ban
    return first(Q.p[v], K, bad, limit=limit)


def hand(nm):
    """step 1: what the breakers carry, columns, who can pull them down, top against bottom, the extra sextets"""
    s, Q, m, r, cp, done = load(nm)
    N = np.flatnonzero(Q.hand == 6)
    bad = (Q.N[np.ix_(N, N)] > 0) | Q.root[np.ix_(N, N)]
    g = first(Q.p[N], m[N], bad)
    on = N[np.flatnonzero(g[2] > 1e-6)]
    a, b, c, y, tot = site(s, Q, on)
    B = blocks(s, a, c, y)
    X4, R = dict(B)["4c"], dict(B)["R"]
    z = np.flatnonzero(Q.hand == 0)
    ours = np.array([a, b, c, y])
    neu = lambda v: v[np.abs(Q.p[v] @ ours.T).max(1) < 1e-6]
    T = Q.p @ X4[0]
    col = np.array([np.abs(Q.p[i] @ X4.T).max() > 1e-6 for i in range(len(Q.p))])
    nz, nN = neu(z), neu(N)
    br, xs = nz[col[nz]], nz[~col[nz]]
    print("STRING", nm, "| division scalars", len(z), "neutral for SU(3) x SU(2) x Y", len(nz), "of them under SU(4)", len(br), "| ordinary neutral", len(nN), "under SU(4)", int(col[nN].sum()))
    big = dict(B).get("A7")
    print("   scalars under SU(4) by length:", C((rep(Q.p[cp == cp[i]], B), int(Q.hand[i])) for i in range(len(Q.p)) if col[i] and i == np.flatnonzero(cp == cp[i])[0]))
    for i in br:
        print("   breaker", int(i), rep(Q.p[cp == cp[i]], B), "conjugate", int(Q.conj[i]), "mass^2", round(float(m[i]), 4), "| roots it breaks, by block", {n: int((np.abs(Xx @ Q.p[i]) > 1e-6).sum()) for n, Xx in B}, "| opposite charge to", [int(j) for j in br if np.abs(Q.p[i] + Q.p[j]).max() < 1e-6 and j != Q.conj[i]])
    # columns: a second state of the same table, other colour and other right-handed index, no root between them
    for i in br:
        if i > Q.conj[i]:
            continue
        mate = [j for j in z if cp[j] == cp[i] and not Q.root[i, j] and not Q.root[i, Q.conj[j]] and j not in (i, Q.conj[i]) and np.abs((Q.p[j] + Q.p[i]) @ R.T).max() < 1e-6]
        seen = C()
        for j in mate:
            e = table(Q, np.array([i, j]))
            seen[round(float(Q.p[i] @ Q.p[j]), 2), round(e[0, 0], 4), round((e.sum()) / 4, 4)] += 1
        print("   columns of", int(i), "(p.p, quartic with one column, with two equal columns): number", dict(seen), "-> the lower one wins")
    for what, v in (("ordinary neutral", nN), ("neutral of the division, other table", xs), ("both", np.r_[nN, xs])):
        for i in [i for i in br if i < Q.conj[i]]:
            K = Q.contact(i, v)
            bn = (Q.N[np.ix_(v, v)] > 0) | Q.root[np.ix_(v, v)]
            e = pull(Q, K, v, bn)
            print("   pull on breaker", int(i), "by", what, "| single K least", round(float(K.min()), 3), "most", round(float(K.max()), 3), "| least with charge zero", None if e is None else (round(e[0], 4), round(e[1], 4)), [] if e is None else [(int(v[q]), round(float(e[2][q]), 2)) for q in np.flatnonzero(e[2] > 1e-6)], flush=True)
    H = [i for i in N if m[i] < -.09 and np.abs(Q.p[i] @ c) > .5]
    for i in H[:1] + H[-1:]:
        for what, v in (("neutral of the division", xs), ("breakers", br)):
            K = np.array([Q.contact(j, [i])[0] for j in v])
            print("   Higgs", int(i), "K with", what, "values", dict(C(np.round(K, 3).tolist())), flush=True)
    f, rf, sf = s.out["f"]
    w = np.round(72 * f).astype(int)
    R4 = lambda v: np.abs(v @ X4.T).max(1) > 1e-6
    L = np.round(f @ X4.T).astype(int)
    six = R4(f) & ((f @ np.linalg.pinv(X4) @ X4)**2).sum(1).round(3).__eq__(1.0)
    FR = R4(f) & (np.abs(f @ R[0]) > .5) & ~six
    FL = R4(f) & (np.abs(f @ c) > .5) & ~six
    del L, T, big, tot
    for what, e1, e2 in (("F_R . sextet . scalar", FR, six), ("F_L . sextet . scalar", FL, six), ("F_L . F_R . scalar", FL, FR), ("sextet . sextet . scalar", six, six)):
        n = C()
        for i in np.flatnonzero(e1):
            for j in np.flatnonzero(e2):
                h = Q.at.get(tuple((w[i] + w[j]).tolist()) + tuple((rf[i] + rf[j]).tolist()))
                if h is not None:
                    n[rep(Q.p[cp == cp[h]], B), "division" if Q.hand[h] == 0 else "ordinary", "sectors", int(sf[i][0]), int(sf[j][0])] += 1
        print("  ", what, dict(n), flush=True)
    rng = np.random.default_rng(0)
    for what, v in (("first group", on), ("every ordinary neutral", nN), ("the same and the neutral of the division", np.r_[nN, xs]), ("the same and the breakers", np.r_[nN, xs, br])):
        M = np.zeros((len(f), len(f)))
        for h in set(v.tolist()) | {int(Q.conj[i]) for i in v}:
            for x in range(len(f)):
                j = at.get(tuple((Q.w[h] - w[x]).tolist()) + tuple((Q.r[h] - rf[x]).tolist())) if (at := hand.__dict__.setdefault("at", {tuple(p.tolist()) + tuple(q.tolist()): i for i, (p, q) in enumerate(zip(w, rf, strict=True))})) else None
                if j is not None:
                    M[x, j] = M[j, x] = rng.uniform(.5, 1.5)
        S_ = np.flatnonzero(six)
        print("   sextets", len(S_) // 6, "| mass from", what, "| sextets without mass", (len(S_) - np.linalg.matrix_rank(M[S_])) / 6, flush=True)


class Fall:
    """tree level to fourth order and one-loop masses of the origin: ordinary fields with every sign (build_pot20.Full), scalars of the division by sizes (K and own table)"""
    def __init__(self, nm):
        from build_eleven import anyfull
        self.s, self.Q, self.m, _, self.cp, self.done = load(nm)
        V, _, _, _ = anyfull(*nm.split(":"))
        Q, N = self.Q, np.flatnonzero(self.Q.hand == 6)
        bad = (Q.N[np.ix_(N, N)] > 0) | Q.root[np.ix_(N, N)]
        g = first(Q.p[N], self.m[N], bad)
        self.on, self.part = N[np.flatnonzero(g[2] > 1e-6)], g[2][g[2] > 1e-6]
        a, b, c, y, self.tot = site(self.s, Q, self.on)
        self.ours, self.B = np.array([a, b, c, y]), blocks(self.s, a, c, y)
        self.V, self.o = V, Q.conj[V.F]                                     # index in Q of every ordinary field of V
        assert np.abs(Q.p[self.o] + V.P).max() < 1e-6 or np.abs(Q.p[self.o] - V.P).max() < 1e-6
        V.mu = self.m[self.o]
        V.use = V.mu
        z = np.flatnonzero((Q.hand == 0) & (np.arange(len(Q.p)) < Q.conj))
        self.z, self.K, self.T, self.mz = z, np.array([Q.contact(i, self.o) for i in z]), table(Q, z), self.m[z]
        self.kind = np.array([self.what(i) for i in np.r_[self.o, z]])

    def what(self, i):
        Q = self.Q
        k = rep(Q.p[self.cp == self.cp[i]], self.B)
        neu = np.abs(self.ours @ Q.p[i]).max() < 1e-6
        if k.startswith("4c") and "R" in k and not Q.hand[i]:
            return "breaker, right column" if neu else "breaker, other"
        if "L" in k and "A7" not in k and "4c" not in k:
            return "Higgs"
        if "4c" in k:
            return "coloured"
        return ("neutral " if neu else "charged ") + ("X" if not Q.hand[i] else "ordinary")

    def energy(self, h, t, grad=False):
        u = np.abs(h)**2
        v, g = self.V.value(h, True)
        v += self.mz @ t + t @ self.K @ u + t @ self.T @ t
        return (v, g + (t @ self.K) * h, self.mz + self.K @ u + 2 * self.T @ t) if grad else v

    def bottom(self, size, free, seed=0, tries=300, start=None):
        """least energy with sum of sizes^2 at most SIZE on the fields FREE (bool over ordinary + division)"""
        from scipy.optimize import minimize
        n, rng = len(self.o), np.random.default_rng(seed)
        a, d = np.flatnonzero(free[:n]), np.flatnonzero(free[n:])
        q, l = len(a), len(d)

        def fun(x):
            h, e = np.zeros(n, complex), np.zeros(len(self.z))
            h[a], e[d] = x[:q] + 1j * x[q:2 * q], x[2 * q:]
            v, g, ge = self.energy(h, e**2, True)
            o = max((np.abs(h)**2).sum() + (e**2).sum() - size, 0)
            g = g[a] + 20 * o * h[a]
            return v + 10 * o * o, np.r_[2 * g.real, 2 * g.imag, 2 * e[d] * (ge[d] + 20 * o)]
        x0 = .1 * np.sqrt(size / (q + l)) * rng.normal(size=2 * q + l) if start is None else start
        r = minimize(fun, x0, jac=True, method="L-BFGS-B", options=dict(maxiter=tries, ftol=1e-13, gtol=1e-8))
        h, e = np.zeros(n, complex), np.zeros(len(self.z))
        h[a], e[d] = r.x[:q] + 1j * r.x[q:2 * q], r.x[2 * q:]
        return r.fun, h, e**2, r.nit

    def tell(self, h, t, size):
        u = np.r_[np.abs(h)**2, t]
        k = {x: round(float(u[self.kind == x].sum()), 4) for x in sorted(set(self.kind)) if u[self.kind == x].sum() > 1e-4 * size}
        i = np.flatnonzero(u > .01 * size)
        w = self.Q.p[np.r_[self.o, self.z]][i]
        H = np.array(self.s.roots)
        H = H[np.abs(H @ w.T).max(1) < 1e-6]
        _, g, ge = self.energy(h, t, True)
        d = np.r_[self.V.mu + (np.abs(h)**2 @ self.V.P / 2) @ self.V.P.T + t @ self.K, ge]
        off = {x: round(float(d[(self.kind == x) & (u < 1e-4 * size)].min()), 4) for x in sorted(set(self.kind)) if ((self.kind == x) & (u < 1e-4 * size)).any()}
        return f"on {k} | fields on {len(i)} | forces left {'+'.join(sorted(name(x) for x in simple(H)))} | least diagonal mass^2 of what is off {off}"


def fall(nm, sizes="0.05,0.1,0.2,0.4", seeds="0,1"):
    """the descent with every field free, and with the neutral ordinary ones only, at several caps of sum phi^2"""
    F = Fall(nm)
    n = len(F.o)
    print("STRING", nm, "ordinary", n, "division", len(F.z), "| kinds", dict(C(F.kind.tolist())), flush=True)
    for size in map(float, sizes.split(",")):
        for what, free in (("neutral ordinary", F.kind == "neutral ordinary"), ("everything", np.ones(len(F.kind), bool))):
            for sd in map(int, seeds.split(",")):
                v, h, t, k = F.bottom(size, free, sd)
                pickle.dump((h, t), open(DIR + f"fall_{nm.replace(':', '_')}_{size}_{what.split()[0]}_{sd}.pkl", "wb"))
                print(f"  cap {size} {what} start {sd}: V/g^2 {v:.6f} steps {k} | sum {(np.abs(h)**2).sum() + t.sum():.3f} |", F.tell(h, t, size), flush=True)


def flow(nm, seeds="0,1,2,3", stops="0.05,0.1,0.2,0.4,0.8", small="1e-4", freeze=""):
    """steepest descent in time from small random sizes, every field free, no cap: what is on when the sum of sizes^2 passes each stop.  FREEZE: kinds held at zero"""
    F = Fall(nm)
    n, held = len(F.o), np.array([any(w and w in k for w in freeze.split("+")) for k in F.kind])
    print("STRING", nm, "small", small, "held at zero:", freeze or "nothing", flush=True)
    for sd in map(int, seeds.split(",")):
        rng = np.random.default_rng(sd)
        x = np.sqrt(float(small)) * rng.normal(size=2 * n + len(F.z)) / np.sqrt(2)
        x[np.r_[held[:n], held[:n], held[n:]]] = 0
        todo, dt, time = list(map(float, stops.split(","))), .05, 0.
        for _ in range(20000):
            h, e = x[:n] + 1j * x[n:2 * n], x[2 * n:]
            v, g, ge = F.energy(h, e**2, True)
            d = np.r_[g.real, g.imag, e * ge] * 1.
            d[np.r_[held[:n], held[:n], held[n:]]] = 0
            s = min(.4, .02 / max(np.abs(d).max(), 1e-9) * max(np.abs(x).max(), .01))
            x, time = x - s * d, time + s
            size = (x**2).sum()
            if size > todo[0]:
                h, e = x[:n] + 1j * x[n:2 * n], x[2 * n:]
                print(f"  start {sd} time {time:.0f} sum {size:.3f} V/g^2 {F.energy(h, e**2):.5f} |", F.tell(h, e**2, size), flush=True)
                todo.pop(0)
                if not todo:
                    break
        else:
            h, e = x[:n] + 1j * x[n:2 * n], x[2 * n:]
            print(f"  start {sd} stops or is slow: time {time:.0f} sum {(x**2).sum():.3f} largest slope {np.abs(d).max():.1e} |", F.tell(h, e**2, (x**2).sum()), flush=True)
        del dt


def higgs(nm, sizes="0.05,0.1,0.2,0.4"):
    """tree-level masses of the Higgs, of the breakers and of the charged fields along the first group, every product and every mixture of ordinary fields included"""
    F = Fall(nm)
    n = len(F.o)
    at = [int(np.flatnonzero(F.o == i)[0]) for i in F.on]
    for size in [0.] + list(map(float, sizes.split(","))):
        h = np.zeros(n, complex)
        h[at] = np.sqrt(size * F.part)
        out = {}
        for k in ("Higgs", "charged ordinary"):
            v = np.flatnonzero(F.kind[:n] == k)
            M, e = np.zeros((2 * len(v), 2 * len(v))), 1e-4
            for q in range(2 * len(v)):
                d = np.zeros(n, complex)
                d[v[q % len(v)]] = e if q < len(v) else 1j * e
                w = (F.V.value(h + d, True)[1] - F.V.value(h - d, True)[1])[v] / (2 * e)
                M[q] = np.r_[w.real, w.imag]
            x = np.linalg.eigvalsh((M + M.T) / 2)
            out[k] = dict(C(np.round(x, 4).tolist()))
        ge = F.energy(h, np.zeros(len(F.z)), True)[2]
        for k in sorted(set(F.kind[n:])):
            out[k] = dict(C(np.round(ge[F.kind[n:] == k], 4).tolist()))
        print(nm, "first group", F.on.tolist(), "at", size, {str(k): v for k, v in out.items()}, flush=True)


def split(nm):
    """fourth order: fermion . sextet . breaker . neutral scalar, the product that would lower the bottom (right-handed fermion) or the tau and bottom (left-handed one); also fermion F_L . F_R . Higgs . X with two different X"""
    from build_nolock import changes
    F = Fall(nm)
    s, Q = F.s, F.Q
    ch = {tuple(x) for x in np.array(changes()).astype(int).tolist()}
    a, b, c, y = F.ours
    X4 = dict(F.B)["4c"]
    f, rf, sf = s.out["f"]
    w = np.round(72 * f).astype(int)
    byw = collections.defaultdict(list)
    for i in range(len(Q.p)):
        if np.abs(F.ours @ Q.p[i]).max() < 1e-6:
            byw[tuple(Q.w[i].tolist())].append(i)
    br = [i for i in range(len(Q.p)) if Q.hand[i] == 0 and np.abs(F.ours @ Q.p[i]).max() < 1e-6 and np.abs(X4 @ Q.p[i]).max() > 1e-6]
    l4 = ((f @ np.linalg.pinv(X4) @ X4)**2).sum(1).round(3)
    six, four = np.flatnonzero(l4 == 1.0), np.flatnonzero(l4 == .75)
    R = dict(F.B)["R"][0]
    n, bych, seen = C(), C(), set()
    for i in four:
        side = "F_R" if abs(f[i] @ R) > .5 else "F_L"
        for j in six:
            for k in br:
                x = tuple((-w[i] - w[j] - Q.w[k]).tolist())
                for q in byw.get(x, ()):
                    bych[side, "X" if Q.hand[q] == 0 else "ordinary"] += 1
                    if tuple((rf[i] + rf[j] + Q.r[k] + Q.r[q]).astype(int).tolist()) in ch:
                        n[side, "sectors", int(sf[i][0]), int(sf[j][0]), "sextet half", int(sf[j][2]), "X" if Q.hand[q] == 0 else "ordinary"] += 1
                        seen.add((i, j))
    print(nm, "| allowed by charges alone", dict(bych), "| by every label", dict(n), "| pairs fermion-sextet joined", len(seen), flush=True)


def brake(nm):
    """the pair of breakers with opposite charges with one and two columns; order of the product of the first group and of the group with a breaker"""
    from build_eleven import Right
    F = Fall(nm)
    Q, R = F.Q, dict(F.B)["R"]
    z = np.flatnonzero(Q.hand == 0)
    br = [i for i in z if F.what(i).startswith("breaker, right")]
    for i in br:
        for k in br:
            if k > i and np.abs(Q.p[i] + Q.p[k]).max() < 1e-6 and k != Q.conj[i]:
                e1 = table(Q, np.array([i, k]))
                mi = [j for j in z if F.cp[j] == F.cp[i] and not Q.root[i, j] and not Q.root[i, Q.conj[j]] and j not in (i, Q.conj[i]) and np.abs((Q.p[j] + Q.p[i]) @ R.T).max() < 1e-6]
                two = C()
                for j in mi:
                    l = [x for x in z if F.cp[x] == F.cp[k] and np.abs(Q.p[x] + Q.p[j]).max() < 1e-6 and x != Q.conj[j]]
                    for x in l:
                        two[round(float(table(Q, np.array([i, k, j, x])).sum() / 16), 4)] += 1
                print(nm, "pair", i, k, "| quartic with one column", round(float(e1.sum() / 4), 4), "| with two equal columns", dict(two), flush=True)
    G = Right()
    for n in range(1, 4):
        v = np.repeat(F.on, n)
        print("   first group", F.on.tolist(), "parts", F.part.round(3).tolist(), "| product of", len(v), "fields: charge", round(float(np.abs(Q.p[v].sum(0)).max()), 6), "| allowed by the right labels", bool(G.ok(Q.r[v].sum(0), len(v))), flush=True)


def lowest(nm):
    """exact against rule masses, first group with both, which of our forces it breaks, and K of our fields along the group that touches none of them (blocks read with the rule's first group)"""
    s, Q, m, r, cp, done = load(nm)
    N = np.flatnonzero(Q.hand == 6)
    bad = (Q.N[np.ix_(N, N)] > 0) | Q.root[np.ix_(N, N)]
    g = first(Q.p[N], r[N], bad)
    a, b, c, y, _ = site(s, Q, N[np.flatnonzero(g[2] > 1e-6)])
    B = blocks(s, a, c, y)
    what = {k: rep(Q.p[cp == k], B) for k in set(cp)}
    low = lambda v, k: round(float(v[cp == k][0]), 4)
    print(nm, "| first group by the rule", round(g[0], 4), "| exact (rule, exact)", [(what[k], low(r, k), low(m, k)) for k in sorted(done)])
    print("   lowest", [(what[k], low(m, k), "exact" if k in done else "rule") for k in sorted(set(cp[Q.hand == 6]), key=lambda k: low(m, k))[:7]])
    for t, no in (("any", ()), ("without colour", ("4c",)), ("without colour or weak", ("4c", "L"))):
        n = N[[not any(x in what[cp[i]] for x in no) for i in N]]
        g = first(Q.p[n], m[n], (Q.N[np.ix_(n, n)] > 0) | Q.root[np.ix_(n, n)])
        if g is None:
            print("  ", t, "none")
            continue
        q = np.flatnonzero(g[2] > 1e-6)
        K = sum(g[2][x] * Q.contact(n[x], np.arange(len(Q.p))) for x in q)
        print("  ", t, round(g[0], 4), [(what[cp[n[x]]], round(float(g[2][x]), 2)) for x in q], "| roots broken", {z: int((np.abs(X @ Q.p[n[q]].T).max(1) > 1e-6).sum()) for z, X in B})
    for k in sorted(set(cp[Q.hand == 6]), key=lambda k: low(m, k)):
        if ("4c" in what[k] or "L" in what[k]) and low(m, k) < 0:
            print("      ", what[k], low(m, k), "K", sorted({round(float(x), 3) + 0. for x in K[cp == k]}), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
