# ruff: noqa: E501, E731, E741, N803, N806
"""build-readafter: let the string turn on its first group, and look for colour, weak force and charge in what is left (report build-readafter.md)
Strings: K:NUM = two operations (build_choose.string), 12:73 and 12:112 = one operation of order twelve, 6:I = one of order six (I of build_onetest).

read NAME...              : places at the origin, first group by the masses on disk or by the rule, places after it
twin K:NUM               : a string with a mirror: which of the two SU(3) survives
many K,K.. SECONDS        : the same for every stored string of two operations, one line each, to local/readafter/many.pkl
"""
import collections
import glob
import pickle
import sys
import time

import numpy as np
from scipy.sparse.csgraph import connected_components

C = collections.Counter
DIR = "local/readafter/"
KMAX = 5.                                                                # k_Y = 2 |Y|^2 up to here
SM = {"Q": {1 / 6: 3}, "qc": {-2 / 3: 3, 1 / 3: 3}, "l": {-.5: 3}, "s": {1.: 3}}
SELF = {"l", "s", "x0"}                                                   # a class w and its opposite -w are the same field read from the other hand


class Places:
    """every Y with net content three families, for one SU(3) (roots a, b) and one SU(2) (root c): closed search by branches of linear conditions"""
    def __init__(self, f, a, b, c, L, most=4000):
        n = np.round(f @ np.array([a, b, c]).T).astype(int)
        T = np.array([a, b, c])
        w = f - f @ np.linalg.pinv(T) @ T
        self.net, self.L, self.most = None, L, most
        cl = collections.defaultdict(lambda: collections.defaultdict(float))
        kind = {(1, 0, 1): ("Q", 1), (0, 1, 1): ("Q", -1), (0, 1, 0): ("qc", 1), (1, 0, 0): ("qc", -1), (0, 0, 1): ("l", 1), (0, 0, 0): ("s", 1)}
        other = C()
        todo = [(tuple(x), v, 1) for x, v in zip(n.tolist(), w, strict=True)]
        if c @ c > 2.1:                                                   # SU(2) mixed of several: count by characters, every 2 T3 = m >= 2 takes one from m - 2
            todo += [((x[0], x[1], x[2] - 2), v, -1) for x, v, _ in todo if x[2] >= 2]
        for x, v, mult in todo:
            if x in kind:
                r, g = kind[x]
                self.add(cl[r], g * v, g * mult)
            elif min(x) >= 0:                                             # other highest weights: must cancel
                r, g = ("x" + str(x), 1) if x[0] >= x[1] else ("x" + str((x[1], x[0], x[2])), -1)
                r = "x0" + r if x[0] == x[1] else r
                self.add(cl[r], g * v, g * mult)
                other[x] += mult
        q = sum(cl["Q"].values())
        self.total = q
        if abs(q) != 3:
            return
        if q < 0:                                                         # the other hand
            cl = {r: {tuple(-np.array(k)): -m for k, m in v.items()} for r, v in cl.items()}
        self.cl = {}
        for r, v in cl.items():
            k = [x for x in v if abs(v[x]) > 1e-9]
            if k:
                self.cl[r] = np.array(k), np.array([v[x] for x in k])
        self.seen, self.sol, self.full = set(), [], True
        self.go(np.zeros(f.shape[1]), L)

    @staticmethod
    def add(d, v, m):
        d[tuple(np.round(v, 8) + 0.)] += m

    def merged(self, y0, B, r):
        """classes of r on the affine space y0 + B z: {(value, slope)}: net"""
        W, m = self.cl[r]
        K = np.c_[W @ y0, W @ B.T]
        K[np.abs(K) < 1e-6] = 0
        m = m.copy()
        H = np.random.default_rng(5).normal(size=33)[:K.shape[1]]
        H[0] = abs(H[0])                                                  # a fixed charge is read as positive
        h = K @ H
        if r in SELF or r.startswith("x0"):
            g = np.where(np.abs(h) < 1e-6, 0, np.sign(h))                    # charge zero: self-conjugate, no net
            K, m, h = K * g[:, None], m * g, h * g
        o = np.argsort(h)
        d, last = {}, None
        for i in o:
            if last is None or h[i] - h[last] > 1e-5:
                last = i
                d[i] = 0.
            d[last] += m[i]
        return {tuple(K[i].tolist()): x for i, x in d.items() if abs(x) > 1e-6}

    def go(self, y0, B):
        """B rows orthonormal; y0 orthogonal to them"""
        if 2 * y0 @ y0 > KMAX + 1e-3:                                     # y0 is the shortest Y of the family
            return
        if len(self.seen) > self.most:
            self.full = False
            return
        key = tuple(np.round(y0, 3) + 0.), tuple(np.round((B.T @ B).ravel()[::7], 3) + 0.)
        if key in self.seen:
            return
        self.seen.add(key)
        free = None
        for r in sorted(self.cl, key=lambda r: ("Q", "qc", "l").index(r) if r in ("Q", "qc", "l") else 4 if r == "s" else 3):
            d = self.merged(y0, B, r)
            fix = {k[0]: x for k, x in d.items() if max(map(abs, k[1:]), default=0) < 1e-3}
            op = [(k, x) for k, x in d.items() if max(map(abs, k[1:]), default=0) >= 1e-3]
            want = dict(SM.get(r, {}))
            if r in ("l",):
                want = {.5: -3}
            bad = {v: x for v, x in fix.items() if abs(x - next((t for u, t in want.items() if abs(u - v) < 2e-3), 0)) > 1e-6}
            bad |= {u: -t for u, t in want.items() if not any(abs(u - v) < 2e-3 for v in fix)}
            if not op and bad:
                return
            if op and free is None:
                free = r, op, fix, want
        if free is None:
            self.sol.append((y0, B))
            return
        r, op, fix, want = free
        me, best = r in SELF or r.startswith("x0"), None
        for k, x in op:
            vals = set(want) | ({0.} if me else set())
            if me:
                vals |= {-v for v in vals}
            vals |= {v for v, t in fix.items() if t * x < 0} | ({-v for v, t in fix.items() if t * x > 0} if me else set())
            eq = [(np.array(k[1:]), v - k[0]) for v in {round(v, 6) for v in vals}]
            for k2, x2 in op:
                if k2 != k:
                    if x2 * x < 0:
                        eq.append((np.array(k[1:]) - np.array(k2[1:]), k2[0] - k[0]))
                    elif me:
                        eq.append((np.array(k[1:]) + np.array(k2[1:]), -k2[0] - k[0]))
            eq = [(g, t) for g, t in eq if np.linalg.norm(g) > 1e-4 and 2 * (y0 @ y0 + t * t / (g @ g)) <= KMAX + 1e-3]
            if best is None or len(eq) < len(best):
                best = eq
        eq = best
        for g, t in eq:
            n = np.linalg.norm(g)
            z = g * t / n**2
            _, _, vt = np.linalg.svd((g / n)[None])
            self.go(y0 + z @ B, vt[1:] @ B)


def simple(R):
    """roots by simple factor"""
    if not len(R):
        return []
    _, c = connected_components(np.abs(R @ R.T) > 1e-6)
    return [R[c == x] for x in range(c.max() + 1)]


def name(R):
    rk, n = np.linalg.matrix_rank(R, 1e-6), len(R)
    return f"A{rk}" if n == rk * (rk + 1) else f"D{rk}" if n == 2 * rk * (rk - 1) else f"E{rk}"


def span(*X):
    _, s, vt = np.linalg.svd(np.vstack(X), full_matrices=False)
    return vt[s > 1e-6]


def less(L, X):
    """directions of L orthogonal to X"""
    if not len(X):
        return L
    _, s, vt = np.linalg.svd(X @ L.T, full_matrices=True)
    return vt[(s > 1e-6).sum():] @ L


def places(s, on=None):
    """(colour factor, weak factor, exact factors?, total of (3,2), solutions) in the forces left by the weights ON"""
    f, H = s.out["f"][0], np.array(s.roots)
    L = span(f, H, s.out["s"][0])
    t = f.sum(0)
    cut = [t[None]] + ([on] if on is not None and len(on) else [])
    if on is not None and len(on):
        H = H[np.abs(H @ on.T).max(1) < 1e-6]
    L0, out, F = less(L, np.vstack(cut)), [], simple(H)
    for A in F:
        a = A[0]
        b = next((x for x in A if abs(x @ a + 1) < 1e-6), None)
        if b is None:
            continue
        rest = H[np.abs(H @ np.array([a, b]).T).max(1) < 1e-6]
        for W in simple(rest):
            c = W[0]
            own = name(A) == "A2" and name(W) == "A1"
            n = np.round(f @ np.array([a, b, c]).T).astype(int)
            q = int((n == (1, 0, 1)).all(1).sum() - (n == (0, 1, 1)).all(1).sum())
            if abs(q) != 3:                         # the filter without Y
                out.append((name(A), name(W), own, q, None))
                continue
            hid = [x for x in F if np.abs(x @ np.array([a, b, c]).T).max() < 1e-6]       # Y commutes with the other simple forces that are left
            P = Places(f, a, b, c, less(L0, np.vstack([np.array([a, b, c]), *hid])))
            out.append((name(A), name(W), own, int(P.total), (a, b, c, P) if abs(P.total) == 3 else None))
    return out, "+".join(sorted(name(x) for x in F)), len(L0)


def tell(s, P, a, b, c):
    """k_Y (least in the family), dimensions free, charges out of the grid of the Standard Model"""
    out = []
    for y, B in P.sol:
        bad, tot = 0, 0
        for k in "fs":
            p = s.out[k][0]
            z = p @ y + (p @ (a + 2 * b)) / 3 * (1 if P.total > 0 else -1) * -1 + (p @ c) / 2
            z2 = p @ y + (p @ (a + 2 * b)) / 3 * (1 if P.total > 0 else -1) + (p @ c) / 2
            bad += min(int((np.abs(z - np.round(z)) > 1e-3).sum()), int((np.abs(z2 - np.round(z2)) > 1e-3).sum()))
            tot += len(p)
        out.append((round(2 * float(y @ y), 4), len(B), bad, tot))
    return sorted(set(out))


def first(P, mu, bad, need=None, free=None, limit=40):
    """steepest group with charge zero, closed (integer program of build_thirteen)"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    n = len(mu)
    I, J = np.nonzero(np.triu(bad, 1))
    E = np.zeros((len(I), 2 * n))
    E[np.arange(len(I)), n + I] = E[np.arange(len(I)), n + J] = 1
    u, s, vt = np.linalg.svd(P, full_matrices=False)
    R = P @ vt[:(s > 1e-8).sum()].T
    up = np.ones(2 * n)
    if free is not None:
        up[:n][~free] = 0
    con = [LinearConstraint(np.c_[R.T, 0 * R.T], 0, 0), LinearConstraint(np.r_[np.ones(n), np.zeros(n)][None], 1, 1), LinearConstraint(np.c_[np.eye(n), -np.eye(n)], -np.inf, 0), LinearConstraint(E, -np.inf, 1)]
    if need is not None:
        con.append(LinearConstraint(np.r_[need.astype(float), np.zeros(n)][None], .2, np.inf))
    r = milp(np.r_[mu, np.zeros(n)], constraints=con, integrality=np.r_[np.zeros(n), np.ones(n)], bounds=Bounds(0, up), options=dict(time_limit=float(limit)))
    if r.x is None:
        return None
    return float(r.fun), float(r.mip_dual_bound), r.x[:n]


def load(nm):
    """string, rule, masses of its ordinary scalars, indices of these, source of the masses"""
    k, num = nm.split(":")
    if k in ("12", "6") and (k == "12" and int(num) > 50):
        import build_onetest12 as Z
        s = Z.string(f"{num}:0")
        Q = Z.Rule12(s)
    else:
        from build_choose import Rule, string
        s = string(k, num)
        Q = Rule(s)
    import build_onetest as O
    m, comp = O.rule_masses(s, Q)
    src = "rule"
    if nm == "12:73":                                                     # exact masses of build-exact73 (its data file, as local/readafter/exact73.txt)
        for row in open(DIR + "exact73.txt"):
            if "| exact" in row and "MOTHER" not in row and "box" in row:
                i = int(row.split()[1])
                m[(comp == comp[i]) | (comp == comp[Q.conj[i]])] = float(row.split("| exact")[1].split()[0])
        src = "exact"
    for f in glob.glob(f"local/loop20/masses_{k}_{num}_8_0.pkl"):
        for z in pickle.load(open(f, "rb")):
            m[z["members"] + z["conj"]] = z["m2"]
        src = "exact"
    return s, Q, m, np.flatnonzero(Q.hand == 6), src


def show(s, what, r):
    got, g, d = r
    print("  ", what, "| forces", g, "| U(1) directions", d, "| (colour in, weak in, exact factors, net (3,2)):", dict(C(x[:4] for x in got)))
    for x in got:
        if x[4] is not None:
            a, b, c, P = x[4]
            print("       place", x[:4], "| Y:", len(P.sol), "" if P.full else "(search cut)", "| (k_Y, free directions, states off the grid, states):", tell(s, P, a, b, c)[:8], flush=True)


def read(*names):
    for nm in names:
        t0 = time.time()
        s, Q, m, N, src = load(nm)
        print("STRING", nm, "masses", src, flush=True)
        show(s, "origin", places(s))
        P, bad = Q.p[N], (Q.N[np.ix_(N, N)] > 0) | Q.root[np.ix_(N, N)]
        todo = [("first group", None)]
        if hasattr(s, "sel"):                                             # the colour we had chosen at the origin, if any
            todo.append(("first group without our old colour", np.abs(P @ s.sel[:2].T).max(1) < 1e-6))
        for what, free in todo:
            v, lo, u = first(P, m[N], bad, free=free)
            on = np.flatnonzero(u > 1e-6)
            print("  ", what, round(v, 5), "bound", round(lo, 5), [(int(N[i]), round(float(u[i]), 3), round(float(m[N[i]]), 4)) for i in on], "| two fields of one multiplet:", len({tuple(Q.r[N[i]]) for i in on}) < len(on), flush=True)
            show(s, "after", places(s, P[on]))
        i = int(np.argmin(m[N]))
        show(s, f"after the lone lowest field {N[i]} {m[N[i]]:+.4f}", places(s, P[[i]]))
        print("  ", round(time.time() - t0), "s", flush=True)


def brief(s, on=None):
    """forces, number of sites with total three, and the sites with a charge: (colour in, weak in, search complete, [(k_Y, free, off grid, states)])"""
    got, g, d = places(s, on)
    z = [(x[0], x[1], x[4][3].full, tell(s, x[4][3], *x[4][:3])) for x in got if x[4] is not None]
    return g, d, len(z), [x for x in z if x[3] or not x[2]], any(x[0] != "A7" for x in got)


def many(ks, secs, draws=2):
    """strings of two operations on disk, one of each mirror pair, those with SU(8) closed in triplets of charge first"""
    from build_choose import Rule, string
    t0, out = time.time(), DIR + "many.pkl"
    R = pickle.load(open(out, "rb")) if glob.glob(out) else {}
    import build_onetest as O
    todo = []
    for k in ks.split(","):
        for num, x in enumerate(pickle.load(open(f"local/nolock/good{k}.pkl", "rb"))):
            todo.append((not len(x[4]), num, k))
    for nolock, num, k in sorted(todo, key=lambda x: (x[0], x[1], int(x[2]))):
        nm = f"{k}:{num}"
        if nm in R:
            continue
        if time.time() - t0 > float(secs):
            break
        t1 = time.time()
        s = string(k, num)
        f = s.out["f"][0]
        G = np.round(f @ f.T * 72).astype(int)
        sig = k, len(f), len(s.out["s"][0]), len(s.roots), int((G**2).sum()), int((G**3).sum()), int((G**4).sum())
        twin = next((a for a, r in R.items() if r.get("sig") == sig and "origin" in r), None)
        if twin:
            R[nm] = dict(sig=sig, twin=twin)
            pickle.dump(R, open(out, "wb"))
            continue
        Q = Rule(s)
        m, comp = O.rule_masses(s, Q)
        N = np.flatnonzero(Q.hand == 6)
        P, bad = Q.p[N], (Q.N[np.ix_(N, N)] > 0) | Q.root[np.ix_(N, N)]
        r = dict(sig=sig, lock=not nolock, origin=brief(s), neg=int((m[N] < 0).sum()))
        rng = np.random.default_rng(1000 * int(k) + num)
        cl = np.array([min(comp[i], comp[Q.conj[i]]) for i in N])
        u, at = np.unique(cl, return_inverse=True)
        val = np.array([m[N][at == j][0] for j in range(len(u))])
        for d in range(draws + 1):
            mu = m[N] if d == 0 else val[rng.permutation(len(u))][at]   # control: the same masses dealt at random among the multiplets
            g = first(P, mu, bad, limit=8)
            on = np.flatnonzero(g[2] > 1e-6) if g else []
            r["first" if d == 0 else f"dealt{d}"] = (g and (g[0], g[1]), len(on), brief(s, P[on]) if len(on) else None)
            if d == 0:
                r["lone"] = brief(s, P[[int(np.argmin(mu))]])
        R[nm] = r
        pickle.dump(R, open(out, "wb"))
        print(nm, "lock" if r["lock"] else "", "| origin", r["origin"][0], r["origin"][2:4], "| first", r["first"], "| lone", r["lone"][2:4], "| dealt", [r[f"dealt{d}"][2] and r[f"dealt{d}"][2][2:4] for d in range(1, draws + 1)], round(time.time() - t1), "s", flush=True)
    print("seen", len(R), flush=True)


def left(Q, s, on, u, tries=30):
    """most forces that fields ON with sizes^2 u can leave, counting mixtures of roots: generators that do not move them, by block of the origin; signs of the couplings drawn, best of TRIES"""
    v0, H = np.sqrt(u), np.array(s.roots)
    half = np.random.default_rng(1).normal(size=H.shape[1])
    H = H[H @ half > 0]
    key = lambda w, r: tuple(w.tolist()) + tuple(r.tolist())
    best, out = -1, None
    blocks = [(name(X), X) for X in simple(np.array(s.roots))]
    for tr in range(tries):
        rng, tot, o = np.random.default_rng(tr), 0, []
        for nm, X in blocks:
            pos = [h for h in H if np.abs(X - h).max(1).min() < 1e-6]
            rows = []
            for h in pos:
                w = np.round(72 * h).astype(int)
                mv = []
                for a, i in enumerate(on):
                    for sg in (1, -1):
                        j = Q.at.get(key(Q.w[i] + sg * w, Q.r[i]))
                        if j is not None:
                            mv.append((j, sg, a, rng.choice([-1, 1])))
                for ph in (1, 1j):
                    d = np.zeros(len(Q.p), complex)
                    for j, sg, a, e in mv:
                        d[j] += e * v0[a] * (ph if sg > 0 else -np.conj(ph))
                    rows.append(d)
            for c in np.linalg.qr(span(X).T)[0].T:
                d = np.zeros(len(Q.p), complex)
                d[on] = 1j * (Q.p[on] @ c) * v0
                rows.append(d)
            M = np.array(rows)
            k = len(M) - np.linalg.matrix_rank(np.c_[M.real, M.imag], 1e-6)
            o.append((nm, k, len(M)))
            tot += k
        if tot > best:
            best, out = tot, o
    return best, " ".join(f"{a}:{b}/{c}" for a, b, c in out)


def whole(Q, s, on, u, tries=12):
    """the same with every block at once, so mixtures of different blocks count too: (generators left, those that the roots alone give)"""
    H, best = np.array(s.roots), 0
    half = np.random.default_rng(1).normal(size=H.shape[1])
    key = lambda w, r: tuple(w.tolist()) + tuple(r.tolist())
    L = span(s.out["f"][0], H, s.out["s"][0])
    for tr in range(tries):
        rng, rows = np.random.default_rng(tr), []
        for h in H[H @ half > 0]:
            w = np.round(72 * h).astype(int)
            mv = [(Q.at.get(key(Q.w[i] + sg * w, Q.r[i])), sg, a) for a, i in enumerate(on) for sg in (1, -1)]
            e = rng.choice([-1, 1], len(mv))
            for ph in (1, 1j):
                d = np.zeros(len(Q.p), complex)
                for (j, sg, a), x in zip(mv, e, strict=True):
                    if j is not None:
                        d[j] += x * np.sqrt(u[a]) * (ph if sg > 0 else -np.conj(ph))
                rows.append(d)
        for c in L:
            d = np.zeros(len(Q.p), complex)
            d[on] = 1j * (Q.p[on] @ c) * np.sqrt(u)
            rows.append(d)
        M = np.array(rows)
        best = max(best, len(M) - np.linalg.matrix_rank(np.c_[M.real, M.imag], 1e-6))
    return int(best), int((np.abs(H @ Q.p[on].T).max(1) < 1e-6).sum() + len(less(L, Q.p[on])))


def twin(nm):
    """a string with a mirror: the group that spares one SU(3), the one that spares the other, both together, and the contact between them"""
    s, Q, m, N, src = load(nm)
    P, bad = Q.p[N], (Q.N[np.ix_(N, N)] > 0) | Q.root[np.ix_(N, N)]
    A = [X for X in simple(np.array(s.roots)) if name(X) == "A2"]
    print("STRING", nm, "masses", src, "| SU(3) blocks", len(A), "| negative fields", int((m[N] < 0).sum()))
    G = []
    for j, X in enumerate(A):
        free = np.abs(P @ X.T).max(1) < 1e-6
        v, lo, u = first(P, m[N], bad, free=free)
        on = np.flatnonzero(u > 1e-6)
        G.append((on, u[on]))
        print(f"   spares SU(3) number {j}: {v:.5f} bound {lo:.5f} |", [(int(N[i]), round(float(u[i]), 4), round(float(m[N[i]]), 4)) for i in on])
        print("      forces left by roots", "+".join(sorted(name(x) for x in simple(np.array([h for h in s.roots if np.abs(P[on] @ h).max() < 1e-6])))), "| generators left by block", left(Q, s, N[on], u[on]), "| all blocks at once (found, by roots)", whole(Q, s, N[on], u[on]), flush=True)
    a = float(G[0][1] @ bad[np.ix_(G[0][0], G[0][0])] @ G[0][1])
    K = [float(G[0][1] @ B[np.ix_(G[0][0], G[1][0])] @ G[1][1]) for B in (Q.N[np.ix_(N, N)] > 0, Q.root[np.ix_(N, N)])]
    print("   own brake", a, "| between the two groups as written: products of three", round(K[0], 4), "roots", round(K[1], 4))
    both = [~(np.abs(P @ X.T).max(1) < 1e-6) for X in A[:2]]
    print("   fields charged under both SU(3):", int((both[0] & both[1]).sum()), "with negative mass^2", int((both[0] & both[1] & (m[N] < 0)).sum()))
    v, lo, u = first(P, m[N], bad, limit=50)
    on = np.flatnonzero(u > 1e-6)
    print(f"   free choice: {v:.5f} bound {lo:.5f} | weight on fields charged under SU(3) 0 only, 1 only, both, none:", [round(float(u[x].sum()), 3) for x in (both[0] & ~both[1], both[1] & ~both[0], both[0] & both[1], ~both[0] & ~both[1])])
    print("      forces left by roots", "+".join(sorted(name(x) for x in simple(np.array([h for h in s.roots if np.abs(P[on] @ h).max() < 1e-6])))), "| generators left by block", left(Q, s, N[on], u[on]), "| all blocks at once (found, by roots)", whole(Q, s, N[on], u[on]), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
