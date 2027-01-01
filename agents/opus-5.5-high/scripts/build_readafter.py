# ruff: noqa: E501, E731, E741, N803, N806
"""build-readafter: let the string turn on its first group, and look for colour, weak force and charge in what is left (report build-readafter.md)
Strings: K:NUM = two operations (build_choose.string), 12:73 and 12:112 = one operation of order twelve, six:I = one of order six (I of build_onetest).

read NAME...              : places at the origin, first group by the masses on disk or by the rule, places after it
light NAME PICK         : what stays light after the first group
drag NAME...             : scalars of the division pulled down by the first group
again SECONDS            : the strings of many that fall, with charges that may enter an SU(2), and forces mixed of several blocks
loose NAME...            : the same search with a charge that may enter an SU(2) still whole
grid NAME                : loose fractional charges when T3 of other SU(2)s is added
down NAME...              : from its first group to SU(3) x SU(2) x U(1) alone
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
SEED = 5                                                                 # of the projection that tells classes apart; sure() changes it
LOOSE = sys.argv[-1] == "su2"                                             # last word su2: Y may have a part inside an SU(2) still whole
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
        H = np.random.default_rng(SEED).normal(size=33)[:K.shape[1]]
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
            eq = [(np.array(k[1:]), v - k[0]) for v in {round(v, 5): v for v in sorted(vals, key=lambda v: v in want)}.values()]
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


def places(s, on=None, loose=None):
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
            if LOOSE if loose is None else loose:                                                     # Y may also have a part inside an SU(2) that is still whole, as with a right-handed force
                hid = [x for x in hid if len(x) > 2]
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


def off(s, P, a, b, c, y):
    """left vectors of the states whose charge is out of the grid of the Standard Model"""
    out = []
    for k in "fs":
        p, best = s.out[k][0], None
        for sg in (1, -1):
            z = p @ y + sg * (p @ (a + 2 * b)) / 3 + (p @ c) / 2
            g = np.abs(z - np.round(z)) > 1e-3
            best = g if best is None or g.sum() < best.sum() else best
        out.append(p[best])
    return out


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
    one = None
    if k == "six":
        import build_onetest as O
        s, one = O.One(O.load()[int(num)]), int(num)
        Q = O.Rule(s)
    elif k == "12" and int(num) > 50:
        import build_onetest12 as Z
        s = Z.string(f"{num}:0")
        Q = Z.Rule12(s)
    else:
        from build_choose import Rule, string
        s = string(k, num)
        Q = Rule(s)
    import build_onetest as O
    m, comp = O.rule_masses(s, Q, one)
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


def brief(s, on=None, loose=None):
    """forces, number of sites with total three, and the sites with a charge: (colour in, weak in, search complete, [(k_Y, free, off grid, states)])"""
    got, g, d = places(s, on, loose)
    z = [(x[0], x[1], x[4][3].full, tell(s, x[4][3], *x[4][:3])) for x in got if x[4] is not None]
    return g, d, len(z), [x for x in z if x[3] or not x[2]], any(x[0] != "A7" for x in got)


def many(ks, secs, draws=2):
    """strings of two operations on disk, one of each mirror pair, those with SU(8) closed in triplets of charge first"""
    from build_choose import Rule, string
    t0, out = time.time(), DIR + ("many_su2.pkl" if LOOSE else "many.pkl")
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


def zero(P):
    """rows of P that can take part in a sum with charge zero and positive weights (linear programs)"""
    from scipy.optimize import linprog
    u, s, vt = np.linalg.svd(P, full_matrices=False)
    R, out = P @ vt[:(s > 1e-8).sum()].T, np.zeros(len(P), bool)
    for i in range(len(P)):
        if not out[i]:
            r = linprog(np.zeros(len(P)), A_eq=R.T, b_eq=np.zeros(R.shape[1]), bounds=[(1 if j == i else 0, None) for j in range(len(P))], method="highs")
            if r.status == 0:
                out |= r.x > 1e-9
    return out


def down(*names):
    """after its own first group: can the fields that carry neither colour, weak force nor Y' finish the work down to SU(3) x SU(2)?"""
    for nm in names:
        t0 = time.time()
        s, Q, m, N, src = load(nm)
        P, bad = Q.p[N], (Q.N[np.ix_(N, N)] > 0) | Q.root[np.ix_(N, N)]
        v, lo, u = first(P, m[N], bad)
        on = np.flatnonzero(u > 1e-6)
        got, g, d = places(s, P[on])
        H = np.array([h for h in s.roots if np.abs(P[on] @ h).max() < 1e-6])
        print("STRING", nm, src, "first", round(v, 5), "bound", round(lo, 5), [(int(N[i]), round(float(u[i]), 3), round(float(m[N[i]]), 4)) for i in on], "| forces", g, "| generators (found, by roots)", whole(Q, s, N[on], u[on]), flush=True)
        z = np.flatnonzero(Q.hand == 0)                                    # scalars of the division: tree mass^2 per unit of sum phi^2 along this group
        if len(z):
            K = sum(w * Q.contact(N[i], z) for i, w in zip(on, u[on], strict=True))
            k = int(np.argmin(K))
            print("   division scalars", len(z), "| least sum u c along the group", round(float(K[k]), 4), "| how many negative", int((K < -1e-4).sum()), "| one-loop mass^2 of the least", round(Q.mass(z[k])[0], 4), "| most negative one-loop mass^2 of all", round(min(Q.mass(i)[0] for i in z[:: max(1, len(z) // 60)]), 4), flush=True)
        flat = bad[:, on].sum(1) == 0                                      # fields that the first group leaves without mass at tree level
        flat[on] = False
        g2 = first(P, m[N], bad, free=flat)
        if g2:
            o2 = np.flatnonzero(g2[2] > 1e-6)
            print("   second group, by the masses of the origin and among the", int(flat.sum()), "fields still without tree mass:", round(g2[0], 5), "bound", round(g2[1], 5), [(int(N[i]), round(float(m[N[i]]), 4)) for i in o2], end=" | ")
            b2 = brief(s, P[np.r_[on, o2]])
            print("forces", b2[0], "U(1)", b2[1], "sites with total three", b2[2], "with Y", b2[3], flush=True)
        for x in got:
            if x[4] is None:
                continue
            a, b, c, pl = x[4]
            big = next((X for X in simple(H) if name(X) == "A7"), None)
            for (y, B), tl in zip(pl.sol, [tell(s, type("o", (), {"sol": [z], "total": pl.total}), a, b, c)[0] for z in pl.sol], strict=True):
                z = np.flatnonzero((np.abs(P @ np.array([a, b, c, y]).T).max(1) < 1e-6) & (np.abs(P @ B.T).max(1) < 1e-6 if len(B) else True))
                ok = z[zero(P[z])] if len(z) else z
                own = [h for h in H if len(ok) == 0 or np.abs(P[ok] @ h).max() < 1e-6]
                F = simple(np.array(own))
                A = next(name(X) for X in F if np.abs(X - a).max(1).min() < 1e-6)
                W = next(name(X) for X in F if np.abs(X - c).max(1).min() < 1e-6)
                loose = off(s, pl, a, b, c, y)
                loose = "no SU(8)" if big is None else sum(int((np.abs(p @ big.T).max(1) < 1e-6).sum()) for p in loose)
                print("   place", x[:2], "off the grid and not under SU(8):", loose, "| U(1) left with all on:", len(less(span(s.out["f"][0], H), np.vstack([s.out["f"][0].sum(0)[None], P[ok], *([np.array(own)] if own else [])]))), "| Y (k_Y, free, off the grid, states)", tl, "| sin^2", round(1 / (1 + tl[0]), 4), "| neutral fields", len(z), "that can enter a sum zero", len(ok), "of negative mass^2 at the origin", int((m[N[ok]] < 0).sum()), "| with all of them on: colour in", A, "weak in", W, "| forces", "+".join(sorted(map(name, F))), flush=True)
        print("  ", round(time.time() - t0), "s", flush=True)


def charges(P, a, b, c, y, net):
    """name under SU(3) x SU(2) x U(1)' of left vectors, on the side where the three families are (3,2) with 1/6"""
    n = np.round(P @ np.array([a, b, c]).T).astype(int)
    q = np.round(P @ y * (1 if net > 0 else 1), 4) + 0.
    col = np.where((n[:, :2] == 0).all(1), "1", np.where([tuple(x) in {(1, 0), (-1, 1), (0, -1)} for x in n[:, :2].tolist()], "3", np.where([tuple(x) in {(0, 1), (1, -1), (-1, 0)} for x in n[:, :2].tolist()], "3b", "8")))
    if net < 0:
        col = np.where(col == "3", "3b", np.where(col == "3b", "3", col))
    return [(x, int(abs(w)) + 1, round(float(z), 3) + 0.) for x, w, z in zip(col, n[:, 2], q, strict=True)]


def light(nm, pick="0"):
    """after the first group: which fermions get a mass from it, what is left, ordinary scalars by kind, products Q u H"""
    s, Q, m, N, src = load(nm)
    P, bad = Q.p[N], (Q.N[np.ix_(N, N)] > 0) | Q.root[np.ix_(N, N)]
    v, lo, u = first(P, m[N], bad)
    on = np.flatnonzero(u > 1e-6)
    got, g, d = places(s, P[on])
    a, b, c, pl = [x[4] for x in got if x[4] is not None and x[4][3].sol][int(pick)]
    y = pl.sol[0][0]
    f, rf, _ = s.out["f"]
    key = lambda w, r: tuple(w.tolist()) + tuple(r.tolist())
    wf = np.round(72 * f).astype(int)
    at = {key(w, r): i for i, (w, r) in enumerate(zip(wf, rf, strict=True))}
    kf, ks = charges(f, a, b, c, y, pl.total), charges(Q.p, a, b, c, y, pl.total)
    big = next((X for X in simple(np.array(s.roots)) if name(X) == "A7"), None)
    hid = np.abs(f @ big.T).max(1) > 1e-6
    dim = lambda k: {"1": 1, "3": 3, "3b": 3, "8": 8}[k[0]] * k[1]
    M = np.zeros((len(f), len(f)))                                         # mass matrix by products of three with the fields on (either hand), entries drawn
    rng = np.random.default_rng(0)
    for i in N[on]:
        for w, r in ((Q.w[i], Q.r[i]), (Q.w[Q.conj[i]], Q.r[Q.conj[i]])):
            for x in range(len(f)):                                        # fermion + fermion + scalar: scalars of Q.F are minus the sum of labels
                j = at.get(key(w - wf[x], r - rf[x]))
                if j is not None:
                    M[x, j] = M[j, x] = rng.uniform(.5, 1.5)
    rk = np.linalg.matrix_rank(M)
    print("STRING", nm, src, "on", [(int(N[i]), ks[N[i]]) for i in on], "| fermions", len(f), "with mass from the group", int(rk))
    _, comp = connected_components(M != 0)
    left = C()
    for k in sorted(set(kf)):
        for h in (False, True):
            v = np.array([i for i in range(len(f)) if kf[i] == k and hid[i] == h], int)
            if len(v):
                left[("SU(8)" if h else "", *k)] = (len(v) / dim(k), (len(v) - np.linalg.matrix_rank(M[v])) / dim(k))
    print("   fermions by kind (colour, weak dimension, Y'): (copies before, copies without mass)")
    for k, z in sorted(left.items(), key=str):
        print("     ", k, z)
    kinds = collections.defaultdict(list)
    for i in N:
        kinds[ks[i]].append(i)
    flat = {int(N[i]) for i in np.flatnonzero(bad[:, on].sum(1) == 0)}
    print("   ordinary scalars by kind: least mass^2, and least among those the group leaves alone")
    for k, z in sorted(kinds.items(), key=lambda q: min(m[q[1]])):
        w = [i for i in z if int(i) in flat]
        print("     ", k, "copies", len(z) / dim(k), "| least", round(float(m[z].min()), 4), "| flat", len(w) / dim(k), round(float(m[w].min()), 4) if w else None, "| negative", sum(m[i] < 0 for i in w) / dim(k), "under SU(8)", sum(np.abs(Q.p[i] @ big.T).max() > 1e-6 for i in z) / dim(k))
    top = collections.defaultdict(set)
    qi, ui = [i for i in range(len(f)) if kf[i] == ("3", 2, .167)], [i for i in range(len(f)) if kf[i][0] == "3b" and kf[i][1] == 1 and kf[i][2] == -.667]
    for i in qi:
        for j in ui:
            h = Q.at.get(key(wf[i] + wf[j], rf[i] + rf[j]))
            if h is not None:
                top[int(h)].add((i, j))
    print("   products Q u H:", [(h, ks[h], round(float(m[h]), 4), "flat" if h in flat or int(Q.conj[h]) in flat else "", len(z)) for h, z in sorted(top.items(), key=lambda q: m[q[0]])][:16], flush=True)


def drag(*names):
    """scalars of the division that the first group itself pulls down, by kind under the SU(3) x SU(2) x U(1)' that is left"""
    for nm in names:
        s, Q, m, N, src = load(nm)
        P, bad = Q.p[N], (Q.N[np.ix_(N, N)] > 0) | Q.root[np.ix_(N, N)]
        v, lo, u = first(P, m[N], bad)
        on = np.flatnonzero(u > 1e-6)
        z = np.flatnonzero(Q.hand == 0)
        K = sum(w * Q.contact(N[i], z) for i, w in zip(on, u[on], strict=True)) if len(z) else np.zeros(0)
        print("STRING", nm, src, round(v, 5), "| division scalars", len(z), "pulled down", int((K < -1e-4).sum()), flush=True)
        for x in places(s, P[on])[0]:
            if x[4] is None:
                continue
            a, b, c, pl = x[4]
            big = next((X for X in simple(np.array(s.roots)) if name(X) == "A7"), None)
            for y, _B in pl.sol:
                k, d = charges(Q.p[z], a, b, c, y, pl.total), collections.defaultdict(list)
                for i, q in enumerate(k):
                    if K[i] < -1e-4:
                        d[("SU(8) " if big is not None and np.abs(Q.p[z[i]] @ big.T).max() > 1e-6 else "") + f"({q[0]},{q[1]}) {q[2]}"].append(K[i])
                print("   place", x[:2], "k_Y", round(2 * float(y @ y), 4), "| pulled:", {q: (len(w), round(float(min(w)), 3)) for q, w in sorted(d.items(), key=lambda r: min(r[1]))}, flush=True)


def again(secs):
    """the strings of many that fall, once more: only what is left after the first group, after the lone lowest field and after one deal of the same masses, with charges that may enter an SU(2) (rule masses)"""
    import build_onetest as O
    from build_choose import Rule, string
    R, out, t0 = pickle.load(open(DIR + "many.pkl", "rb")), DIR + "again.pkl", time.time()
    M = pickle.load(open(out, "rb")) if glob.glob(out) else {}
    for nm, r in R.items():
        if nm in M or "origin" not in r or not r["first"][0] or r["first"][0][0] > -1e-6:
            continue
        if time.time() - t0 > float(secs):
            break
        s = string(*nm.split(":"))
        Q = Rule(s)
        m, comp = O.rule_masses(s, Q)
        N = np.flatnonzero(Q.hand == 6)
        P, bad = Q.p[N], (Q.N[np.ix_(N, N)] > 0) | Q.root[np.ix_(N, N)]
        cl = np.array([min(comp[i], comp[Q.conj[i]]) for i in N])
        uq, at = np.unique(cl, return_inverse=True)
        val = np.array([m[N][at == j][0] for j in range(len(uq))])
        deal = val[np.random.default_rng(7).permutation(len(uq))][at]
        z = {}
        for what, mu in (("own", m[N]), ("dealt", deal)):
            g = first(P, mu, bad, limit=8)
            on = np.flatnonzero(g[2] > 1e-6)
            z[what] = g[0], len(on), brief(s, P[on], True) if len(on) else None
            if what == "own":
                z["mixed"] = whole(Q, s, N[on], g[2][on], tries=6)
        z["lone"] = brief(s, P[[int(np.argmin(m[N]))]], True)
        M[nm] = z
        pickle.dump(M, open(out, "wb"))
        tl = lambda b: b and [(x[0], x[1], "" if x[2] else "cut", sorted({(w[0], w[2]) for w in x[3]})[:5]) for x in b[3]]
        print(nm, round(z["own"][0], 4), z["own"][2][0], "| generators (found, by roots)", z["mixed"], "| own", tl(z["own"][2]), "| lone", tl(z["lone"]), "| dealt", round(z["dealt"][0], 4), tl(z["dealt"][2]), round(time.time() - t0), "s", flush=True)
    yes = lambda b: bool(b and any(x[3] for x in b[3]))
    print("looked", len(M), "| a charge after own group", sum(yes(z["own"][2]) for z in M.values()), "after the lone field", sum(yes(z["lone"]) for z in M.values()), "both", sum(yes(z["own"][2]) and yes(z["lone"]) for z in M.values()), "| after a dealt group that falls", sum(yes(z["dealt"][2]) for z in M.values() if z["dealt"][0] < -1e-6), "of", sum(z["dealt"][0] < -1e-6 for z in M.values()), "| own groups with mixed forces", sum(z["mixed"][0] > z["mixed"][1] for z in M.values()), "| searches cut", sum(not x[2] for z in M.values() for b in (z["own"][2], z["lone"], z["dealt"][2]) if b for x in b[3]), flush=True)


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


def holds(P, y):
    """is y in one of the families found?"""
    return any(np.abs((y - y0) - (y - y0) @ B.T @ B).max() < 1e-4 for y0, B in P.sol)


def control(seconds, *lists):
    """test: the charge known beforehand must be found at the origin, and again after the best neutral group, in every string stored by build_higgslift.py (LIST = two, twelve, new)"""
    from build_higgslift import DIR as LIFT
    from build_higgslift import Case
    T, t0 = C(), time.time()
    for what in lists:
        for path in sorted(glob.glob(LIFT + what + "/*.pkl")):
            d = pickle.load(open(path, "rb"))
            if "twin" in d or time.time() - t0 > float(seconds):
                T["copies or clock"] += 1
                continue
            f, H = d["fp"], d["roots"]
            L = span(f, H, d["p"], d["pz"]) if len(d["pz"]) else span(f, H, d["p"])
            for nm, S in d["sel"]:
                a, b, x, c = S
                y = x - (x @ a) * (2 * a + b) / 3 - (x @ b) * (a + 2 * b) / 3 - (x @ c) * c / 2
                n = np.round(f @ np.array([a, b, c]).T).astype(int)
                q = f[(n == (1, 0, 1)).all(1) | (n == (0, 1, 1)).all(1)] @ y
                y = y / 6 / np.abs(q)[np.abs(q) > 1e-6].min()
                cs = Case(d, S)
                g = cs.group(d["m"])
                for when, on in (("origin", None), ("after the neutral group", None if g is None else d["p"][g[1]])):
                    if when != "origin" and on is None:
                        continue
                    R = H if on is None else H[np.abs(H @ on.T).max(1) < 1e-6]
                    hid = [h for h in simple(R) if len(h) > 2 and np.abs(h @ np.array([a, b, c]).T).max() < 1e-6]
                    L0 = less(L, np.vstack([f.sum(0)[None], *([on] if on is not None else []), np.array([a, b, c]), *hid]))
                    if np.abs(y - y @ L0.T @ L0).max() > 1e-5 or 2 * y @ y > KMAX:
                        T[what, when, "known charge out of the space searched"] += 1
                        continue
                    P = Places(f, a, b, c, L0)
                    ok = P.total and abs(P.total) == 3 and (holds(P, y) or holds(P, -y))
                    T[what, when, "found" if ok else "LOST" if P.full else "lost, search cut"] += 1
                    if not ok:
                        print("   ", nm, when, "k_Y", round(2 * float(y @ y), 3), "total", P.total, "complete", P.full, flush=True)
    for k, n in sorted(T.items(), key=str):
        print(k, n)


def sure(seconds, draws, *names):
    """the searches that found no charge, again with other projections and other orders of the states; without names, the strings of again that fall and keep none"""
    global SEED
    M, t0 = pickle.load(open(DIR + "again.pkl", "rb")), time.time()
    names = names or [nm for nm, z in M.items() if not any(x[3] for x in z["own"][2][3])]
    T = C()
    for nm in names:
        if time.time() - t0 > float(seconds):
            print("CLOCK at", nm)
            break
        s, Q, m, N, src = load(nm)
        P, bad = Q.p[N], (Q.N[np.ix_(N, N)] > 0) | Q.root[np.ix_(N, N)]
        on = P[np.flatnonzero(first(P, m[N], bad, limit=20)[2] > 1e-6)]
        r, r0 = [], (s.out["f"], s.roots)
        for k in range(int(draws)):
            SEED, rng = 5 + 100 * k, np.random.default_rng(k)
            o = rng.permutation(len(r0[0][0]))
            s.out["f"], s.roots = (r0[0][0][o], *r0[0][1:]), np.array(r0[1])[rng.permutation(len(r0[1]))]
            z = brief(s, on, True)
            r.append((z[2], sum(len(x[3]) > 0 for x in z[3]), sum(not x[2] for x in z[3])))
        SEED = 5
        T["sites with total three" if r[0][0] else "no site with total three", "a charge" if any(x[1] for x in r) else "none", "cut" if any(x[2] for x in r) else "complete"] += 1
        print(nm, src, "| (sites with total three, with a charge, searches cut) by draw", r, flush=True)
    print(dict(T))


if __name__ == "__main__":
    globals()[sys.argv[1]](*[x for x in sys.argv[2:] if x != "su2"])
