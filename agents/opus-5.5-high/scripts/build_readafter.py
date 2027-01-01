# ruff: noqa: E501, E731, E741, N803, N806
"""build-readafter: let the string turn on its first group, and look for colour, weak force and charge in what is left (report build-readafter.md)
Strings: K:NUM = two operations (build_choose.string), 12:73 and 12:112 = one operation of order twelve, 6:I = one of order six (I of build_onetest).

read NAME...              : places at the origin, first group by the masses on disk or by the rule, places after it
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
        for x, v in zip(n.tolist(), w, strict=True):
            x = tuple(x)
            if x in kind:
                r, g = kind[x]
                self.add(cl[r], g * v, g)
            elif min(x) >= 0:                                             # other highest weights: must cancel
                r, g = ("x" + str(x), 1) if x[0] >= x[1] else ("x" + str((x[1], x[0], x[2])), -1)
                r = "x0" + r if x[0] == x[1] else r
                self.add(cl[r], g * v, g)
                other[x] += 1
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


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
