# ruff: noqa: E501
"""Search for one set of vevs of E62FC0CF2572 that passes everything at once (task e62f-set). Input: e62f_set_labels.py and e62f_set_rules.py.

With the Z3 of phases (Q, u, d, L, e, H_u, H_d) = (0, 2, 1, 1, 0, 1, 2) every matrix splits in blocks. SU(3)_w -> SU(2) x U(1): the eaten H doublet is 38 (partner of the neutral
field 40), the eaten L doublet lies among 39, 68, 84, 88.0 (partners 41, 69, 86, 89.0). So the wanted ranks are
  HL 3x3 = 2 (one light pair, by zeros)   117x88.1 = 1   Qb x Q77 = 1   db1 x d2 = 4   db0 x d0 = 2   eb18 x e17 = 1   [L1 without the eaten one; eb63] x e0 = 4
  up 3x3 = 3 with the light H_u           down 3x3 = 3 with the light H_d      the light H_u must contain a field with a cubic top coupling.
Strong F condition with generic coefficients (W cut at a degree): A = terms with every field on, B(Z) = terms linear in a field Z that is off.
  (a) A empty, or no y with y.a = 1 for all a in A;   (b) no B(Z) of one element, and the differences of the B(Z) modulo span(A) admit independent generic
  representatives (Rado / Bernstein), one equation less for each broken hidden root that ties two of them.
Run: python FILE LABELS.pkl TERMS.pkl CHAR DEGREE SECONDS SEED OUT.jsonl
"""

import json
import pickle
import sys
import time

import numpy as np
from e62f_set_rules import Content, guard, memory
from scipy.optimize import linprog, nnls

ONE = np.uint64(1)


class Problem:
    def __init__(self, labels, terms, char, deg):
        c = self.c = Content(labels, char)
        with open(terms, "rb") as h:
            t = self.t = pickle.load(h)
        self.deg, self.n = deg, len(c.v)
        self.setup_matrices()
        self.setup_w([r for r in t["W"] if r.shape[1] <= deg])
        self.full = int(np.linalg.matrix_rank(c.dq, tol=1e-7))
        u, s, _ = np.linalg.svd(c.dq.T, full_matrices=False)
        u = u[:, s > 1e-8 * s[0]]
        assert np.abs(u @ (u.T @ c.dt) - c.dt).max() < 1e-7
        self.a, self.b = (c.dq @ u).T, u.T @ c.dt
        self.same = [np.uint64(sum(1 << j for j in range(self.n) if c.mult[j] == c.mult[i] and j != i)) for i in range(self.n)]
        self.links()

    def pos(self, name):
        return self.c.name.index(name)

    def setup_matrices(self):
        c, st, ph = self.c, self.t["st"], self.c.phase
        s = lambda t, p: [j for j in st[t] if ph[j] == p]  # noqa: E731
        self.h1, self.l2, self.l1 = s("H", 1), s("L", 2), s("L", 1)
        self.blocks = {"HL": (self.h1, self.l2), "L0": (s("H", 0), s("L", 0)), "Q": (s("Qb", 1), s("Q", 2)), "d1": (s("db", 1), s("d", 2)), "d0": (s("db", 0), s("d", 0)),
                       "e1": (s("eb", 2), s("e", 1)), "e0": (s("eb", 0), s("e", 0))}  # fmt: skip
        self.want = {"L0": 1, "Q": 1, "d1": 4, "d0": 2, "e1": 1}
        q0, u2, d1, e0 = s("Q", 0), s("u", 2), s("d", 1), s("e", 0)
        self.yuk = {"up": (q0, u2, self.h1), "down": (q0, d1, self.l2), "lep": (self.l1, e0, self.l2)}
        self.ent, masks, start = {}, [], [0]
        for k, z in {**self.blocks, **self.yuk}.items():
            shape = tuple(map(len, z))
            idx = []
            for x in np.ndindex(shape):
                f = tuple(a[i] for a, i in zip(z, x, strict=True))
                m = self.t["entries"].get(f, np.zeros(0, np.uint64))
                masks.append(m if len(m) else np.array([2**64 - 1], np.uint64))
                start.append(start[-1] + len(masks[-1]))
                idx.append(len(masks) - 1)
            self.ent[k] = shape, np.array(idx)
        self.masks, self.start = np.concatenate(masks), np.array(start[:-1])
        rng = np.random.default_rng(7)
        self.coef = rng.normal(size=len(start) - 1) + np.sign(rng.normal(size=len(start) - 1))
        cub = [f for f, o in self.t["first"].items() if o == 0 and len(f) == 3 and c.type[f[2]] == "H"]
        self.cubic = sorted({self.h1.index(f[2]) for f in cub if f[2] in self.h1})
        part = {"39.0": "41.0", "68.0": "69.0", "84.0": "86.0", "88.0": "89.0"}
        self.part = [c.of[self.pos(part[c.name[j]])] for j in self.l1]
        self.x = np.random.default_rng(9).uniform(0.6, 1.6, self.n)

    def setup_w(self, rows):
        """Exponent table; for each (term, field with exponent 1): the term without the field."""
        ex = np.concatenate([np.array([np.bincount(r, minlength=self.n) for r in w], np.int8).reshape(-1, self.n) for w in rows])
        self.ex = ex.astype(float)
        self.wm = np.zeros(len(ex), np.uint64)
        for j in range(self.n):
            self.wm |= np.where(ex[:, j] > 0, ONE << np.uint64(j), np.uint64(0))
        t, z = np.nonzero(ex == 1)
        o = np.argsort(z, kind="stable")
        self.bt, self.bz = t[o], z[o]
        self.bm = self.wm[self.bt] & ~(ONE << self.bz.astype(np.uint64))
        rng = np.random.default_rng(3)
        self.rnd = rng.normal(size=len(self.bt))

    def links(self):
        """For each hidden root: pairs (field, field it reaches)."""
        c, d = self.c, self.c.d
        sm = np.array(d["sm"])
        g = np.rint(d["gram"]).astype(np.int64)
        self.reach = []
        at = {(c.comp[j][0], tuple(c.q[j].tolist())): c.of[j] for j in c.v}
        for r in np.array(d["roots"]):
            if (r @ g @ sm.T).any():
                continue
            z = [(i, at[k]) for i, j in enumerate(c.v) if (k := (c.comp[j][0], tuple((c.q[j] + r).tolist()))) in at]
            self.reach.append(z)

    # ------------------------------------------------------------ the tests
    def entries(self, s):
        ok = np.add.reduceat((self.masks & ~s) == 0, self.start) > 0
        return {k: (self.coef[i] * ok[i]).reshape(sh) for k, (sh, i) in self.ent.items()}

    def matter(self, s, bits):
        """Missing things: {name: number}."""
        m, out = self.entries(s), {}
        rk = lambda a: int(np.linalg.matrix_rank(a, tol=1e-9)) if a.any() else 0  # noqa: E731
        for k, w in self.want.items():
            if (r := rk(m[k])) < w:
                out[k] = w - r
        u, w, vt = np.linalg.svd(m["HL"])
        r = int((w > 1e-9).sum())
        if r < 2:
            out["HL"] = 2 - r
        if r == 3:
            out["mu"] = 1
        hu, hd = u[:, 2], vt[2]  # with r = 3 the lightest combination
        if r == 3:  # cheapest repair: judge the Yukawas with the best row
            h = min(self.cubic, key=lambda i: int((np.abs(m["HL"][i]) > 0).sum()))
            hu = np.eye(3)[h]
            out["mu"] = int((np.abs(m["HL"][h]) > 0).sum())
        if not any(abs(hu[i]) > 1e-9 for i in self.cubic):
            out["top"] = 1
        for k, v in (("up", hu), ("down", hd)):
            if (x := rk(m[k] @ v)) < 3:
                out[k] = 3 - x
        g = np.array([self.x[p] * bits[p] for p in self.part])
        y = m["lep"] @ hd
        if g.any():
            y = y - np.outer(g, g @ y) / (g @ g)
        else:
            out["weak"] = 1
        x = np.vstack([y, m["e0"]])
        if (x := rk(x)) < 4:
            out["lep"] = 4 - x
        return out

    def fterm(self, s, bits):
        """(size of A if it has a common weight else 0, lone equations, equations too many)."""
        on = (self.wm & ~s) == 0
        a = self.ex[on][:, bits]
        n, bad = a.shape[1], 0
        ra = 0
        if len(a):
            ra = int(np.linalg.matrix_rank(a, tol=1e-9))
            if np.linalg.matrix_rank(np.c_[a, np.ones(len(a))], tol=1e-9) == ra:
                bad = len(a)
        k = np.flatnonzero(((self.bm & ~s) == 0) & ~bits[self.bz])
        if not len(k):
            return bad, 0, 0, ra, 0
        z, first, cnt = np.unique(self.bz[k], return_index=True, return_counts=True)
        lone = int((cnt == 1).sum())
        v = np.zeros((len(z), n))
        for i, (f, m) in enumerate(zip(first, cnt, strict=True)):
            if m > 1:
                j = k[f : f + m]
                e = self.ex[self.bt[j]][:, bits]
                v[i] = self.rnd[j[1:]] @ (e[1:] - e[0])
        r = int(np.linalg.matrix_rank(np.vstack([a, v]), tol=1e-9)) - ra
        many = int((cnt > 1).sum()) - r
        if many > 0:
            many = max(0, many - self.ties(bits, {int(x) for x, m in zip(z, cnt, strict=True) if m > 1}))
        return bad, lone, many, ra, len(z)

    def ties(self, bits, eqs):
        """Hidden roots that relate equations of off fields, each used once (matching)."""
        adj = [[b for a, b in r if bits[a] and b in eqs] for r in self.reach]
        own = {}

        def go(i, seen):
            for b in adj[i]:
                if b not in seen:
                    seen.add(b)
                    if b not in own or go(own[b], seen):
                        own[b] = i
                        return True
            return False
        return sum(go(i, set()) for i in range(len(adj)))

    def flat(self, bits):
        """(residual of D = 0, charges not broken)."""
        a = self.a[:, bits]
        _, r = nnls(a, self.b)
        return r, self.full - int(np.linalg.matrix_rank(a, tol=1e-7))

    def support(self, bits):
        """Largest part of the set that D = 0 can keep on."""
        on = np.flatnonzero(bits)
        n, a = len(on), self.a[:, on]
        z = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, -self.b], b_eq=np.zeros(len(a)), bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
        return [int(i) for i, y in zip(on, z.x[:n], strict=True) if y > 1e-6] if z.status == 0 else []

    def bits(self, s):
        return (int(s) >> np.arange(self.n) & 1).astype(bool) if self.n < 63 else None

    def cost(self, s):
        b = self.bits(s)
        m = self.matter(s, b)
        f = self.fterm(s, b)
        r, u = self.flat(b)
        c = 1.0 * sum(m.values()) + (0.7 + 0.15 * min(f[0], 12) if f[0] else 0) + 0.8 * f[1] + 0.6 * f[2] + (0.6 + min(r, 3) if r > 1e-7 else 0) + 0.5 * u
        return c, m, f, round(float(r), 3), u


def search(p, seconds, seed, log=print):
    rng, t0 = np.random.default_rng(seed), time.time()
    best, found, tried, hist = (99,), [], 0, {}
    memo = {}

    def value(s):
        nonlocal tried
        k = int(s)
        if k not in memo:
            if len(memo) > 60000:
                memo.clear()
            memo[k] = p.cost(s)
            tried += 1
        return memo[k]

    while time.time() - t0 < seconds:
        s = np.uint64(0)
        for i in rng.permutation(p.n):
            if rng.random() < rng.uniform(0.3, 0.9) and not (s & p.same[i]):
                s |= ONE << np.uint64(i)
        v = value(s)
        steps, hot = 6000, 1.2
        low = v[0]
        for k in range(steps):
            t = hot * (0.06 / hot) ** (k / steps)
            i = int(rng.integers(p.n))
            z = s ^ (ONE << np.uint64(i))
            if z & (ONE << np.uint64(i)):
                z &= ~p.same[i]
            if rng.random() < 0.4:
                j = int(rng.integers(p.n))
                z ^= ONE << np.uint64(j)
                if z & (ONE << np.uint64(j)):
                    z &= ~p.same[j]
            w = value(z)
            if w[0] <= v[0] or rng.random() < np.exp((v[0] - w[0]) / t):
                s, v = z, w
                low = min(low, v[0])
                if v[0] < best[0]:
                    best = (*v, [p.c.name[p.c.v[i]] for i in np.flatnonzero(p.bits(s))])
                    log(round(time.time() - t0), "s", best[:5], "vevs", len(best[5]), flush=True)
                if v[0] < 1e-9 and int(s) not in {f[0] for f in found}:
                    keep = p.support(p.bits(s))
                    found.append((int(s), len(keep) == int(p.bits(s).sum())))
                    if found[-1][1]:
                        log("FOUND", best[5], flush=True)
            if time.time() - t0 > seconds:
                break
        hist[round(low, 2)] = hist.get(round(low, 2), 0) + 1
    return best, found, tried, dict(sorted(hist.items())[:8])


def main(labels, terms, char, deg, seconds, seed, out):
    guard()
    p = Problem(labels, terms, int(char), int(deg))
    print("char", char, "fields", p.n, "charges", p.full, "cubic", [p.c.name[p.h1[i]] for i in p.cubic], "| all on:", p.cost(np.uint64((1 << p.n) - 1)), flush=True)
    best, found, tried, hist = search(p, float(seconds), int(seed))
    r = {"char": int(char), "deg": int(deg), "seconds": float(seconds), "seed": int(seed), "sets tried": tried, "lowest costs of the runs": hist, "best": [best[0], best[1], [int(x) for x in best[2]], best[3], best[4]], "names": best[5],
         "found": [[p.c.name[p.c.v[i]] for i in np.flatnonzero(p.bits(s))] for s, ok in found if ok][:20], "found but D = 0 switches some off": sum(not ok for _, ok in found)}  # fmt: skip
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(r) + "\n")
    print(json.dumps(r), f"{memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
