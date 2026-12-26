# ruff: noqa: E501
"""Search for one set of vevs of one content that passes everything at once (task e62f-set; general since allorders-scan). Input: e62f_set_labels.py or allorders_labels.py and
e62f_set_rules.py.

The vevs are the neutral fields that the discrete symmetry of the chosen character leaves invariant; with its phases every matrix splits in blocks (Problem.setup_matrices).
Example, E62FC0CF2572 with the Z3 of phases (Q, u, d, L, e, H_u, H_d) = (0, 2, 1, 1, 0, 1, 2): SU(3)_w -> SU(2) x U(1) eats the H doublet 38 and one L doublet among 39, 68, 84, 88.0,
and the wanted ranks are HL 3x3 = 2, 117x88.1 = 1, Qb x Q77 = 1, db1 x d2 = 4, db0 x d0 = 2, eb18 x e17 = 1, [L1 without the eaten one; eb63] x e0 = 4, up and down 3x3 = 3.
The light H_u must contain a field with a cubic top coupling.
Strong F condition with generic coefficients (W cut at a degree): A = terms with every field on, B(Z) = terms linear in a field Z that is off.
  (a) A empty, or no y with y.a = 1 for all a in A;   (b) no B(Z) of one element, and the differences of the B(Z) modulo span(A) admit independent generic
  representatives (Rado / Bernstein), one equation less for each broken hidden root that ties two of them.
Run: python FILE LABELS.pkl TERMS.pkl CHAR DEGREE SECONDS SEED OUT.jsonl
"""

import json
import os
import pickle
import sys
import time

import numpy as np
from e62f_set_rules import Content, bar, guard, memory, pairs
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
        self.same = [np.uint64(sum(1 << j for j in range(self.n) if c.mult[j] == c.mult[i] and j != i) % 2**64) for i in range(self.n)]  # above 64 fields the masks are not valid: only the solvers of wide2_chosen.py, which do not use them, may be run
        self.links()

    def pos(self, name):
        return self.c.name.index(name)

    def setup_matrices(self):
        """Mass blocks, Higgs block, Yukawa stacks and eaten states, all from the types and the phases of the content.

        A mass block pairs the fields of a type at phase a (columns) with those of the conjugate type at phase -a (rows). A broken vector with Standard Model charge eats one
        combination on each side, so the wanted rank is min(rows, columns) - eaten, and one less in the Higgs block H(H_u phase) x L(H_d phase): one light pair, by zeros.
        Stack of a Yukawa matrix: [[Y.v, A^T], [B, 0]] with A the mass block of the row fields and B that of the column fields; its wanted rank is that of all those fermions
        massive. STRONG (environment ALLORDERS_STRONG, default 1): the blocks A and B must also have their own rank; 0 is the convention of the first runs of E62FC0CF2572.
        """
        c, st, ph, n = self.c, self.t["st"], self.c.phase, self.c.mod
        lp = c.char["phases"]
        s = lambda t, p: [j for j in st.get(t, []) if ph[j] == p % n]  # noqa: E731
        strong = os.environ.get("ALLORDERS_STRONG", "1") == "1"
        self.h1, self.l2, self.l1 = s("H", lp["Hu"]), s("L", lp["Hd"]), s("L", lp["L"])
        # eaten states: field i of class (type, phase) is the partner of the neutral field j under a broken vector
        self.eat = {}
        lab = {}
        for j in range(len(c.comp)):
            lab.setdefault((*c.p[j].tolist(), *c.g[j].tolist(), *c.r[j].tolist(), *c.pr[j].tolist()), []).append(j)
        self.eatk = [[] for _ in c.eaten]
        for k, p6 in enumerate(c.eaten):
            for j in c.v:
                for i in lab.get((*(c.p[j] + p6).tolist(), *c.g[j].tolist(), *c.r[j].tolist(), *c.pr[j].tolist()), []):
                    if c.type[i] != "1":
                        self.eat.setdefault((c.type[i], ph[i]), {}).setdefault(k, []).append((i, c.of[j]))
                        self.eatk[k].append(c.of[j])
        ke = lambda cl: len(self.eat.get(cl, {}))  # noqa: E731
        self.blocks, self.want, self.sym, info = {}, {}, set(), {}
        for a, b in pairs(st):
            for p in sorted({ph[j] for j in st[b]}, reverse=True):
                rows, cols = s(a, -p), s(b, p)
                if not rows or a == b and p > -p % n:
                    continue
                higgs = (a, b) == ("H", "L") and p == lp["Hd"] % n
                want = min(len(rows) - ke((a, -p % n)), len(cols) - ke((b, p))) - higgs
                name = "HL" if higgs else f"{b}{p}"
                info[b, p] = info[a, -p % n] = name, want
                if higgs:
                    self.hwant = want
                elif want < 1:
                    continue
                self.blocks[name] = rows, cols
                self.want[name] = want
                if a == b:
                    self.sym.add(name)
        self.want.pop("HL", None)
        assert "HL" in self.blocks, "no Higgs block"
        self.yuk, self.stk = {}, {}
        for name, (a, b, h) in {"up": ("Q", "u", "H"), "down": ("Q", "d", "L"), "lep": ("L", "e", "L")}.items():
            rows, cols = s(a, lp[a]), s(b, lp[b])
            self.yuk[name] = rows, cols, self.h1 if h == "H" else self.l2
            ab = [info.get((x, lp[x] % n), (None, 0)) for x in (a, b)]
            ab = [x if x in self.blocks else None for x, _ in ab]
            nr = len(rows) - ke((a, lp[a] % n)) + (len(self.blocks[ab[1]][0]) - ke((bar(b), -lp[b] % n)) if ab[1] else 0)
            nc = len(cols) - ke((b, lp[b] % n)) + (len(self.blocks[ab[0]][0]) - ke((bar(a), -lp[a] % n)) if ab[0] else 0)
            self.stk[name] = {"A": ab[0], "B": ab[1], "want": min(nr, nc) - ("HL" in ab), "rows": min(nr, nc) == nr and not ke((a, lp[a] % n)), "columns": min(nr, nc) == nc and not ke((b, lp[b] % n)),
                              "classes": ((a, lp[a] % n), (b, lp[b] % n))}  # fmt: skip
            if not strong:
                for x in ab:
                    if x != "HL":
                        self.want.pop(x, None)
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
        for k in self.sym:  # a real type: symmetric mass matrix
            z = self.ent[k][1].reshape(self.ent[k][0])
            self.coef[z] = self.coef[np.minimum(z, z.T)]
        cub = [f for f, o in self.t["first"].items() if o == 0 and len(f) == 3 and c.type[f[2]] == "H" and f[0] in self.yuk["up"][0] and f[1] in self.yuk["up"][1]]
        self.cubic = sorted({self.h1.index(f[2]) for f in cub if f[2] in self.h1})
        self.x = np.random.default_rng(9).uniform(0.6, 1.6, self.n)
        self.part = [next((j for z in self.eat.get(("L", lp["L"] % n), {}).values() for i, j in z if i == x), None) for x in self.l1]  # partners of the eaten lepton doublet

    def stack(self, m, name, v, bits=None):
        """Mass matrix of all fermions of one charge with the Higgs direction v; with BITS the eaten combinations are projected out."""
        z = self.stk[name]
        (a, b), y = z["classes"], m[name] @ v
        pr = lambda cl, k: np.eye(k) if bits is None else self.project(cl, bits)  # noqa: E731
        pa, pb = pr(a, len(y)), pr(b, y.shape[1])
        top = [pa @ y @ pb]
        if z["A"]:
            top.append(pa @ m[z["A"]].T @ pr((bar(a[0]), -a[1] % self.c.mod), len(m[z["A"]])))
        x = np.hstack(top)
        if z["B"]:
            low = pr((bar(b[0]), -b[1] % self.c.mod), len(m[z["B"]])) @ m[z["B"]] @ pb
            x = np.vstack([x, np.hstack([low, np.zeros((len(low), x.shape[1] - low.shape[1]))])])
        return x

    def total(self):
        """Number of matter conditions asked: a mass for every extra pair, the ranks of the three stacks, the light Higgs pair (mu absent), its cubic top, the broken vectors."""
        return sum(self.want.values()) + self.hwant + sum(z["want"] for z in self.stk.values()) + 2 + len(self.eatk) // 2

    def fields(self, cl):
        return [j for j in self.t["st"].get(cl[0], []) if self.c.phase[j] == cl[1]]

    def project(self, cl, bits):
        """Projector that removes the combinations eaten in the class cl with the vevs BITS."""
        f = self.fields(cl)
        g = np.zeros((len(self.eat.get(cl, {})), len(f)))
        for k, z in enumerate(self.eat.get(cl, {}).values()):
            for i, j in z:
                g[k, f.index(i)] += self.x[j] * bits[j]
        g = g[np.abs(g).max(1) > 0] if len(g) else g
        return np.eye(len(f)) - (np.linalg.pinv(g) @ g if len(g) else 0)

    def unbroken(self, bits):
        """Broken vectors with Standard Model charge that no vev of the set breaks."""
        return sum(not any(bits[j] for j in z) for z in self.eatk) // 2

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
        if r < self.hwant:
            out["HL"] = self.hwant - r
        if r > self.hwant:
            out["mu"] = 1
        if m["HL"].shape[0] == m["HL"].shape[1]:
            hu, hd = u[:, -1], vt[-1]  # with full rank the lightest combination
        else:  # some null direction on each side
            rng = np.random.default_rng(13)
            hu, hd = (rng.normal(size=len(x) - r) @ x[r:] if len(x) > r else x[-1] for x in (u.T, vt))
        if r > self.hwant and self.cubic:  # cheapest repair: judge the Yukawas with the best row
            h = min(self.cubic, key=lambda i: int((np.abs(m["HL"][i]) > 0).sum()))
            hu = np.eye(len(self.h1))[h]
            out["mu"] = int((np.abs(m["HL"][h]) > 0).sum())
        if not any(abs(hu[i]) > 1e-9 for i in self.cubic):
            out["top"] = 1
        if x := self.unbroken(bits):
            out["weak"] = x
        for k, v in (("up", hu), ("down", hd), ("lep", hd)):
            if (x := rk(self.stack(m, k, v, bits))) < self.stk[k]["want"]:
                out[k] = self.stk[k]["want"] - x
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


def clean_of(c):
    return None if c[1] is None else {"missing": c[0], "what": c[1], "set": c[2]}


def search(p, seconds, seed, log=print):
    rng, t0 = np.random.default_rng(seed), time.time()
    best, found, tried, hist = (99,), [], 0, {}
    clean = [99, None, None]  # fewest missing matter conditions among the sets with the F conditions (W to the degree of the lists) and D = 0 in order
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
                if not any(v[2][:3]) and v[3] <= 1e-7 and not v[4] and sum(v[1].values()) < clean[0] and len(p.support(p.bits(s))) == int(p.bits(s).sum()):
                    clean[:] = sum(v[1].values()), dict(v[1]), [p.c.name[p.c.v[i]] for i in np.flatnonzero(p.bits(s))]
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
    search.clean = clean
    return best, found, tried, dict(sorted(hist.items())[:8])


def main(labels, terms, char, deg, seconds, seed, out):
    guard()
    p = Problem(labels, terms, int(char), int(deg))
    print("char", char, "fields", p.n, "charges", p.full, "cubic", [p.c.name[p.h1[i]] for i in p.cubic], "| all on:", p.cost(np.uint64((1 << p.n) - 1)), flush=True)
    best, found, tried, hist = search(p, float(seconds), int(seed))
    r = {"char": int(char), "deg": int(deg), "seconds": float(seconds), "seed": int(seed), "sets tried": tried, "lowest costs of the runs": hist, "best": [best[0], best[1], [int(x) for x in best[2]], best[3], best[4]], "names": best[5],
         "total wanted": p.total(), "fewest missing with F and D in order": clean_of(search.clean),
         "found": [[p.c.name[p.c.v[i]] for i in np.flatnonzero(p.bits(s))] for s, ok in found if ok][:20], "found but D = 0 switches some off": sum(not ok for _, ok in found)}  # fmt: skip
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(r) + "\n")
    print(json.dumps(r), f"{memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
