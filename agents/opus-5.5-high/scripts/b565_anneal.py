# ruff: noqa: E501
"""Annealing over the sets of vevs of one class of parities (task b565-walk); the conditions are those of `strong` in b565_sets.py, plus counting.

Penalties: terms of W with all fields on up to degree DEG (0 is necessary for F = 0 where a common weight exists); F equations of fields that are off with exactly one term on;
more such equations than moduli (fields on minus 14); D = 0 with every |v|^2 >= 1e-4 (non-negative least squares); U(1) left; two components of one multiplet; missing rank in the
blocks of b565_sets.Table.blocks (best H_d); terms of mu of the H_u of the top up to MU vevs (0 = free). Every stored set is evaluated again from the table. A search: no proof.
Run: python FILE TABLE.pkl OUT.jsonl SECONDS SEED DEG MU [KM]
"""

import json
import sys
import time

import a2cubed_alist_ceiling as ce
import b565_sets as bs
import numpy as np
from scipy.optimize import nnls


class Search:
    def __init__(self, path, deg, mu, km):
        t = self.t = bs.Table(path, km)
        d, n = t.d, t.n
        self.d, self.n, self.deg, self.mu = d, n, deg, mu
        self.bit = [(1 << i) for i in range(n)]
        mask = lambda b: sum(1 << i for i in b)  # noqa: E731
        two = lambda xs: np.array([[x & (2**63 - 1), x >> 63] for x in xs], np.int64).reshape(-1, 2)  # noqa: E731
        self.two = two
        self.w = two(sorted({mask(w) for w in t.w if len(w) <= deg}))
        eq = bs.fl.equations(d, deg)
        self.eqf = sorted(eq)
        e = [(self.eqf.index(f), mask(b)) for f, q in eq.items() for b in q.values()]
        self.ei, self.em = np.array([a for a, _ in e]), two([b for _, b in e])
        nh = sum(z == d["phase"]["Hd"] for z in d["cols"]["L"])
        rng, sm, si, self.bl, off = np.random.default_rng(1), [], [], [], 0
        seen = {}
        for h in range(nh):
            mine = []
            for name, (size, sup) in t.blocks(h).items():
                rows, cols = (sorted({x[i] for x in sup}) for i in (0, 1))
                ix, rnd = np.full((len(rows), len(cols)), -1), np.zeros((len(rows), len(cols)))
                for (a, b), s in sup.items():
                    s = tuple(sorted(map(mask, s)))
                    if s not in seen:
                        seen[s] = off
                        off += 1
                        sm += s
                        si += [seen[s]] * len(s)
                    i, j = rows.index(a), cols.index(b)
                    ix[i, j], rnd[i, j] = seen[s], rng.normal()
                mine.append((name, size, ix, rnd))
            self.bl.append(mine)
        self.sm, self.si, self.ne = two(sm), np.array(si), off
        self.mum = two({mask(b): 0 for x in t.mu for b in x if t.muorder(b) <= mu}) if mu else two([])
        self.same = [[i for i, k in enumerate(d["keys"]) if k[0] == a] for a in {k[0] for k in d["keys"]}]
        self.same = [z for z in self.same if len(z) > 1]
        self.s = np.abs(d["xi"]).max()

    def on(self, m, s):
        return ((m[:, 0] & ~s[0]) == 0) & ((m[:, 1] & ~s[1]) == 0)

    def missing(self, s):
        has = np.append(np.bincount(self.si[self.on(self.sm, s)], minlength=self.ne) > 0, False)
        best = None
        for h, bl in enumerate(self.bl):
            r = {}
            for name, size, ix, rnd in bl:
                x = size - (ce.rank(rnd * has[ix]) if ix.size else 0)
                if x > 0:
                    r[name] = x
            z = sum(r.values())
            if best is None or z < best[0]:
                best = z, h, r
        return best

    def cost(self, a):
        x = sum(b for b, q in zip(self.bit, a, strict=True) if q)
        s = self.two([x])[0]
        k = np.flatnonzero(a)
        w = int(self.on(self.w, s).sum())
        c = np.bincount(self.ei[self.on(self.em, s)], minlength=len(self.eqf))
        one, many = int((c == 1).sum()), int((c > 1).sum())
        q = self.d["Q"][k]
        rk = q.shape[1] - np.linalg.matrix_rank(q, 1e-7) if len(k) else 14
        y, res = nnls(q.T / self.s, self.d["xi"] / self.s - q.sum(0) * 1e-4 / self.s, maxiter=2000)
        dup = sum(max(0, int(a[z].sum()) - 1) for z in self.same)
        mu = int(self.on(self.mum, s).sum()) if len(self.mum) else 0
        lack, h, r = self.missing(s)
        p = {"W": 1.0 * min(w, 8), "single": 1.0 * one, "moduli": 1.0 * max(0, many + 14 - len(k)), "D": 3 * min(res, 2) + (0.5 if res > 1e-9 else 0) + 5 * max(0, (y + 1e-4).max() - 0.12), "U(1)": 1.0 * rk, "two": 1.0 * dup, "mu": 0.7 * min(mu, 4), "missing": 1.0 * lack}
        return sum(p.values()), p, (h, r, many, y + 1e-4)


def main(path, out, seconds, seed, deg, mu, km=99):
    t0, S, rng = time.time(), Search(path, int(deg), int(mu), int(km)), np.random.default_rng(int(seed))
    seconds, best, pool, n = float(seconds), None, {}, 0
    full = S.missing(S.two([(1 << S.n) - 1])[0])
    print("fields", S.n, "supports", len(S.sm), "W", len(S.w), "missing with all on", full, round(time.time() - t0), "s", flush=True)
    t0, period = time.time(), 60.0
    while (t := time.time() - t0) < seconds:
        u = (t % period) / period
        if best is None or (u < 0.02 and cyc != int(t / period)):  # noqa: F821
            cyc = int(t / period)  # noqa: F841
            a = rng.random(S.n) < 0.4 if best is None or rng.random() < 0.6 else np.array(best[3])
            c = S.cost(a)
        temp = 0.9 * (1 - u) ** 2 + 0.12
        b = a.copy()
        r = rng.random()
        if r < 0.5:
            i = rng.integers(S.n)
            b[i] ^= True
        elif r < 0.9:
            i, j = rng.choice(np.flatnonzero(b)), rng.choice(np.flatnonzero(~b))
            b[i], b[j] = False, True
        else:
            b[rng.choice(S.n, 3, replace=False)] ^= True
        if b.sum() < 14:
            continue
        x = S.cost(b)
        n += 1
        if x[0] < c[0] - temp * np.log(rng.random() + 1e-300):
            a, c = b, x
            if best is None or c[0] < best[0] - 1e-9:
                best = (*c, a.copy())
                print("  ", round(t), "s", n, round(c[0], 2), {k: round(z, 2) for k, z in c[1].items() if z}, "on", int(a.sum()), "eqs", c[2][2], c[2][1], flush=True)
            if c[0] < best[0] + 1.01 and sum(z for k, z in c[1].items() if k != "missing") < 1e-9:
                pool[tuple(np.flatnonzero(a).tolist())] = c
    rows = sorted(pool.items(), key=lambda z: z[1][0])[:40]
    print("evaluated", n, "consistent sets", len(pool), "least missing", rows and rows[0][1][0], flush=True)
    with open(out, "a", encoding="utf8") as h:
        for on, (cc, _, (hd, lack, many, y)) in rows:
            h.write(json.dumps({"key": S.d["key"], "class": S.d["line"], "H_d": hd, "mode": "annealed", "degree": S.deg, "mu absent up to": S.mu, "missing": lack, "cost": cc, "F equations to solve": many, "on": on, "|v|^2": [float(f"{z:.6g}") for z in y],
                                "equations with one term, with any, by degree": {k: S.t.singles(on, k) for k in (6, 7, 8)}, "terms of W on, common weight": S.t.strong(on, 8)}, separators=(",", ":"), default=int) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
