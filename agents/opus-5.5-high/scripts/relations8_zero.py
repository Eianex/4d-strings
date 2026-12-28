# ruff: noqa: E402, E501, I001
r"""Content 56, vacuum with one U(1) unbroken: isolated zeros of F and D with the calculated coefficients, their series, and how much the heavy part of ln J depends on the rest (task relations-8).

W to degree TOP.  One vector of numbers per hidden invariant, the SAME for the F equations and for the mass matrices (otherwise the Goldstones take false masses).  Calculated: degree 3 and 4 (data/relations8_56_quartic.json),
degree 5 and 6 (data/relations8_56_coefficients.json); exact zeros of the ordering rule to degree 8, in F and in the masses; the rest drawn with the law (g_st Lambda)^(k-3).
S = sum of w ln m over the pairs that take a mass from W (w = -1 for Q and d, +1 for L and e), canonical fields, D = 0: the part of ln J of the heavy pairs.
    rho       size per field of the strongest neutral product of vevs (m15_exact_zero.Rho)
    pull      d S / d ln|c| of every drawn invariant, through the vevs and in the masses; the quadrature is the change of S for a factor e in each
Run: python FILE coefficients LABELS FIELDS CACHE SAMPLES | zeros LABELS FIELDS CACHE TOP SEEDS STARTS OUT.pkl | report OUT.pkl ...     (LABELS: relations3_labels.py, FIELDS: relations4_exact.fields)
"""

import json
import pickle
import sys
import tempfile
import time
from collections import Counter, defaultdict
from fractions import Fraction

import m1_m4_physics as ph

STATES = ph.Physics.states
import m1_m4_vacuum as mv
import m4_exact_zero as ez
import m15_exact_zero as mz                                                 # empties mv.Exact and Physics.states: put back below
import numpy as np
from generic_count_zeros import Rule

DATA = ez.DATA
KEY, HIGH, W = "56", DATA / "relations8_56_coefficients.json", {"Q": -1, "u": 0, "d": -1, "L": 1, "e": 1}
RANK = {"Q": 3, "u": 2, "d": 6, "L": 4, "e": 9}                             # relations8_index.py
mv.QUARTIC[KEY] = "relations8_56_quartic.json"
ph.Physics.states = STATES
_old = ez.coefficients
ez.coefficients = lambda key: HIGH if key == KEY else _old(key)
INDEX = json.loads((DATA / "relations8_index.json").read_text())


class Problem:
    def __init__(self, labels, fields, cache, top, seed):
        rule = Rule(fields, cache)
        q = mv.Model(labels).c.q
        at = set(rule.at) | rule.osc

        def zero(fl):
            if not 4 < len(fl) <= 8:
                return False
            z = [tuple(q[j].tolist()) for j in fl]
            s = sum(q[j] for j in fl)
            if s.any():                                                     # a charged pair: the second field moved to the weight that makes the product neutral
                z[1] = tuple((q[fl[1]] - s).tolist())
                if z[1] not in at:
                    return False
            return rule(z) == "zero"

        self.p = p = mz.scaled(ez.problem(labels, INDEX["vevs"], seed, fields, cache, top))
        assert p.worst < 1e-9 and p.ne == len(INDEX["equations"]), (p.worst, p.ne)
        self.P = P = ph.Physics(None, None, None, seed, True, p)
        self.t, c, self.n, self.top = p.t, p.t.c, p.t.n, top
        self.names = INDEX["vevs"]
        rows = defaultdict(list)                                            # ids -> [vector of a component], with what is known of it
        fix, self.f = defaultdict(list), []
        for i, (r, e, k) in enumerate(zip(p.r, p.e, p.known, strict=True)):
            fl = [p.rows[r], *(self.t.on[a] for a in np.repeat(np.arange(self.n), e.astype(int)))]
            ids, v = tuple(sorted(c.comp[j][0] for j in fl)), c.vector(fl)
            rows[ids].append(v)
            self.f.append((ids, v))
            if k:
                fix[ids].append((v, p.val[i]))
        self.mass, self.stat = {k: [] for k in W}, Counter()
        for k in W:
            a, b = ct_blocks(p.ct, k)
            for i, x in enumerate(a):
                for j, y in enumerate(b):
                    for d in range(1, top - 1):
                        for z in self.t.rows([x, y], d):
                            fl = [x, y, *(self.t.on[s] for s in z)]
                            ids, v = tuple(sorted(c.comp[s][0] for s in fl)), c.vector(fl)
                            rows[ids].append(v)
                            if d <= 2:
                                val = P.number(fl, 2)
                                fix[ids].append((v, 0.0 if val == "missing" else val))
                            elif zero(fl):
                                fix[ids].append((v, 0.0))
                            self.mass[k].append((i, j, np.bincount(z, minlength=self.n), ids, v))
            self.stat[k] = len(self.mass[k])
        rule.save()
        # every F component known to vanish does not appear in p: put it in from the rule
        for x in p.rows:
            for d in range(4, min(top, 8)):
                for z in self.t.rows([x], d):
                    fl = [x, *(self.t.on[s] for s in z)]
                    if zero(fl):
                        fix[tuple(sorted(c.comp[s][0] for s in fl))].append((c.vector(fl), 0.0))
        self.a, self.free, self.misfit = {}, {}, 0.0
        for ids, vs in sorted(rows.items()):
            k, v = len(ids), np.array(vs, complex)
            rng = np.random.default_rng([seed, *ids])
            a, base = np.zeros(v.shape[1], complex), np.eye(v.shape[1])
            if fix[ids]:
                m, b = np.array([x for x, _ in fix[ids]], complex), np.array([x for _, x in fix[ids]], complex)
                a = np.linalg.pinv(m, rcond=1e-9) @ b
                self.misfit = max(self.misfit, float(np.abs(m @ a - b).max()))
                _, s, w = np.linalg.svd(m)
                base = w[int((s > 1e-9).sum()) :].conj().T
            z = np.zeros_like(a)
            if base.shape[1] and np.abs(v @ base).max() > 1e-9:
                z = base @ (rng.normal(size=base.shape[1]) + 1j * rng.normal(size=base.shape[1]))
                z = z / np.abs(v @ z).max() * (mv.GST * mv.LAM) ** (k - 3)
            self.a[ids], self.free[ids] = a + z, z
        p.val = np.array([self.a[i] @ v for i, v in self.f])
        p.c = [[(complex(x), Fraction(float(y)).limit_denominator(20736)) for x, y in zip(self.a[i], v, strict=True) if y] for i, v in self.f]
        self.mf = {k: (np.array([[i, j] for i, j, *_ in m]), np.array([e for _, _, e, *_ in m], float), np.array([self.a[i] @ v for *_, i, v in m]), [i for *_, i, _ in m], np.array([self.free[i] @ v for *_, i, v in m])) for k, m in self.mass.items()}
        self.shape = {k: tuple(map(len, ct_blocks(p.ct, k))) for k in W}
        self.rho = mz.Rho(p)

    def matrix(self, k, y, free=False):
        ix, e, val, _, fr = self.mf[k]
        w = np.exp(e @ (y[: self.n] + 1j * y[self.n :]))
        m = np.zeros(self.shape[k], complex)
        np.add.at(m, (ix[:, 0], ix[:, 1]), w * val)
        return m, w * (fr if free else val)

    def heavy(self, y):
        """(S, {kind: masses}, largest singular value that symmetry makes zero / least kept)."""
        s, out, gap = 0.0, {}, 0.0
        for k, w in W.items():
            x = np.linalg.svd(self.matrix(k, y)[0], compute_uv=False)
            out[k] = x[: RANK[k]]
            gap = max(gap, float(x[RANK[k]] / x[RANK[k] - 1])) if len(x) > RANK[k] else gap
            s += w * float(np.log(x[: RANK[k]]).sum())
        return s, out, gap

    def pull(self, y):
        """{ids: d S / d ln|c|} of the drawn part of every invariant."""
        n, p, eps = self.n, self.p, 1e-5
        g = np.array([(self.heavy(y + eps * u)[0] - self.heavy(y - eps * u)[0]) / 2 / eps for u in np.eye(2 * n)])
        x = np.exp(p.e @ (y[:n] + 1j * y[n:]))
        size = np.bincount(p.r, np.abs(x * p.val), p.ne)
        lam = -np.linalg.pinv(p.every(y)[1], rcond=1e-10).T @ g
        out = defaultdict(float)
        for i, (ids, v) in enumerate(self.f):
            z = x[i] * (self.free[ids] @ v) / size[p.r[i]]
            out[ids] += lam[p.r[i]] * z.real + lam[p.ne + p.r[i]] * z.imag
        for k, w in W.items():
            if w:
                m, _ = self.matrix(k, y)
                u, s, vt = np.linalg.svd(m)
                r = RANK[k]
                inv = vt[:r].conj().T @ np.diag(1 / s[:r]) @ u[:, :r].conj().T
                ix, _, _, ids, _ = self.mf[k]
                for (i, j), z, t in zip(ix, self.matrix(k, y, True)[1], ids, strict=True):
                    out[t] += w * float((inv[j, i] * z).real)
        return {k: v for k, v in out.items() if np.abs(self.free[k]).max() > 0}, g


def ct_blocks(ct, k):
    return ct.blocks[k]


def zeros(labels, fields, cache, top, seeds, starts, out, roof=1.0):
    res = []
    for seed in map(int, seeds.split(",")):
        t0 = time.time()
        q = Problem(labels, fields, cache, int(top), seed)
        p, n = q.p, q.n
        if seed == int(seeds.split(",")[0]):
            print("terms of F", dict(sorted(Counter(p.k.tolist()).items())), {f"{a} {b}": v for (a, b), v in sorted(p.stat.items())}, "| of the masses", dict(q.stat), f"| misfit {q.misfit:.1e}", flush=True)
        z = p.solve(int(starts), 7, log=False, up=float(roof), low=1e-8)
        for _, y in z:
            y = p.newton(y)
            if y is None:
                continue
            s, m, gap = q.heavy(y)
            d, _ = q.pull(y)
            v = np.array(list(d.values()))
            r = {"seed": seed, "top": int(top), "rho": float(np.exp(q.rho(y[:n])[0])), "S": s, "gap": gap, "flat": p.flat(y)[0], "largest": float(np.exp(y[:n].max())), "least": float(np.exp(y[:n].min())), "least mass": {k: float(x.min()) for k, x in m.items()},
                 "pull": float(np.sqrt((v**2).sum())), "pull by degree": {k: round(float(np.sqrt(sum(x**2 for i, x in d.items() if len(i) == k))), 2) for k in sorted({len(i) for i in d})}, "terms by degree": ez.series(p, y), "y": y.tolist()}
            res.append(r)
            print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items() if k not in ("y", "least mass")}, flush=True)
            pickle.dump(res, open(out, "wb"))
        print("draw", seed, "zeros", len(z), "of", starts, f"{time.time() - t0:.0f} s", flush=True)


def degrees(labels, fields, cache, seeds, starts, out):
    """Zeros of W to degree 9; then the terms of degree 10 put in: residual without moving the point, and is the zero still there after Newton, step by step."""
    res = []
    for seed in map(int, seeds.split(",")):
        q = Problem(labels, fields, cache, 10, seed)
        p, n = q.p, q.n
        p.w = (p.k <= 9).astype(float)
        for _, y in p.solve(int(starts), 7, log=False, up=1.0, low=1e-8):
            p.w = (p.k <= 9).astype(float)
            y = p.newton(y)
            if y is None:
                continue
            p.w[:] = 1.0
            f = p.every(y)[0]
            r = np.abs(f[: p.ne] + 1j * f[p.ne : 2 * p.ne])
            p.w[p.k == 10] = 0
            z, w = mv.grow(p, y)
            o = {"seed": seed, "rho": float(np.exp(q.rho(y[:n])[0])), "residual with degree 10, point not moved: largest, median": [float(r.max()), float(np.median(r))], "weight reached": float(w), "largest factor of a vev": None if z is None else float(np.exp(np.abs(z[:n] - y[:n]).max()))}
            res.append(o)
            print(o, flush=True)
            json.dump(res, open(out, "w"), indent=0)


def coefficients(labels, fields, cache, samples):
    import m12_higher

    sys.modules["m12_ref"] = m12_higher
    import m4_exact_coefficients as mc

    with tempfile.NamedTemporaryFile("w", suffix=".json") as f:
        json.dump({"names": INDEX["vevs"]}, f)
        f.flush()
        mc.main(labels, fields, cache, f.name, 6, samples, 1300)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
