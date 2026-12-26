# ruff: noqa: E501
"""F = D = 0 with the whole hidden group for one set of vevs (task e62f-set), several components of one multiplet allowed.

W: one random coefficient for each hidden invariant of each allowed product of multiplets, all component monomials with their Clebsch factors. F of all neutral fields that the Z3
leaves invariant. Start: the torus of the set, homotopy in the coefficients. Then D = 0 (Cartan with the Fayet-Iliopoulos term -XI Tr q, and hidden roots) along the complexified
gauge orbit (Kempf-Ness function, convex), which keeps F = 0. Then all matrices to 8 vevs with their own random invariants. The result holds for generic coefficients only.
Controls: W is invariant under every hidden root; F of a random point is not small.
Run: python FILE LABELS.pkl TERMS.pkl CHAR DEGREE SETS.jsonl XI STARTS OUT.jsonl AMP.pkl RULE.json
"""

import itertools
import json
import sys
import time

import numpy as np
from e62f_set_rules import Half, guard, memory
from e62f_set_search import Problem
from scipy.linalg import expm


class Full:
    def __init__(self, p, xi, seed=0):
        self.p, self.c, self.n = p, p.c, p.n
        self.rng, self.r = np.random.default_rng(seed), {}
        c = self.c
        self.ex = p.ex.astype(int)
        self.co = np.array([self.coef([c.v[i] for i in np.repeat(np.arange(p.n), e)]) for e in self.ex])
        a, i = np.nonzero(self.ex)
        self.term = a
        self.d1 = self.co[a] * self.ex[a, i], self.ex[a] - np.eye(p.n, dtype=int)[i], i
        ids = sorted({c.comp[j][0] for j in c.v})
        at = {k: m for m, k in enumerate((i0, h) for i0 in ids for h in range(len(c.d["mult"][i0]["high"])))}
        simple = []
        for r in range(len(c.raising(ids[0]))):
            m = np.zeros((len(at), len(at)))
            for i0 in ids:
                for x, y in zip(*np.nonzero(c.raising(i0)[r]), strict=True):
                    m[at[i0, int(x)], at[i0, int(y)]] = c.raising(i0)[r][x, y]
            simple.append(m)
        every = list(simple)
        for x, y in itertools.combinations(simple, 2):
            if np.abs(k := x @ y - y @ x).max() > 1e-9:
                every.append(k)
        v = [at[c.comp[j]] for j in c.v]
        self.every, self.place = every, v
        self.roots = [m for e in every if (m := e[np.ix_(v, v)]).any()]
        self.t = p.b * xi
        self.gen = [np.diag(q).astype(complex) for q in p.a]
        for e in self.roots:
            self.gen += [(e + e.T).astype(complex), 1j * (e - e.T)]
        self.gen = np.array(self.gen)
        self.fi = np.r_[self.t, np.zeros(len(self.gen) - len(self.t))]

    def coef(self, f):
        c = self.c
        ids = tuple(sorted(c.comp[j][0] for j in f))
        t = c.vector(f)
        if t is None:
            return 0.0
        if ids not in self.r:
            self.r[ids] = self.rng.normal(size=len(t)) + 0.5 * np.sign(self.rng.normal(size=len(t)))
        return float(self.r[ids] @ t)

    def grad(self, x):
        co, e, i = self.d1
        with np.errstate(all="ignore"):
            w = co * np.prod(np.where(e > 0, x[None] ** e, 1), 1)
        g = np.zeros(self.n, complex)
        np.add.at(g, i, w)
        return g

    @staticmethod
    def shifted(rows, expo, co, z):
        """The equations and their derivatives in log x, each divided by its largest term."""
        f, jac = [], []
        for r in rows:
            w = co[r] * np.exp(expo[r] @ z)
            m = np.abs(w).max()
            f.append(w.sum() / m)
            jac.append(w / m @ expo[r])
        return np.array(f), np.array(jac)

    def count(self, on, rng):
        """(independent equations, how many of them the fields can solve) at a generic point of {(x, coefficients): F = 0}. Solutions exist for generic coefficients iff equal,
        on the part of the torus where the first number has its generic value."""
        _, t, need, have = self.start(on, rng, only=True)
        assert t in (-1.0, -2.0)
        return need, have if t == -2 else -1

    def start(self, on, rng, only=False):
        """F = 0 on the torus of the set: the coefficients of the hidden invariants are shifted so that a random point is a solution, then moved back."""
        co, e, i = self.d1
        k = np.flatnonzero((e[:, ~on] == 0).all(1) & (np.abs(co) > 1e-12))
        assert not on[i[k]].any(), "a term of W is on"
        zs = np.unique(i[k])
        col, vec = {}, []  # coefficient of each monomial = vector . (one number for each invariant)
        c = self.c
        for m in k:
            h = [c.v[q] for q in np.repeat(np.arange(self.n), self.ex[self.term[m]])]
            ids = tuple(sorted(c.comp[q][0] for q in h))
            vec.append((ids, c.vector(h) * self.ex[self.term[m], i[m]]))
            col.setdefault(ids, len(vec[-1][1]))
        at = dict(zip(col, np.cumsum([0, *col.values()]), strict=False))
        lin = np.zeros((len(k), sum(col.values())))
        for a, (ids, q) in enumerate(vec):
            lin[a, at[ids] : at[ids] + len(q)] = q
        goal = np.concatenate([self.r[ids] for ids in col])
        assert np.abs(lin @ goal - co[k]).max() < 1e-9 * max(1.0, np.abs(co[k]).max())
        rows, expo = [np.flatnonzero(i[k] == z) for z in zs], e[k][:, on]
        z = rng.normal(0, rng.uniform(0.2, 1), on.sum()) + 1j * rng.uniform(-np.pi, np.pi, on.sum())
        w = lin * np.exp(expo @ z)[:, None]
        big = np.array([np.abs(w[r]).max() for r in rows])
        m = np.array([w[r].sum(0) for r in rows]) / big[:, None]
        shift = -np.linalg.lstsq(m, m @ goal, rcond=1e-11)[0]
        if np.abs(m @ (goal + shift)).max() > 1e-9:
            return None, -1.0, len(zs), int(np.linalg.matrix_rank(m, tol=1e-9))
        bend = rng.normal()

        _, jac = self.shifted(rows, expo, lin @ (goal + shift), z)
        need, have = int(np.linalg.matrix_rank(m, tol=1e-9)), int(np.linalg.matrix_rank(jac, tol=1e-9))
        if only or have < need:  # the solutions do not reach generic coefficients
            return None, -2.0, need, have

        def system(z, t):
            s = 1 - t - 1j * bend * t * (1 - t)
            return self.shifted(rows, expo, lin @ (goal + s * shift), z)
        t, h, rank = 0.0, 0.02, 0
        while t < 1:
            u, y = min(1.0, t + h), z
            for _ in range(8):
                f, jac = system(y, u)
                if np.abs(f).max() < 1e-13:
                    break
                y = y - np.linalg.lstsq(jac, f, rcond=1e-11)[0]
                if not np.isfinite(y).all() or np.abs(y.real).max() > 60:
                    break
            if np.isfinite(y).all() and np.abs(f).max() < 1e-10 and np.abs(y - z).max() < 1.5:
                z, t, h = y, u, h * 1.6
                rank = int(np.linalg.matrix_rank(jac, tol=1e-8))
            else:
                h /= 2
                if h < 1e-7:
                    return None, t, len(zs), rank
        x = np.zeros(self.n, complex)
        x[on] = np.exp(z)
        self.now = rows, expo, co[k]
        return x, t, len(zs), rank

    def moment(self, x):
        return np.einsum("i,aij,j->a", x.conj(), self.gen, x).real - self.fi

    def flat(self, x, steps=3000):
        """D = 0 on the complexified orbit: steps exp(M) with M hermitian, Newton for the convex function |x|^2 / 2 - t.m."""
        keep = self.flags(x)
        for _ in range(steps):
            m = self.moment(x)
            if np.abs(m).max() < 1e-17:
                break
            y = np.einsum("aij,j->ai", self.gen, x)
            h = 2 * (y.conj() @ y.T).real
            sc = 1 / np.sqrt(np.diag(h) + 1e-300)
            d = -sc * np.linalg.lstsq(h * np.outer(sc, sc), m * sc, rcond=1e-14)[0]
            k = min(1.0, 1.5 / max(np.abs(np.einsum("a,aij->ij", d, self.gen)).max(), 1e-300))
            f0 = (np.abs(x) ** 2).sum() / 2
            while k > 1e-9:
                z = expm(k * np.einsum("a,aij->ij", d, self.gen)) @ x
                if (np.abs(z) ** 2).sum() / 2 - k * (self.fi @ d) <= f0 + 1e-15 * f0:
                    break
                k /= 2
            else:
                break
            x = np.where(keep, z, 0)
        return x

    def flags(self, x):
        """Fields that the gauge orbit of x can reach."""
        on = np.abs(x) > 0
        for _ in range(4):
            for e in self.roots:
                on = on | (np.abs(e) @ on > 0) | (np.abs(e.T) @ on > 0)
        return on


def matrices(p, full, x, half):
    c, on = p.c, np.abs(x) > 0
    out = {}
    for k, z in {**p.blocks, **p.yuk}.items():
        a = np.zeros(tuple(map(len, z)), complex)
        for i in np.ndindex(a.shape):
            f = tuple(b[j] for b, j in zip(z, i, strict=True))
            if sum(c.phase[j] for j in f) % 3:
                continue
            for n in range(9):
                r = c.terms(f, n)
                r = half.keep(half.sign(f, r[0]), r) if len(r) else r
                for y in r[on[r].all(1)] if n else r:
                    a[i] += full.coef([*f, *(c.v[j] for j in y)]) * np.prod(x[y])
        out[k] = a
    return out


def report(p, x, m):
    """Singular values of every block; the light Higgs pair; the Yukawa matrices with it."""
    sv = lambda a: [float(f"{s:.3g}") for s in np.linalg.svd(a, compute_uv=False)]  # noqa: E731
    r = {k: sv(m[k]) for k in ("L0", "Q", "d1", "d0", "e1", "HL")}
    u, _, vt = np.linalg.svd(m["HL"])
    hu, hd = u[:, 2].conj(), vt[2].conj()
    r["H_u"], r["H_d"] = np.abs(hu).round(4).tolist(), np.abs(hd).round(4).tolist()
    r["up"] = sv(np.einsum("ijk,k->ij", m["up"], hu))
    r["down"] = sv(np.einsum("ijk,k->ij", m["down"], hd))
    g = np.array([x[i] for i in p.part])  # partner fields of the eaten doublet
    y = np.einsum("ijk,k->ij", m["lep"], hd)
    y = y - np.outer(g, g.conj() @ y) / (np.abs(g) ** 2).sum()
    r["leptons with the extra e"] = sv(np.vstack([y, m["e0"]]))
    return r


def main(labels, terms, char, deg, sets, xi, starts, out, amp, rule):
    guard()
    p = Problem(labels, terms, int(char), int(deg))
    full = Full(p, float(xi))
    half = Half(p.c, amp, rule)
    rng = np.random.default_rng(4)
    x = rng.normal(size=p.n) + 1j * rng.normal(size=p.n)
    g = full.grad(x)
    print("roots", len(full.roots), "W changes under them by", max((abs(g @ (e @ x)) / np.abs(g * (e @ x)).max() for r in full.roots for e in (r, r.T)), default=0), flush=True)
    for line in open(sets, encoding="utf8"):
        r = json.loads(line)
        if r["char"] != int(char) or not r.get("set") or r["deg"] != int(deg):
            continue
        t0, best, good = time.time(), None, 0
        on = np.isin(np.arange(p.n), [p.c.of[p.pos(n)] for n in r["set"]])
        for k in range(int(starts)):
            x, t, ne, rank = full.start(on, rng)
            if x is None:
                print("start", k, "homotopy stops at", round(t, 4), "equations", ne, "rank", rank, flush=True)
                continue
            good += 1
            y = full.flat(x)
            f, d = full.grad(y), full.moment(y)
            v, top = float((np.abs(f) ** 2).sum() + (d**2).sum()), float(np.abs(y).max())
            print("start", k, "equations", ne, "rank", rank, f"max |x| {top:.3g} min of the set {np.abs(y[on]).min():.2g} max |F| {np.abs(f).max():.1e} max |D| {np.abs(d).max():.1e} V {v:.1e}", flush=True)
            if v < 1e-30 and (best is None or top < best[0]):
                best = top, v, y, ne, rank
        z = {"char": int(char), "deg": int(deg), "xi": float(xi), "starts": int(starts), "solutions of F = 0": good, "set": r["set"]}
        if best:
            top, v, y, ne, rank = best
            m = matrices(p, full, y, half)
            z |= {"V": v, "largest |x|": top, "equations": ne, "rank": rank, "x": {p.c.name[p.c.v[i]]: [y[i].real, y[i].imag] for i in np.flatnonzero(np.abs(y) > 0)}, "singular values": report(p, y, m)}
            print(json.dumps(z["singular values"]), flush=True)
        z["seconds"] = round(time.time() - t0)
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps(z) + "\n")
        print("done", f"{memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
