# ruff: noqa: E501, E741
"""Vacua of T3 at small vevs that no higher term can remove, for sets S with N >= 0 (task t3-point-a).

S = neutral fields fixed by an exact symmetry with W charged, so W = 0 on S to every order.  Conditions: F_x = 0 for the sources x (W - x in the lattice of S).
1. Invariant polynomials of the whole hidden group up to degree 5 (all), products of up to four of them allowed by the exact rules up to degree 9, and, for the
   conditions that these do not fix, further invariants of degree 6 and 7 (orbits of monomials, null space of the root generators).
2. One number of modulus 1 per term (golden-ratio phases, nothing searched).  Levenberg-Marquardt on all D, all F and |z|^2 = v^2 |S|, vevs may go to zero but every field of
   S is kept as a variable: a field at zero still gives mass to a condition.
3. exact = the rank of dF on S equals (sources - gauge identities) at v = 0.3, 0.15 and 0.08, with the smallest singular value of the rows scaled to one steady under the scaling: the leading
   equations are solved and transverse, so any higher term only moves the solution a little (implicit function theorem), at small vevs.
4. Stab: complex stabiliser at the point, its centre, and which matter feels it.
Run: python FILE TABLE SETS.json OUT.json SECONDS [FIRST] [SECONDS PER SET] [KERNEL LABEL]      SETS: list of {"S": [...]}
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from t2_vacuum import Model
from t2_vacuum_point import algebra
from t2_vacuum_solve import terms
from t3_vacuum_invariants import GOLD, Terms
from t3_vacuum_solve import System
from t3_vacuum_split import content_of

WEIGHT = {"e": 1, "f": 1, "L": 2, "D": 1, "u": 3, "t": 3, "d": 3}


def null(a, tol=1e-8):
    if a.shape[0] > a.shape[1]:
        a = np.linalg.qr(a, mode="r")
    _, s, vt = np.linalg.svd(a, full_matrices=True)
    return vt[int((s > tol * max(s[0], 1)).sum()) :].conj()


def rank(a, tol):
    if not a.size:
        return 0
    s = np.linalg.svd(a, compute_uv=False)
    return int((s > tol * max(s[0], 1e-300)).sum())


class Stab:
    """Complex stabiliser of a point on all 466 fields: dimension, U(1)s, which kinds feel them and which feel the rest."""

    def __init__(self, m):
        self.m = m
        _, mat, neg = algebra(m, list(range(len(m.v))))
        car = m.q @ np.linalg.cholesky(m.gi)
        _, s, vv = np.linalg.svd(car, full_matrices=False)
        self.g = np.array([np.diag(car @ v) for v in vv[: int((s > 1e-8).sum())]] + [e for e in [*mat.values(), *neg.values()] if e.any()])
        self.e = np.array([[float(x) for x in l] for l in m.lab])

    def __call__(self, S, z):
        p = np.zeros(len(self.m.v), complex)
        p[S] = z / np.abs(z).max()
        gen = np.tensordot(null((self.g @ p).T, 1e-7), self.g, 1)
        x = np.arange(len(gen))
        one, two = (np.tensordot(f(1.3 * x + 1), gen, 1) for f in (np.cos, np.sin))
        com = [g @ one - one @ g for g in gen]
        cen = np.tensordot(null(np.array([np.r_[a.ravel(), (g @ two - two @ g).ravel()] for a, g in zip(com, gen, strict=True)]).T, 1e-6), gen, 1)
        fu, fg = {}, {}
        for l, ii in self.m.by.items():
            if min(l[:3]) < 0:
                continue
            e, ix, name = self.e[ii], np.ix_(ii, ii), " ".join(map(str, l))
            b = np.array([g[ix].ravel() for g in cen] + [np.diag(e[:, j]).ravel() for j in range(4)])
            n = int(np.linalg.matrix_rank(b, tol=1e-6) - np.linalg.matrix_rank(e, tol=1e-6))
            if n:
                fu[name] = n
            n = int(np.linalg.matrix_rank(np.array([g[ix].ravel() for g in com]), tol=1e-6))
            if n:
                fg[name] = n
        return {"left": len(gen) - 4, "U(1)": len(cen) - 4, "U(1) felt by": fu, "the rest felt by": fg}


class Base:
    """Invariants of the hidden group and the algebra on the neutral fields."""

    def __init__(self, m):
        self.m, self.t, self.ne = m, Terms(m), list(m.ne)
        self.n0, self.pos = len(self.t.I), self.t.pos
        _, mat, neg = algebra(m, self.ne)
        _, _, vv = np.linalg.svd(m.q[self.ne] @ np.linalg.cholesky(m.gi), full_matrices=False)
        k = np.linalg.matrix_rank(m.q[self.ne], tol=1e-8)
        roots = [e for e in [*mat.values(), *neg.values()] if e.any()]
        self.gen = np.array([np.diag(m.q[self.ne] @ np.linalg.cholesky(m.gi) @ v) for v in vv[:k]] + roots)
        self.act, self.back, self.lev, self.w0, self.orb = [], [], [{(0,) * 10}], np.array(m.W[22:]), {}
        for e in roots:
            a = {self.ne[i]: [(self.ne[int(j)], float(e[i, j])) for j in np.flatnonzero(e[i])] for i in range(len(e)) if e[i].any()}
            b = defaultdict(list)
            for i, l in a.items():
                for j, _ in l:
                    b[j].append(i)
            self.act.append(a)
            self.back.append(b)

    def level(self, k):
        while len(self.lev) <= k:
            self.lev.append({tuple(a + b for a, b in zip(x, r[22:], strict=True)) for x in self.lev[-1] for r in self.m.R})
        return self.lev[k]

    @staticmethod
    def image(u, a):
        r = defaultdict(float)
        for i, c in Counter(u).items():
            for j, x in a.get(i, ()):
                v = list(u)
                v[v.index(i)] = j
                r[tuple(sorted(v))] += c * x
        return r

    def primitive(self, u0, cap):
        """Every invariant in the orbit of the monomial u0: [(monomials, coefficients)], or None if the orbit is larger than cap."""
        if u0 in self.orb:
            return []
        seen, st = {u0}, [u0]
        while st:
            u = st.pop()
            for a, b in zip(self.act, self.back, strict=True):
                for v in self.image(u, a):
                    for j in set(v):
                        for i in b.get(j, ()):
                            w = list(v)
                            w[w.index(j)] = i
                            w = tuple(sorted(w))
                            if w not in seen:
                                if len(seen) >= cap:
                                    self.orb[u0] = 1
                                    return None
                                seen.add(w)
                                st.append(w)
        b = sorted(seen)
        self.orb.update(dict.fromkeys(b, 1))
        p, r, c, y, nr = {v: i for i, v in enumerate(b)}, [], [], [], 0
        for a in self.act:
            rows = {}
            for v, i in p.items():
                for w, z in self.image(v, a).items():
                    if w not in rows:
                        rows[w], nr = nr, nr + 1
                    r.append(rows[w])
                    c.append(i)
                    y.append(z)
        if not nr:
            return [(b, np.ones(1))]
        a = csr_matrix((y, (r, c)), shape=(nr, len(b)))
        ev, vec = np.linalg.eigh((a.T @ a).toarray())
        return [(b, v) for v in vec[:, ev < 1e-9].T]


class Equations:
    """F_x(S) and its derivative on all fields of S, one fixed number per product of invariants."""

    def __init__(self, base, S, xs, deg=9, kmax=4, cap=30000):
        self.b, self.S, t = base, sorted(S), base.t
        self.p = np.array([base.pos[i] for i in self.S])
        self.on = np.zeros(len(base.ne), bool)
        self.on[self.p] = True
        self.xs = [base.pos[x] for x in xs]
        row, loc = {x: a for a, x in enumerate(self.xs)}, {int(x): a for a, x in enumerate(self.p)}
        self.T = []
        for _, d, u, c in t.I:
            k = (~self.on[u]).sum(1)
            uo = u[k == 1]
            x = np.array([row.get(int(r[~self.on[r]][0]), -1) for r in uo], int)
            rest = np.array([[loc[int(i)] for i in r[self.on[r]]] for r in uo], int).reshape(len(uo), d - 1)
            self.T.append((np.array([[loc[int(i)] for i in r] for r in u[k == 0]], int).reshape(-1, d), c[k == 0], x[x >= 0], rest[x >= 0], c[k == 1][x >= 0]))
        full, lin = [a for a, x in enumerate(self.T) if len(x[1])], [a for a, x in enumerate(self.T) if len(x[2])]
        tail, dg, seen = np.array([i[0] for i in t.I]), [i[1] for i in t.I], set()
        for b in lin:
            for k in range(kmax):
                for r in itertools.combinations_with_replacement(full, k):
                    d = dg[b] + sum(dg[i] for i in r)
                    if 3 <= d <= deg and len(seen) < cap and tuple((base.w0 - tail[b] - tail[list(r)].sum(0)).tolist()) in base.level(d - 3):
                        seen.add(tuple(sorted((b, *r))))

        def key(c):
            return sum(dg[i] for i in c), len(c), [t.I[i][2][0].tolist() for i in c]

        self.list = []
        for n, c in enumerate(sorted(seen, key=key), 1):
            for a in range(len(c)):
                r = c[:a] + c[a + 1 :]
                if len(self.T[c[a]][2]) and all(len(self.T[b][1]) for b in r):
                    self.list.append((c[a], list(r), np.exp(2j * np.pi * (n * GOLD % 1))))
        self.gen = System(base.m, self.S, [], []).gen

    def F(self, z):
        nz, nx, ni = len(z), len(self.xs), len(self.T)
        v, g, dg, der = np.zeros((nx, ni), complex), np.zeros(ni, complex), np.zeros((ni, nz), complex), {}
        for a, (inn, ci, x, rest, co) in enumerate(self.T):
            if len(ci):
                f = z[inn]
                g[a] = (ci * np.prod(f, 1)).sum()
                for b in range(inn.shape[1]):
                    np.add.at(dg[a], inn[:, b], ci * np.prod(np.delete(f, b, 1), 1))
            if len(x):
                f = z[rest]
                np.add.at(v[:, a], x, co * np.prod(f, 1))
                h = np.zeros((nx, nz), complex)
                for b in range(rest.shape[1]):
                    np.add.at(h, (x, rest[:, b]), co * np.prod(np.delete(f, b, 1), 1))
                der[a] = h
        s, ds = np.zeros(ni, complex), np.zeros((ni, nz), complex)
        for a, r, k in self.list:
            s[a] += k * np.prod(g[r])
            for j, b in enumerate(r):
                ds[a] += k * np.prod(g[r[:j] + r[j + 1 :]]) * dg[b]
        j = v @ ds
        for a, h in der.items():
            j = j + s[a] * h
        return v @ s, j

    def gauge(self, z):
        """(gauge directions that move S only into the sources, as rows on the sources; number of broken generators)."""
        y = np.zeros(len(self.b.ne), complex)
        y[self.p] = z / np.abs(z).max()
        v = self.b.gen @ y
        other = ~self.on
        other[self.xs] = False
        return v[np.abs(v[:, other]).max(1, initial=0) < 1e-10][:, self.xs], rank(v, 1e-7)

    def solve(self, z, norm, scale, it=150, tol=1e-14):
        n, mu = len(z), 1e-3

        def res(z):
            f, j = self.F(z)
            f, j, gz = f * scale, j * scale, self.gen @ z
            return np.r_[(z.conj() @ gz.T).real, f.real, f.imag, (np.vdot(z, z).real - norm) * 0.3], np.r_[np.c_[2 * gz.real, 2 * gz.imag], np.c_[j.real, -j.imag], np.c_[j.imag, j.real], 0.6 * np.r_[z.real, z.imag][None]]

        r, j = res(z)
        for _ in range(it):
            if np.abs(r).max() < tol:
                break
            a, g = j.T @ j, j.T @ r
            for _ in range(25):
                d = -np.linalg.solve(a + mu * np.eye(2 * n), g)
                y = z + d[:n] + 1j * d[n:]
                r2, j2 = res(y)
                if np.linalg.norm(r2) < np.linalg.norm(r):
                    break
                mu *= 5
            else:
                break
            z, r, j, mu = y, r2, j2, max(mu / 6, 1e-18)
        return z, float(np.abs(r).max())

    def state(self, z):
        f, j = self.F(z)
        g, br = self.gauge(z)
        ids = rank(g, 1e-7) if len(g) else 0
        size = np.linalg.norm(j, axis=1)
        s = np.linalg.svd(j / np.maximum(size, 1e-200)[:, None], compute_uv=False)
        need = len(self.xs) - ids
        return {"need": need, "rank": int((s > 1e-6).sum()), "smallest": float(s[need - 1]) if 0 < need <= len(s) else None, "unseen": int((size < 1e-30).sum()), "F": float(np.abs(f).max(initial=0)),
                "D": float(np.abs((z.conj() @ (self.gen @ z).T).real).max()), "broken": br, "zero": int((np.abs(z) < 1e-3 * np.abs(z).max()).sum()), "largest": float(np.abs(z).max())}, j, g


def exact(base, S, seconds=40, starts=3, cap=2500, say=False):
    """The best point found: {"exact": bool, ...}."""
    m, t0, S = base.m, time.process_time(), sorted(S)
    w, xs = m.generates_w(S)
    assert not w
    del base.t.I[base.n0 :]
    base.orb = {}
    a, best, bag = np.arange(len(S)), None, {}
    while True:
        e = Equations(base, S, xs)
        res = []
        for k in range(starts):
            z = (0.5 + 0.3 * np.cos(1.7 * a * (k + 1) + k)) * np.exp(2j * np.pi * (a * a * GOLD * (k + 1) % 1))
            z, r = e.solve(z * (0.0225 * len(S) / np.vdot(z, z).real) ** 0.5, 0.0225 * len(S), 40)
            if r > 1e-11:
                continue
            q, j, g = e.state(z)
            res.append((q["need"] - q["rank"], k, z, q, j, g))
            if q["need"] == q["rank"]:
                hist = [q["smallest"]]
                for v in (0.3, 0.08):
                    y, r = e.solve(z * v / 0.15, v * v * len(S), 1 / v**2)
                    q2 = e.state(y)[0]
                    if r > 1e-11 or q2["need"] != q2["rank"]:
                        break
                    hist.append(q2["smallest"])
                if len(hist) == 3 and (not q["need"] or max(hist) < 10 * min(hist)):
                    return {"exact": True, "z": z, "S": S, "state": q, "smallest at v = 0.15, 0.3, 0.08": hist, "extra": [([[base.ne[i] for i in u] for u in x[2].tolist()], x[3].tolist()) for x in base.t.I[base.n0 :]], "invariants": len(base.t.I), "terms": len(e.list), "sources": len(xs)}
            if time.process_time() - t0 > seconds:
                break
        if res:
            res.sort(key=lambda x: x[:2])
            if best is None or res[0][0] < best["missing"]:
                best = {"exact": False, "missing": int(res[0][0]), "state": res[0][3], "z": res[0][2], "S": S, "sources": len(xs)}
        if say:
            print("   ", len(base.t.I), "invariants", len(e.list), "terms, missing conditions", [x[0] for x in res], round(time.process_time() - t0), "s", flush=True)
        if not res or time.process_time() - t0 > seconds:
            return best or {"exact": False, "missing": None, "S": S, "sources": len(xs)}
        _, _, z, _, j, g = res[0]
        size = np.linalg.norm(j, axis=1)
        jn = np.c_[j / np.maximum(size, 1e-200)[:, None] * (size > 1e-30)[:, None], g.T if len(g) else j[:, :0]]
        u, s, _ = np.linalg.svd(jn)
        wt = (np.abs(u[:, int((s > 1e-6).sum()) :]) ** 2).sum(1)
        new = 0
        for b in np.argsort(-wt)[:8]:
            x = xs[b]
            if wt[b] < 1e-6 or time.process_time() - t0 > seconds:
                break
            if x not in bag:
                bag[x] = [tuple(sorted((*u, x))) for d in (6, 7) for u in terms(m, S, [x], d - 1).get(x, []) if len(u) == d - 1]
                np.random.default_rng(x).shuffle(bag[x])
                bag[x] = [tuple(int(i) for i in u) for u in bag[x]]
            got = tries = 0
            while bag[x] and got < 4 and tries < 6 and time.process_time() - t0 < seconds:
                tries += 1
                for mono, c in base.primitive(bag[x].pop(), cap) or []:
                    base.t.add(mono, c)
                    got += 1
            new += got
        if not new:
            return best


if __name__ == "__main__":
    mo = Model(sys.argv[1])
    ba, st, t0 = Base(mo), Stab(mo), time.time()
    sets = json.loads(Path(sys.argv[2]).read_text())
    per, out, n = float(sys.argv[6]) if len(sys.argv) > 6 else 40, [], 0
    for n, s in enumerate(sets):
        if n < (int(sys.argv[5]) if len(sys.argv) > 5 else 0):
            continue
        if time.time() - t0 > float(sys.argv[4]):
            print("stopped by time at set", n, "of", len(sets))
            break
        r = exact(ba, s["S"], per)
        c = {k: v for k, v in content_of(mo, s["S"]).items() if v}
        w = sum(WEIGHT[k] * v for k, v in c.items())
        line = [n, w, c, "fields", len(s["S"]), "sources", r["sources"]]
        if r["exact"]:
            g, a = st(r["S"], r["z"]), np.abs(r["z"])
            on = [i for i, x in zip(r["S"], a, strict=True) if x > 1e-7 * a.max()]
            c = {k: v for k, v in content_of(mo, on).items() if v}
            w2, felt = sum(WEIGHT[k] * v for k, v in c.items()), sum(k != "0 0 0 0" for k in g["U(1) felt by"])
            print("EXACT", *line, "| at the point", w2, c, "on", len(on), "W", mo.generates_w(on)[0], "need", r["state"]["need"], f"F {r['state']['F']:.0e} D {r['state']['D']:.0e}", "left", g["left"], "U(1)", g["U(1)"], "kinds feeling them", felt,
                  "rest felt by", len(g["the rest felt by"]), "steady", [f"{x:.1e}" if x else x for x in r["smallest at v = 0.15, 0.3, 0.08"]], round(time.time() - t0), "s", flush=True)
            out.append({"set": n, "weight": w2, "content": c, "content of the set": line[2], "on": on, "state": r["state"], "group": g, "extra": r["extra"], "point": {str(i): [repr(float(x.real)), repr(float(x.imag))] for i, x in zip(r["S"], r["z"], strict=True)}})
            Path(sys.argv[3]).write_text(json.dumps(out))
        else:
            print("open ", *line, "missing", r["missing"], round(time.time() - t0), "s", flush=True)
