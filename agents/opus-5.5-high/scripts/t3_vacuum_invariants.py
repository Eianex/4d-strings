# ruff: noqa: E501, E741, E731, UP031
"""F = D = 0 at small vevs on a protected set S of T3, with couplings that respect the whole hidden group (task t3-vacuum).

1. All polynomials of degree 2 to 5 in the neutral fields invariant under the hidden group, whatever their R charge (null space of the root generators).
2. Terms of W = products of up to three of them, up to a degree, whose H and right momentum are those of W after N - 3 picture changes (exact integers).
   One number of modulus 1 per product (golden-ratio phases, no search).  W = 0 on S by the R character, so F_x with x outside S is all that is left.
3. primitive terms of degree N that are not products: one orbit of monomials under the root generators at a time, projected on the null space.
4. leading: only the terms of lowest degree of every F_x, all vevs different from zero, F relative to the size of its terms.  A solution scales to small vevs.
5. full: Newton from the scaled leading solution with all terms.  The rank of dF compared with n_F says how many conditions are still unseen.
Run: python FILE leading TABLE SETS.json OUT.json SECONDS     (SETS: list of [name, S])
     python FILE full TABLE POINTS.json NAME DEGREE [SCALE] [PRIMITIVE DEGREES ...]
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsmr
from t2_vacuum import Model
from t2_vacuum_hessian import monomials
from t2_vacuum_point import algebra
from t2_vacuum_solve import terms
from t3_vacuum_solve import System, invariants

GOLD = 0.6180339887498949


def gauge_neutral(m, top=5):
    """Monomials of total charge zero, 2 to 5 neutral fields (no condition on the R charges)."""
    ne, n = list(m.ne), len(m.ne)
    q = np.array([m.v[i][:22] for i in ne], dtype=np.int64)
    h = q @ np.random.default_rng(1).integers(1, 2**40, 22)
    pair, one = defaultdict(list), defaultdict(list)
    for a in range(n):
        one[int(h[a])].append(a)
        for b in range(a, n):
            pair[int(h[a] + h[b])].append((a, b))
    out = {p for p in pair.get(0, ())}
    out |= {tuple(sorted((*p, c))) for x, l in pair.items() for c in one.get(-x, ()) for p in l}
    if top >= 4:
        out |= {tuple(sorted(p + r)) for x, l in pair.items() if -x in pair for p in l for r in pair[-x]}
    if top >= 5:
        for a in range(n):
            for b in range(a, n):
                for c, x in enumerate((h[a] + h[b] + h[b:]).tolist(), b):
                    out |= {tuple(sorted((a, b, c, *e))) for e in pair.get(-x, ())}
    assert not any(q[list(u)].sum(0).any() for u in out)
    return sorted((tuple(ne[a] for a in u) for u in out), key=lambda u: (len(u), u))


class Terms:
    """Invariant polynomials as (H and right momentum, degree, monomials as positions in m.ne, coefficients)."""

    def __init__(self, m, top=5):
        self.m, self.pos, self.I = m, {i: a for a, i in enumerate(m.ne)}, []
        mono = gauge_neutral(m, top)
        for ks, v in invariants(m, mono):
            for r in v:
                self.add([mono[k] for k in ks], r)

    def add(self, mono, r):
        keep = np.abs(r) > 1e-9 * np.abs(r).max()
        tail = {tuple(sum(self.m.v[i][j] for i in u) for j in range(22, 32)) for u, k in zip(mono, keep, strict=True) if k}
        assert len(tail) == 1
        self.I.append((tail.pop(), len(mono[0]), np.array([[self.pos[i] for i in u] for u in mono])[keep], r[keep] / np.abs(r).max()))

    def products(self, deg):
        lev = [{(0,) * 10}]
        for _ in range(deg - 3):
            lev.append({tuple(a + b for a, b in zip(x, r[22:], strict=True)) for x in lev[-1] for r in self.m.R})
        out, w, big = [], self.m.W[22:], self.I
        for k in (1, 2, 3):
            for c in itertools.combinations_with_replacement(range(len(big)), k):
                d = sum(big[a][1] for a in c)
                if 3 <= d <= deg and tuple(x - sum(big[a][0][j] for a in c) for j, x in enumerate(w)) in lev[d - 3]:
                    out.append(c)
        return sorted(out, key=lambda c: (sum(big[a][1] for a in c), len(c), c))

    def primitives(self, S, xs, deg, cap=20000, seconds=60):
        """Adds invariants of degree deg linear in the fields xs; returns (invariants, orbits, orbits left out because larger than cap or out of time)."""
        m, t0 = self.m, time.time()
        idx = list(m.ne)
        _, mat, neg = algebra(m, idx)
        act, back = [], []
        for e in [*mat.values(), *neg.values()]:
            if e.any():
                act.append({idx[i]: [(idx[int(j)], float(e[i, j])) for j in np.flatnonzero(e[i])] for i in range(len(idx)) if e[i].any()})
                back.append(defaultdict(list))
                for i, l in act[-1].items():
                    for j, _ in l:
                        back[-1][j].append(i)

        def image(u, a):
            r = defaultdict(float)
            for i, c in Counter(u).items():
                for j, x in a.get(i, ()):
                    v = list(u)
                    v[v.index(i)] = j
                    r[tuple(sorted(v))] += c * x
            return r

        def orbit(u0):
            seen, st = {u0}, [u0]
            while st:
                u = st.pop()
                for a, b in zip(act, back, strict=True):
                    for v in image(u, a):
                        for j in set(v):
                            for i in b.get(j, ()):
                                w = list(v)
                                w[w.index(j)] = i
                                w = tuple(sorted(w))
                                if w not in seen:
                                    if len(seen) >= cap:
                                        return None
                                    seen.add(w)
                                    st.append(w)
            return sorted(seen)

        done, found, orbits, left = set(), 0, 0, 0
        for x, l in terms(m, S, xs, deg - 1).items():
            for u in l:
                k = tuple(sorted((*u, x)))
                if len(k) != deg or k in done:
                    continue
                b = orbit(k) if time.time() - t0 < seconds else None
                if b is None:
                    left += 1
                    done.add(k)
                    continue
                done |= set(b)
                orbits += 1
                p, r, c, y, nr = {v: i for i, v in enumerate(b)}, [], [], [], 0
                for a in act:
                    rows = {}
                    for v, i in p.items():
                        for w, z in image(v, a).items():
                            if w not in rows:
                                rows[w], nr = nr, nr + 1
                            r.append(rows[w])
                            c.append(i)
                            y.append(z)
                if not nr:
                    null = [np.ones(1)]
                else:
                    a = csr_matrix((y, (r, c)), shape=(nr, len(b)))
                    if len(b) <= 1500:
                        ev, vec = np.linalg.eigh((a.T @ a).toarray())
                        null = list(vec[:, ev < 1e-9].T)
                    else:
                        v = np.random.default_rng(found).normal(size=len(b))
                        for _ in range(2):
                            v = v - lsmr(a, a @ v, atol=1e-14, btol=1e-14, conlim=1e14, maxiter=3000)[0]
                        null = [v] if np.linalg.norm(v) > 1e-6 * len(b) ** 0.5 else []
                for v in null:
                    self.add(b, v)
                    found += 1
        return found, orbits, left


class Linear:
    """F_x(S), x outside S, and its derivative."""

    def __init__(self, t, S, deg):
        m, n = t.m, len(t.m.ne)
        self.S = sorted(S)
        p = np.array([t.pos[i] for i in self.S])
        on = np.zeros(n, bool)
        on[p] = True
        loc = -np.ones(n, int)
        loc[p] = np.arange(len(p))
        out = lambda u: (~on[u]).sum(1)
        self.need = sorted({int(x) for _, _, u, _ in t.I for x in u[out(u) == 1][~on[u[out(u) == 1]]]})
        row = {x: a for a, x in enumerate(self.need)}
        self.T = []
        for _, d, u, c in t.I:
            k = out(u)
            uo = u[k == 1]
            self.T.append((d, loc[u[k == 0]], c[k == 0], np.array([row[int(r[~on[r]][0])] for r in uo], int), np.array([loc[r[on[r]]] for r in uo], int).reshape(len(uo), d - 1), c[k == 1]))
        self.list, self.degree = [], 0
        for i, c in enumerate(t.products(deg), 1):
            co = np.exp(2j * np.pi * (i * GOLD % 1))
            for a in range(len(c)):
                r = c[:a] + c[a + 1 :]
                if len(self.T[c[a]][3]) and all(len(self.T[b][1]) for b in r):
                    self.list.append((c[a], r, co))
                    self.degree = max(self.degree, sum(t.I[b][1] for b in c))
            assert not all(len(self.T[b][1]) for b in c), "a term of W on S"
        self.gen = System(m, self.S, [], []).gen

    def F(self, z):
        nz, nx, d = len(z), len(self.need), []
        for k, inn, ci, x, rest, co in self.T:
            v, g, o, h = 0, np.zeros(nz, complex), np.zeros(nx, complex), np.zeros((nx, nz), complex)
            if len(inn):
                f = z[inn]
                v = (ci * np.prod(f, 1)).sum()
                for a in range(k):
                    np.add.at(g, inn[:, a], ci * np.prod(np.delete(f, a, 1), 1))
            if len(x):
                f = z[rest]
                np.add.at(o, x, co * np.prod(f, 1))
                for a in range(k - 1):
                    np.add.at(h, (x, rest[:, a]), co * np.prod(np.delete(f, a, 1), 1))
            d.append((v, g, o, h))
        val, jac, group = np.zeros(nx, complex), np.zeros((nx, nz), complex), {}
        for a, r, c in self.list:
            pv, pg = group.get(a, (0, np.zeros(nz, complex)))
            vs = [d[b][0] for b in r]
            for j, b in enumerate(r):
                pg = pg + c * np.prod(vs[:j] + vs[j + 1 :]) * d[b][1]
            group[a] = (pv + c * np.prod(vs), pg)
        for a, (pv, pg) in group.items():
            val += pv * d[a][2]
            jac += pv * d[a][3] + np.outer(d[a][2], pg)
        return val, jac

    def D(self, z):
        return np.abs((z.conj() @ (self.gen @ z).T).real).max()


def newton(z, func, gen, it=300, tol=3e-15):
    """Unknowns log|z| and phase, so no vev reaches zero; func(z) = (rows, derivative, weights)."""
    n = len(z)
    u = np.r_[np.log(np.abs(z)), np.angle(z)]

    def res(u):
        z = np.exp(u[:n] + 1j * u[n:])
        f, j, w = func(z)
        gz = gen @ z
        e = np.block([[np.diag(z.real), np.diag(-z.imag)], [np.diag(z.imag), np.diag(z.real)]])
        return np.r_[(z.conj() @ gz.T).real, f.real / w, f.imag / w], np.r_[np.c_[2 * gz.real, 2 * gz.imag], np.c_[j.real, -j.imag] / w[:, None], np.c_[j.imag, j.real] / w[:, None]] @ e

    r, j = res(u)
    for _ in range(it):
        if np.abs(r).max() < tol:
            break
        dx = np.linalg.lstsq(j, -r, rcond=1e-11)[0]
        t = min(1.0, 0.5 / np.abs(dx).max())
        while t > 1e-6:
            r2, j2 = res(u + t * dx)
            if np.linalg.norm(r2) < np.linalg.norm(r):
                break
            t /= 2
        else:
            break
        u, r, j = u + t * dx, r2, j2
    return np.exp(u[:n] + 1j * u[n:]), float(np.abs(r).max())


def rank(j, tol=1e-12):
    s = np.linalg.svd(j, compute_uv=False)
    return int((s > max(tol * s[0], 1e-15)).sum())


def leading(m, S, mono, inv, starts=4):
    """(vevs or None, report): F_x cut to its terms of lowest degree; None at once if some F_x has a single leading term."""
    s = System(m, S, mono, inv)
    for x, l in s.f.items():
        d = min(len(k) for k, _ in l)
        s.f[x] = [(k, c) for k, c in l if len(k) == d]
    if any(len(l) < 2 for l in s.f.values()):
        return None, "one leading term"

    def func(z):
        f, j = s.F(z)
        size = np.array([sum(abs(c * np.prod(z[k])) for k, c in l) for l in s.f.values()])
        return f, j, size

    best, a = np.inf, np.arange(len(S))
    for k in range(starts):
        z, e = newton(np.exp(-0.7 + 0.5 * np.cos(1.7 * a * (k + 1) + k) + 2j * np.pi * (a * a * GOLD * (k + 1) % 1)), func, s.gen, 200, 1e-13)
        best = min(best, e)
        if e < 1e-11:
            return z, s.report(z)
    return None, best


if __name__ == "__main__":
    mo = Model(sys.argv[2])
    data = json.loads(Path(sys.argv[3]).read_text())
    t0 = time.time()
    if sys.argv[1] == "leading":
        mono = monomials(mo, 5)
        inv = invariants(mo, mono)
        found, n = {}, Counter()
        for name, S in data:
            z, rep = leading(mo, sorted(S), mono, inv)
            n["solved" if z is not None else "one leading term" if isinstance(rep, str) else "not solved"] += 1
            if z is not None:
                print(name, len(S), rep, round(time.time() - t0), "s", flush=True)
                found[str(name)] = {str(i): [repr(float(x.real)), repr(float(x.imag))] for i, x in zip(sorted(S), z, strict=True)}
                Path(sys.argv[4]).write_text(json.dumps(found))
            if time.time() - t0 > float(sys.argv[5]):
                print("stopped by time")
                break
        print(dict(n))
    else:
        p = {int(i): complex(float(a), float(b)) for i, (a, b) in data[sys.argv[4]].items()}
        S = sorted(p)
        t = Terms(mo)
        print("invariants of degree 2 to 5, any R charge:", dict(Counter(x[1] for x in t.I)), round(time.time() - t0), "s", flush=True)
        for d in map(int, sys.argv[7:]):
            print("primitive terms of degree", d, "(found, orbits, orbits left out)", t.primitives(S, mo.generates_w(S)[1], d), round(time.time() - t0), "s", flush=True)
        lin = Linear(t, S, int(sys.argv[5]))
        z0 = np.array([p[i] for i in S]) * float(sys.argv[6])
        w = np.linalg.norm(lin.F(z0)[1], axis=1)
        w = np.maximum(w, 1e-3 * w.max()) if w.max() > 1e-13 else np.ones(len(w))
        z, e = newton(z0, lambda z: (*lin.F(z), w), lin.gen)
        f, j = lin.F(z)
        print("terms up to degree", lin.degree, "| max F %.0e max D %.0e" % (np.abs(f).max(), lin.D(z)), "| rank of dF", rank(j), "| vevs %.1e to %.2f" % (np.abs(z).min(), np.abs(z).max()), "| largest change of log vev %.2f" % np.abs(np.log(np.abs(z / z0))).max(), round(time.time() - t0), "s")
