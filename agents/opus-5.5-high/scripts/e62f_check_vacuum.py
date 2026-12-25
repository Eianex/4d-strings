# ruff: noqa: E501, E741, B007
r"""F = D = 0 with W in hidden-invariant combinations (task e62f-check). Own code.

Variables v_i = exp(a_i + i b_i) for the fields that are on. Equations: dW/dv_i for every field of the class (also the ones that are off), each
divided by the sum of the moduli of its terms; D of the 22 Cartan directions, sum |v|^2 q = -XI Tr q with XI = 1/(48 pi^2) in units 1/alpha'; and
D of every hidden root and of the two roots with hypercharge. Levenberg-Marquardt in double, then residuals in multiple precision.
"""

import numpy as np
from mpmath import mp, mpc, mpf

XI = 1 / (48 * np.pi**2)
SET = "0.0 0.1 2.0 4.0 7.2 8.0 9.1 13.0 16.0 26.0 31.0 40.0 41.0 44.0 45.0 46.0 49.0 52.2 53.0 56.0 56.2 56.5 58.0 59.0 61.0 70.0 73.2 74.0 75.0 98.2 98.4 102.0 109.0 109.3 109.5 111.0 113.0".split()


class Potential:
    """W up to a degree on the fields `cl`, with one draw of the free coefficients."""

    def __init__(self, m, cl, top, seed, terms="/tmp/e62f-check/w{}.npy", weight=None):
        self.m, self.cl = m, [int(i) for i in cl]
        pos = -np.ones(m.n, dtype=int)
        pos[self.cl] = np.arange(len(cl))
        self.mono, self.coef, self.deg = [], [], []
        rng = np.random.default_rng(seed)
        self.zero = 0
        self.rng, self.cache = rng, {}
        m.load_sign()
        for n in range(3, top + 1):
            t = np.load(terms.format(n)) if isinstance(terms, str) else terms[n]
            t = np.array([x for x in t if (pos[x] >= 0).all()], dtype=int).reshape(-1, n)
            c = m.symmetric(t, rng, self.cache.setdefault(n, {}))
            self.zero += int((np.abs(c) < 1e-12).sum())
            k = np.abs(c) > 1e-12
            for x, y in zip(t[k], c[k], strict=True):
                e = np.zeros(len(cl), dtype=int)
                np.add.at(e, pos[x], 1)
                self.mono.append(e)
                self.coef.append(y * (1 if weight is None else weight.get(n, 1)))
                self.deg.append(n)
        self.E = np.array(self.mono)  # exponents
        self.c = np.array(self.coef)
        self.deg = np.array(self.deg)
        self.setup_d()

    def setup_d(self):
        m, cl = self.m, self.cl
        self.q = m.q[cl].astype(float) / 432
        self.tr = m.q.sum(0).astype(float) / 432
        u, s, _ = np.linalg.svd(self.q.T, full_matrices=False)
        self.rank = int((s > 1e-9).sum())
        self.b = u[:, : self.rank]
        assert np.abs(self.tr - self.b @ (self.b.T @ self.tr)).max() < 1e-9 * np.abs(self.tr).max(), "Fayet-Iliopoulos outside the span"
        # matrices of the positive roots (complex D: real and imaginary part)
        self.T = []
        at = {}
        for i, f in enumerate(cl):
            at[int(m.mult[f]), tuple(m.idx[k][f][1] for k in ("c3", "w3", "h3", "s2"))] = i
        for k, dim in (("w3", 3), ("h3", 3), ("s2", 2)):
            j = ("c3", "w3", "h3", "s2").index(k)
            for a in range(dim):
                for b in range(a + 1, dim):
                    mat = np.zeros((len(cl), len(cl)))
                    for i, f in enumerate(cl):
                        kind, ix = m.idx[k][f]
                        if kind == 0:
                            continue
                        # fundamental: E_ab |b> = |a>; antifundamental: E_ab |a> = -|b>
                        fr, to, sg = (b, a, 1) if kind == 1 else (a, b, -1)
                        if ix != fr:
                            continue
                        lab = [m.idx[x][f][1] for x in ("c3", "w3", "h3", "s2")]
                        lab[j] = to
                        t = at.get((int(m.mult[f]), tuple(lab)))
                        if t is not None:
                            mat[t, i] = sg
                    self.T.append(((k, a, b), mat))

    # ---------------------------------------------------------------- double
    def f(self, v, on):
        """dW/dv_i and sum |terms| for all fields, with v zero off `on`."""
        n = len(self.cl)
        off = ~on
        eo = self.E[:, off].sum(1)
        g, s = np.zeros(n, complex), np.zeros(n)
        jac, js = np.zeros((n, n), complex), np.zeros((n, n))
        lv = np.zeros(n, complex)
        lv[on] = np.log(v[on])
        if not hasattr(self, "Ef"):
            self.Ef = self.E.astype(float)
        k0 = np.flatnonzero(eo == 0)
        e = self.Ef if len(k0) == len(self.E) and on.all() else self.Ef[k0]
        eo_ = e[:, on]
        x = eo_ @ np.stack([lv[on].real, lv[on].imag], 1)
        val = self.c[k0] * np.exp(x[:, 0] + 1j * x[:, 1])
        t = val[:, None] * eo_ / v[on]
        g[on] = t.sum(0)
        s[on] = np.abs(t).sum(0)
        # derivatives with respect to log v of (dW/dv_i)
        jac[np.ix_(on, on)] = (t.real.T @ eo_ + 1j * (t.imag.T @ eo_)) - np.diag(t.sum(0))
        at = np.abs(t)
        js[np.ix_(on, on)] = at.T @ eo_ - np.diag(at.sum(0))
        if on.all():
            return g, s, jac, js
        k1 = np.flatnonzero(eo == 1)
        i1 = np.argmax(self.E[k1][:, off] > 0, 1)
        io = np.flatnonzero(off)[i1] if len(k1) else np.zeros(0, int)
        val = self.c[k1] * np.exp(self.E[k1][:, on] @ lv[on])
        np.add.at(g, io, val)
        np.add.at(s, io, np.abs(val))
        jj = np.zeros((n, int(on.sum())), complex)
        np.add.at(jj, io, val[:, None] * self.E[k1][:, on])
        jac[:, on] += jj
        jj = np.zeros((n, int(on.sum())))
        np.add.at(jj, io, np.abs(val)[:, None] * self.E[k1][:, on])
        js[:, on] += jj
        return g, s, jac, js

    def eqs(self, y, on, d_terms=True):
        k = int(on.sum())
        v = np.zeros(len(self.cl), complex)
        v[on] = np.exp(y[:k] + 1j * y[k:])
        g, s, jac, js = self.f(v, on)
        use = s > 0
        r = g[use] / s[use]
        j = jac[use][:, on] / s[use][:, None]
        rows = [r.real, r.imag]
        # d/da and d/db of log v = a + i b
        ja = j - r[:, None] * js[use][:, on] / s[use][:, None]
        J = [np.hstack([ja.real, -j.imag]), np.hstack([ja.imag, j.real])]
        if not d_terms:
            return np.concatenate(rows), np.vstack(J)
        a2 = np.abs(v[on]) ** 2
        qb = self.q[on] @ self.b
        d = a2 @ qb + XI * (self.tr @ self.b)
        n = a2 @ np.abs(qb) + XI * np.abs(self.tr @ self.b)
        rows.append(d / n)
        J.append(np.hstack([(2 * a2[:, None] * (qb - np.abs(qb) * (d / n))).T / n[:, None], np.zeros((self.rank, k))]))
        for _, t in self.T:
            t = t[np.ix_(on, on)]
            if not t.any():
                continue
            w = v[on]
            z = np.abs(w)
            n = z @ np.abs(t) @ z
            x = (w.conj() @ t @ w) / n
            l, r2 = w.conj() * (t @ w) / n, (w.conj() @ t) * w / n
            nz = z * (np.abs(t) @ z) + (z @ np.abs(t)) * z
            da, db = l + r2 - x * nz / n, 1j * (r2 - l)
            rows.append(np.array([x.real, x.imag]))
            J.append(np.vstack([np.hstack([da.real, db.real]), np.hstack([da.imag, db.imag])]))
        return np.concatenate(rows), np.vstack(J)

    def start(self, on, rng, big=2.0):
        """Random point with Cartan D = 0: vertices of the solution polytope plus rays of the cone sum x q = 0, x = |v|^2 / XI."""
        from scipy.optimize import linprog

        a = (self.q[on] @ self.b).T
        b = -(self.tr @ self.b)
        k = int(on.sum())
        x = np.zeros(k)
        low = [(v, None) for v in 10 ** rng.uniform(-6, -1, k)]
        for _ in range(3):
            r = linprog(rng.exponential(size=k), A_eq=a, b_eq=b, bounds=low)
            assert r.status == 0
            x += r.x / 3
        for _ in range(rng.integers(1, 6)):
            r = linprog(rng.normal(size=k), A_eq=np.vstack([a, np.ones(k)]), b_eq=np.append(0 * b, 1.0), bounds=(0, None))
            if r.status == 0:
                x += 10 ** rng.uniform(0, big) * r.x
        return np.concatenate([np.log(XI * x) / 2, rng.uniform(0, 2 * np.pi, k)])

    def moment(self, on, a, steps=200):
        """Complexified torus: the unique rescaling a -> a + q.t with Cartan D = 0 (convex: sum |v|^2 e^(2 q.t) + 2 XI Tr q.t)."""
        qb, t0 = self.q[on] @ self.b, self.tr @ self.b
        t = np.zeros(self.rank)

        def fun(t):
            w = np.exp(2 * (a + qb @ t))
            return w.sum() + 2 * XI * t0 @ t, w

        f, w = fun(t)
        for _ in range(steps):
            g = 2 * (w @ qb + XI * t0)
            if np.abs(g).max() < 1e-15:
                break
            st = -np.linalg.solve(4 * (qb.T * w) @ qb + 1e-300 * np.eye(self.rank), g)
            st *= min(1, 2.0 / max(np.abs(qb @ st).max(), 1e-12))
            for _ in range(40):
                fn, wn = fun(t + st)
                if fn <= f:
                    break
                st /= 2
            t, f, w = t + st, fn, wn
        return a + qb @ t

    def prepare(self, on):
        """Terms of every equation as rows (equation, log|c|, exponents over `on`)."""
        ev = self.E[:, ~on].sum(1)
        rows = []
        for t in np.flatnonzero(ev <= 1):
            e = self.E[t]
            if ev[t]:
                rows.append((int(np.flatnonzero(~on & (e > 0))[0]), np.log(abs(self.c[t])), e[on]))
            else:
                for i in np.flatnonzero(e):
                    d = e.copy()
                    d[i] -= 1
                    rows.append((int(i), np.log(abs(self.c[t]) * e[i]), d[on]))
        idx = np.flatnonzero(on)
        for z, (_, t) in enumerate(self.T):
            t = t[np.ix_(on, on)]
            for i, j in zip(*np.nonzero(t), strict=True):
                e = np.zeros(len(idx))
                e[i] += 1
                e[j] += 1
                rows.append((1000 + z, 0.0, e))
        return np.array([r[0] for r in rows]), np.array([r[1] for r in rows]), np.array([r[2] for r in rows]).astype(float)

    def polygon(self, on, a, steps=150, margin=0.7, cap=None, soft=1.0):
        """Moduli first: in every equation the largest term must not exceed the sum of the others (times e^-margin), with Cartan D = 0."""
        i, c, e = self.prepare(on)
        eq = np.unique(i)
        qb = self.q[on] @ self.b
        t0 = self.tr @ self.b

        def full(a):
            l = c + e @ a
            r, J = [], []
            for k in eq:
                z = np.flatnonzero(i == k)
                o = z[np.argmax(l[z])]
                w = z[z != o]
                if not len(w):
                    r.append(5.0)
                    J.append(np.zeros(len(a)))
                    continue
                m = l[w].max()
                p = np.exp(l[w] - m)
                h = l[o] - m - np.log(p.sum()) + (margin if len(w) > 1 else 0)
                r.append(max(h, 0))
                J.append((e[o] - p @ e[w] / p.sum()) if h > 0 else np.zeros(len(a)))
            a2 = np.exp(2 * a)
            d, n = a2 @ qb + XI * t0, a2 @ np.abs(qb) + XI * np.abs(t0)
            r += list(3 * d / n)
            J += list(3 * (2 * a2[:, None] * (qb - np.abs(qb) * (d / n))).T / n[:, None])
            if cap is not None:
                r += list(soft * np.maximum(a - cap, 0))
                J += list(np.diag(soft * (a > cap)))
            return np.array(r), np.array(J)

        lam = 1e-2
        r, J = full(a)
        k = r @ r
        for _ in range(steps):
            A, g = J.T @ J, J.T @ r
            for _ in range(10):
                st = np.linalg.solve(A + lam * (np.diag(np.diag(A)) + 1e-4 * np.eye(len(A))), -g)
                st *= min(1, 1.0 / max(np.abs(st).max(), 1e-12))
                rn, Jn = full(a + st)
                if rn @ rn < k:
                    break
                lam *= 4
            else:
                break
            a, r, J = a + st, rn, Jn
            k = r @ r
            lam = max(lam / 5, 1e-12)
            if k < 1e-16:
                break
        return a, k

    def solve(self, on, y, steps=400, tol=1e-13, soft=0.0, cap=None, d_terms=True):
        """Levenberg-Marquardt; `cap`: penalty for log|v| above it."""
        k = int(on.sum())
        lam = 1e-2

        def full(y):
            r, J = self.eqs(y, on, d_terms)
            if cap is not None:
                e = np.maximum(y[:k] - cap, 0) * soft
                r = np.concatenate([r, e])
                J = np.vstack([J, np.hstack([np.diag(soft * (y[:k] > cap)), np.zeros((k, k))])])
            return r, J

        r, J = full(y)
        c = r @ r
        for _ in range(steps):
            A = J.T @ J
            g = J.T @ r
            for _ in range(12):
                st = np.linalg.solve(A + lam * (np.diag(np.diag(A)) + 1e-9 * np.eye(len(A))), -g)
                st *= min(1, 1.5 / max(np.abs(st).max(), 1e-12))
                rn, Jn = full(y + st)
                if rn @ rn < c:
                    break
                lam *= 4
            else:
                return y, c
            y, r, J = y + st, rn, Jn
            old, c = c, r @ r
            lam = max(lam / 5, 1e-14)
            if c < tol**2 or (old - c) < 1e-9 * old:
                break
        return y, c

    def shrink(self, on, y, steps=300, p=12.0, tol=1e-20, linear=None):
        """Walk along the solutions (null space of the Jacobian) to lower the largest |v|; every step is corrected back to F = D = 0.
        `linear`: a combination of the log|v| added to the function that is lowered."""
        k = int(on.sum())
        h = 0.2
        lin = np.zeros(k) if linear is None else linear

        def size(y):
            t = y[:k]
            return np.log(np.exp(p * (t - t.max())).sum()) / p + t.max() + lin @ t

        f = size(y)
        for _ in range(steps):
            _, J = self.eqs(y, on)
            _, s, vt = np.linalg.svd(J, full_matrices=True)
            r = int((s > 1e-7 * s[0]).sum())
            n = vt[r:]
            w = np.exp(p * (y[:k] - y[:k].max()))
            g = np.concatenate([w / w.sum() + lin, np.zeros(k)])
            d = n.T @ (n @ g)
            if np.abs(d).max() < 1e-6:
                break
            d /= np.abs(d).max()
            while h > 1e-4:
                z, c = self.solve(on, y - h * d, steps=60)
                if c < tol and size(z) < f - 1e-7:
                    break
                h /= 2
            else:
                break
            y, f = z, size(z)
            h = min(h * 1.6, 0.4)
        return y

    # ---------------------------------------------------------------- multiple precision
    def fine(self, on, y, digits=90, steps=60, rcond=1e-11):
        """Newton with the double pseudo-inverse and residuals in multiple precision. Returns v (mp), V, relative residuals."""
        mp.dps = digits
        k = int(on.sum())
        idx = np.flatnonzero(on)
        a = [mpf(float(x)) for x in y[:k]]
        b = [mpf(float(x)) for x in y[k:]]
        xi = 1 / (48 * mp.pi**2)
        q = [[int(x) for x in self.m.q[self.cl[i]]] for i in idx]
        tr = [int(x) for x in self.m.q.sum(0)]
        ev = self.E[:, ~on].sum(1)
        cl = np.array(self.cl)

        def coef(t):
            if not hasattr(self, "cx"):
                self.cx = {}
            if t not in self.cx:
                z = self.m.exact([tuple(np.repeat(cl, self.E[t]).tolist())], self.cache[int(self.deg[t])])[0]
                assert abs(complex(z) - self.c[t]) < 1e-12 * max(1, abs(self.c[t])), (complex(z), self.c[t])
                self.cx[t] = z
            return self.cx[t]

        terms = []  # (derivative index, coefficient, exponents over on)
        for t in np.flatnonzero(ev <= 1):
            e = self.E[t]
            if ev[t] == 1:
                i = int(np.flatnonzero(~on & (e > 0))[0])
                terms.append((i, coef(t), [(int(j), int(e[idx[j]])) for j in range(k) if e[idx[j]]]))
            else:
                for i in idx[e[idx] > 0]:
                    d = e.copy()
                    d[i] -= 1
                    terms.append((int(i), coef(t) * int(e[i]), [(int(j), int(d[idx[j]])) for j in range(k) if d[idx[j]]]))
        best = None
        for it in range(steps):
            v = [mp.exp(mpc(x, z)) for x, z in zip(a, b, strict=True)]
            g, s = {}, {}
            for i, c, e in terms:
                p = c
                for j, n in e:
                    p *= v[j] ** n
                g[i] = g.get(i, 0) + p
                s[i] = s.get(i, 0) + abs(p)
            a2 = [abs(x) ** 2 for x in v]
            dc = [sum(a2[j] * q[j][l] for j in range(k)) / 432 + xi * tr[l] / 432 for l in range(22)]
            dr, ns = [], []
            for _, t in self.T:
                tt = t[np.ix_(on, on)]
                if tt.any():
                    dr.append(sum(mp.conj(v[i]) * int(tt[i, j]) * v[j] for i, j in zip(*np.nonzero(tt), strict=True)))
                    ns.append(sum(abs(v[i] * v[j]) for i, j in zip(*np.nonzero(tt), strict=True)))
            pot = sum(abs(x) ** 2 for x in g.values()) + sum(x * x for x in dc) + sum(abs(x) ** 2 for x in dr)
            rel = max([abs(g[i]) / s[i] for i in g] + [mpf(0)])
            if best is not None and not pot < best * mpf("0.5") and it > 3:
                break
            best = pot if best is None else min(best, pot)
            yy = np.array([float(x) for x in a] + [float(x) for x in b])
            _, J = self.eqs(yy, on)
            # right-hand side scaled as in eqs, times a common power of ten
            use = sorted(i for i in g)
            rr = [g[i] / s[i] for i in use]
            va = np.array([float(x) for x in a2])
            nn = va @ np.abs(self.q[on] @ self.b) + XI * np.abs(self.tr @ self.b)
            bb = [sum(mpf(float(self.b[l, c])) * dc[l] for l in range(22)) / mpf(float(nn[c])) for c in range(self.rank)]
            rhs = [x.real for x in rr] + [x.imag for x in rr] + bb
            for x, z in zip(dr, ns, strict=True):
                rhs += [mp.re(x) / z, mp.im(x) / z]
            sc = max(abs(x) for x in rhs)
            if sc < mpf(10) ** (-digits + 12):
                break
            st = -np.linalg.lstsq(J, np.array([float(x / sc) for x in rhs]), rcond=rcond)[0]
            for j in range(k):
                a[j] += sc * mpf(float(st[j]))
                b[j] += sc * mpf(float(st[k + j]))
        return v, pot, rel, it

    def rank_info(self, on, y):
        _, J = self.eqs(y, on)
        return np.linalg.svd(J, compute_uv=False)
