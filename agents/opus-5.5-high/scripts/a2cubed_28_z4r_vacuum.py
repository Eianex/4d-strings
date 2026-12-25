# ruff: noqa: E501
r"""F = D = 0 of content 28 inside a Z4^R set (task a2cubed-28-z4r).

Unknowns: the neutral fields of phase 0, in the basis diagonal under the half turn. Equations: dW/dX of every neutral field
(those of phase 0, 1/4, 3/4 vanish identically), 11 Cartan D terms with Fayet-Iliopoulos, and the hidden SU(2) root generators.
W = g [C3 + g l4 + g^2 m5 + ...], g = 1.12, units 1/sqrt(alpha'): cubic, quartic and quintic coefficients with their signs from
higher-couplings @ 9ca977b1 (quintics with four twist fields: random), degree 6 and more random, 0.5 to 2.5 times g^(n - 3).
All coefficients are projected on the invariants of the hidden SU(2) (root generators with their phases) and of the half turn.
Run: python FILE F28.pkl SYM.json TERMS.pkl HC LAB.pkl K DRAWS STARTS OUT.json [SEED]
"""

import json
import pickle
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import a2cubed_28_challenge_rules as cr
import higher_couplings_run as hr
import numpy as np
from a2cubed_28_z4r_symmetry import coefficients, setup
from a2cubed_28_z4r_terms import Find, Terms
from scipy.optimize import least_squares

GST = 1.12


class Model:
    def __init__(self, f28, sym, terms, hc, k, lab):
        self.k = k
        d = pickle.load(open(f28, "rb"))
        amp = setup(f28)
        g = next(iter(json.load(open(sym)).values()))
        self.img, self.ph, w = g["image"], [float(Fr(x)) for x in g["phase"]], float(Fr(g["W"]))
        self.w = w
        t = pickle.load(open(terms, "rb"))
        self.n0, self.z, self.E = t["n0"], t["phase"], t["E"]
        T = Terms(lab, hc)
        self.sp = sp = T.sp
        ward = hr.Ward(amp, d["vec"])
        neu = set(cr.neutral(sp))
        # hidden root generators: act on neutral fields only between neutral ones and change the charge
        self.hid = []
        for r in ward.gen:
            if any(j in neu and i in neu for j, i in r) and not any(i in neu and j not in neu for j, i in r):
                if any((sp.q[i] != sp.q[j]).any() for j, i in r) and all(sp.lab[i].tolist() == sp.lab[j].tolist() for j, i in r):
                    self.hid.append({(j, i): z for (j, i), z in r.items()})
        print("generators", len(ward.gen), "hidden root generators", len(self.hid))
        self.raw = sorted(neu)
        self.pos = {i: a for a, i in enumerate(self.raw)}
        # columns: phase-0 eigenvectors of g0; the vevs
        lab_ = pickle.load(open(lab, "rb"))
        eta = [float(x) for x in lab_["eta"]]
        self.B = self.vectors(self.n0, eta)
        s = sorted({i for i in self.n0} | {self.img[i] for i in self.n0})
        F = Find(T, s, (k + 1) // 2)
        real = T.real
        T.real = lambda y: self.allowed(T, y)
        mono = defaultdict(set)
        for x in self.raw:
            for q in range(2, k):
                for m in F.terms((x,), q):
                    mono[q + 1].add(tuple(sorted((x, *m))))
        T.real = real
        self.mono = {n: sorted(v) for n, v in sorted(mono.items())}
        print("monomials by degree", {n: len(v) for n, v in self.mono.items()})
        self.co = coefficients(hc)
        self.space = {n: self.invariants(v) for n, v in self.mono.items()}
        print("independent classes", {n: len(v) for n, v in self.space.items()})
        a = np.linalg.cholesky(np.array(d["gram"], float))
        q = sp.q / 432 @ a
        u = np.linalg.svd(q[self.raw], full_matrices=False)
        r = int((u[1] > 1e-8 * u[1][0]).sum())
        self.Q = q[self.raw] @ u[2][:r].T
        self.xi = -q.sum(0) @ u[2][:r].T / 48 / np.pi**2
        assert abs(np.linalg.norm(self.xi) * 48 * np.pi**2 - np.linalg.norm(q.sum(0))) < 1e-8
        self.gen = []
        for r in self.hid:
            m = np.zeros((len(self.raw),) * 2, complex)
            for (j, i), z in r.items():
                if i in self.pos:
                    m[self.pos[j], self.pos[i]] = z
            self.gen.append(m)

    def allowed(self, T, y):
        y = tuple(sorted(y))
        return y in T.c3 if len(y) == 3 else (y in T.known and y not in T.zero) if len(y) == 4 else T.sp.allowed(y)

    def vectors(self, ids, eta):
        out = np.zeros((len(self.raw), len(ids)), complex)
        for c, i in enumerate(ids):
            j = self.img[i]
            if i == j:
                out[self.pos[i], c] = 1
            else:                                             # g phi_i = e(ph_i) phi_j; state vector a_i phi_i + a_j phi_j
                out[self.pos[i], c] = 2**-0.5
                out[self.pos[j], c] = 2**-0.5 * np.exp(2j * np.pi * (self.ph[i] - eta[i]))
        return out

    def invariants(self, rows):
        """Classes of monomials linked by the hidden generators or the half turn; basis of invariant coefficient vectors."""
        idx = {m: a for a, m in enumerate(rows)}
        eqs = defaultdict(lambda: defaultdict(complex))
        for m, a in idx.items():
            t = tuple(sorted(self.img[i] for i in m))
            if t != m:
                e = np.exp(2j * np.pi * (sum(self.ph[i] for i in m) - self.w))
                if t not in idx:                               # the image does not exist: coefficient 0
                    eqs["g", m][a] += 1
                else:
                    eqs["g", m][a] += 1
                    eqs["g", m][idx[t]] -= e
        up = []
        for r in self.hid:
            u = defaultdict(list)
            for (j, i), z in r.items():
                u[j].append((i, z))
            up.append(u)
        for m, a in idx.items():
            for g, u in enumerate(up):
                for j in set(m):
                    for i, z in u[j]:
                        t = list(m)
                        t.remove(j)
                        t = tuple(sorted((*t, i)))
                        eqs[g, t][a] += z * t.count(i)
        par = list(range(len(rows)))

        def root(a):
            while par[a] != a:
                a = par[a]
            return a

        for e in eqs.values():
            k = list(e)
            for b in k[1:]:
                par[root(b)] = root(k[0])
        cls = defaultdict(list)
        for a in range(len(rows)):
            cls[root(a)].append(a)
        by = defaultdict(list)
        for e in eqs.values():
            by[root(next(iter(e)))].append(e)
        out = []
        for c, mem in cls.items():
            at = {a: k for k, a in enumerate(mem)}
            if by[c]:
                m = np.zeros((len(by[c]), len(mem)), complex)
                for k, e in enumerate(by[c]):
                    for a, z in e.items():
                        m[k, at[a]] += z
                _, s, vh = np.linalg.svd(m)
                v = vh[int((s > 1e-9).sum()):].conj()
            else:
                v = np.eye(len(mem))
            if len(v):
                out.append((mem, v))
        return out

    def draw(self, rng, zeros=0.0):
        """Coefficients d^n W (derivatives); returns monomial table."""
        ids, val = [], []
        used = Counter()
        stored = {3: self.co["cubic"], 4: self.co["quartic"], 5: self.co["quintic, 0 twist fields"] | self.co["quintic, 2 twist fields"]}
        for n, rows in self.mono.items():
            for mem, v in self.space[n]:
                have = {k: stored[n][rows[a]][0] for k, a in enumerate(mem) if n in stored and rows[a] in stored[n]}
                if len(have) == len(mem) or (have and len(v) == 1):
                    if len(have) == len(mem):
                        c = np.array([have[k] for k in range(len(mem))], complex)
                        if n < 5 or all(rows[a] in self.co["quintic, 0 twist fields"] for a in mem):
                            assert np.abs(v.T @ (v.conj() @ c) - c).max() < 1e-5 * max(1, np.abs(c).max()), (n, "stored coefficients are not invariant")
                    else:
                        k = max(have, key=lambda k: abs(v[0, k]))
                        c = v[0] * have[k] / v[0, k]
                    used[n, "exact or stored"] += 1
                else:
                    c = v.T @ (rng.normal(size=len(v)) + 1j * rng.normal(size=len(v)))
                    c = c / np.abs(c).max() * rng.uniform(0.5, 2.5) * (rng.random() >= zeros)
                    used[n, "random"] += 1
                for a, x in zip(mem, c, strict=True):
                    if abs(x) > 1e-9:
                        ids.append([self.pos[i] for i in rows[a]])
                        val.append(x * GST ** (n - 3) / np.prod([float(np.prod(range(1, z + 1))) for z in Counter(rows[a]).values()]))
        self.used = used
        N = len(self.raw)
        x = np.zeros((len(ids), N), np.int64)
        for t, m in enumerate(ids):
            for i in m:
                x[t, i] += 1
        self.x, self.c = x, np.array(val)
        # derivative tables
        t, p = np.nonzero(x)
        ex = x[t].copy()
        mult = self.c[t] * ex[np.arange(len(t)), p]
        ex[np.arange(len(t)), p] -= 1
        self.p, self.m1, self.ex1 = p, mult, self.pad(ex)
        r, q = np.nonzero(ex)
        e2 = ex[r].copy()
        e2[np.arange(len(r)), q] -= 1
        self.r, self.q2, self.m2, self.ex2 = r, q, mult[r] * ex[r, q], self.pad(e2)
        self.deg = x[t].sum(1)

    def pad(self, ex):
        n = ex.shape[1]
        out = np.full((len(ex), max(int(ex.sum(1).max()), 1)), n)
        for k, row in enumerate(ex):
            f = np.repeat(np.arange(n), row)
            out[k, : len(f)] = f
        return out

    def F(self, v, k=99):
        N = len(v)
        w = np.append(v, 1)
        ok = self.deg <= k
        f = np.zeros(N, complex)
        np.add.at(f, self.p[ok], (self.m1 * w[self.ex1].prod(1))[ok])
        h = np.zeros((N, N), complex)
        ok2 = ok[self.r]
        np.add.at(h, (self.p[self.r[ok2]], self.q2[ok2]), (self.m2 * w[self.ex2].prod(1))[ok2])
        return f, h

    def residual(self, y, k=99):
        n = self.B.shape[1]
        a = y[:n] + 1j * y[n:]
        v = self.B @ a
        f, h = self.F(v, k)
        jf = h @ self.B
        dv = np.hstack([self.B, 1j * self.B])
        s = 0.5**0.5
        D = (np.abs(v) ** 2) @ self.Q - self.xi
        jd = 2 * self.Q.T @ (v.conj()[:, None] * dv).real
        out, jac = [f.real, f.imag, s * D], [np.hstack([jf.real, -jf.imag]), np.hstack([jf.imag, jf.real]), s * jd]
        for m in self.gen:
            o = v.conj() @ m @ v
            jo = dv.conj().T @ (m @ v) + (v.conj() @ m) @ dv
            out += [[s * o.real], [s * o.imag]]
            jac += [s * jo.real[None], s * jo.imag[None]]
        return np.concatenate(out), np.vstack(jac)

    def solve(self, y, k=99, nfev=2000):
        r = least_squares(lambda z: self.residual(z, k)[0], y, jac=lambda z: self.residual(z, k)[1], method="trf", x_scale=0.1,
                          max_nfev=nfev, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        y = r.x
        for _ in range(4):                                    # Gauss-Newton polish
            f, j = self.residual(y, k)
            z = y - np.linalg.lstsq(j, f, rcond=1e-10)[0]
            if (self.residual(z, k)[0] ** 2).sum() < (f**2).sum():
                y = z
        return y, float((self.residual(y, k)[0] ** 2).sum())


def report(M, y, k=99):
    n = M.B.shape[1]
    a = np.abs(y[:n] + 1j * y[n:])
    v = np.abs(M.B @ (y[:n] + 1j * y[n:]))
    on = v > 1e-6
    rk = int(np.linalg.matrix_rank(M.Q[on], 1e-6))
    s = np.linalg.svd(M.residual(y, k)[1], compute_uv=False)
    return {"on": int((a > 1e-6).sum()), "max": round(float(a.max()), 4), "rank": rk, "moduli": int(2 * n - (s > 1e-7 * s[0]).sum()),
            "off": [M.n0[i] for i in np.flatnonzero(a <= 1e-6)], "small": sorted(np.round(a[a > 1e-6], 5).tolist())[:4]}


def main(f28, sym, terms, hc, lab, k, draws, starts, out, seed=1):
    t0, k = time.time(), int(k)
    M = Model(f28, sym, terms, hc, k, lab)
    print("fields", len(M.raw), "vevs", len(M.n0), "D generators", M.Q.shape[1], "+", 2 * len(M.gen), round(time.time() - t0), "s", flush=True)
    rng = np.random.default_rng(int(seed))
    rows = []
    for d in range(int(draws)):
        M.draw(rng)
        if not d:
            print(dict(M.used))
        n = len(M.n0)
        for s in range(int(starts)):
            a = np.sqrt(rng.random(n) * 0.06) * np.exp(2j * np.pi * rng.random(n)) * (rng.random(n) < rng.uniform(0.4, 1))
            y, V = M.solve(np.r_[a.real, a.imag], nfev=400)
            r = {"draw": d, "V": V, **report(M, y), "y": y.tolist()}
            rows.append(r)
            print(d, s, f"V {V:.1e}", {q: r[q] for q in ("on", "max", "rank", "moduli", "small", "off")}, round(time.time() - t0), "s", flush=True)
    json.dump({"k": k, "seed": int(seed), "n0": M.n0, "rows": rows}, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
