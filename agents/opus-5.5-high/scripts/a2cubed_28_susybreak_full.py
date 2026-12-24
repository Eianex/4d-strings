# ruff: noqa: E501
"""Full tree-level potential of the 67 even neutral fields of content 28 (a2cubed-28-susybreak).

V = sum |dW/dphi|^2 + (g^2/2) sum D^2, units 1/sqrt(alpha'), g = 1. W = every allowed monomial of degree <= K in
the 67 fields, hidden SU(2) invariant, |cubic coefficients| exact, the others random of modulus about 1
(a2cubed_solve.py). Least squares starts at a solution of F = D = 0 of degree K0 with the vevs of one set. It ends
at V = 0 (supersymmetry comes back, possibly with small new vevs) or at a stationary point with F not zero.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE SET K0 K DRAWS [SEED] | random K DRAWS STARTS SEED STEPS
"""

import json
import sys
import time

import a2cubed_28_susybreak_lib as L
import a2cubed_couplings as co
import a2cubed_solve as so
import a2cubed_vacua as av
import numpy as np
from scipy.optimize import least_squares


def stored(ids, name):
    """Positions of a set of a2cubed_28_sets.json among the even neutral fields."""
    d = json.loads((L.DATA / "a2cubed_28_sets.json").read_text())
    names = d["even neutral fields"]
    return sorted(names.index(i) for i in d["sets"][name]["vevs"])


class Full:
    def __init__(self, k):
        self.e = av.Parity(k, 1)
        self.e.odd = co.Odd(self.e.m.fl)
        self.b = L.Base(half=1)
        assert self.e.ids == self.b.even
        self.n, self.k = len(self.e.ids), k
        self.Q, self.xi = self.b.Q[self.e.ids], self.b.xi
        self.vac = so.Vacuum(self.e, [0], k)
        self.pairs = self.vac.pairs

    def draw(self, rng):
        out = []
        for s, z, m in zip(self.vac.space, self.vac.size, self.vac.mono, strict=True):
            c = s.T @ (s @ so.zs.coefficient(rng, s.shape[1]))
            if m[0].sum() == 3:
                k = np.abs(c) > 1e-12
                c[k] *= z[k] / np.abs(c[k])
            out.append(c)
        x, c = np.vstack(self.vac.mono), np.concatenate(out)
        ok = np.abs(c) > 1e-12
        self.x, self.c = x[ok], c[ok]
        t, p = np.nonzero(self.x)
        ex = self.x[t].copy()
        self.mult = self.c[t] * ex[np.arange(len(t)), p]
        ex[np.arange(len(t)), p] -= 1
        self.p, self.ex, self.deg = p, self.pad(ex), self.x[t].sum(1)
        r, q = np.nonzero(ex)
        ex2 = ex[r].copy()
        ex2[np.arange(len(r)), q] -= 1
        self.r, self.q, self.ex2, self.mult2 = r, q, self.pad(ex2), self.mult[r] * ex[r, q]
        return self.x, self.c

    @staticmethod
    def mono(v, idx):
        return np.append(v, 1)[idx].prod(1)

    def pad(self, ex):
        """Exponents -> lists of factors, filled up with the constant 1."""
        out = np.full((len(ex), max(int(ex.sum(1).max()), 1)), self.n)
        r, c = np.nonzero(ex)
        rep = ex[r, c].astype(int)
        r, c = np.repeat(r, rep), np.repeat(c, rep)
        first = np.r_[0, np.flatnonzero(np.diff(r)) + 1]
        k = np.arange(len(r)) - np.repeat(first, np.diff(np.r_[first, len(r)]))
        out[r, k] = c
        return out

    def f(self, v, k):
        out, w = np.zeros(self.n, complex), np.zeros((self.n, self.n), complex)
        ok = self.deg <= k
        np.add.at(out, self.p[ok], self.mult[ok] * self.mono(v, self.ex[ok]))
        ok = ok[self.r]
        np.add.at(w, (self.p[self.r[ok]], self.q[ok]), self.mult2[ok] * self.mono(v, self.ex2[ok]))
        return out, w

    def residual(self, z, k):
        n = self.n
        v = z[:n] + 1j * z[n:]
        f, w = self.f(v, k)
        s = np.sqrt(0.5)
        d = (np.abs(v) ** 2) @ self.Q - self.xi
        o, do = 0j, np.zeros(2 * n, complex)
        for i, j in self.pairs:
            o += np.conj(v[j]) * v[i]
            do[i] += np.conj(v[j])
            do[n + i] += 1j * np.conj(v[j])
            do[j] += v[i]
            do[n + j] -= 1j * v[i]
        r = np.r_[f.real, f.imag, s * d, o.real, o.imag]
        dd = 2 * s * self.Q.T
        return r, np.block([[w.real, -w.imag], [w.imag, w.real], [dd * v.real, dd * v.imag], [do.real], [do.imag]])

    def solve(self, v, k, only=None, nfev=600):
        n, z0 = self.n, np.r_[v.real, v.imag]
        idx = np.arange(2 * n) if only is None else np.r_[only, np.array(only) + n]

        def put(z):
            y = z0 * 0
            y[idx] = z
            return y

        r = least_squares(lambda z: self.residual(put(z), k)[0], z0[idx], method="trf", x_scale=0.1, max_nfev=nfev,
                          jac=lambda z: self.residual(put(z), k)[1][:, idx], xtol=1e-15, ftol=1e-15, gtol=1e-15)
        z = put(r.x)
        return z[:n] + 1j * z[n:], 2 * r.cost, r.nfev, float(np.abs(r.grad).max())


def spectrum(m, v, km=7):
    """Charged pairs with all the vevs v: singular values in units of the string scale (random coefficients), weight
    of H_u(121) in the light H_u, rank of the broken charges."""
    g, mo, out = m.e.m.sets(), L.ao.Monomials(m.e.m, 4, m.e.ids), {}
    rng = np.random.default_rng(0)
    on = np.abs(v) > 1e-9
    out["rank of broken charges"] = int(np.linalg.matrix_rank(m.Q[on], 1e-6))
    for t, (r, c) in so.blocks(m.e).items():
        u, s, _ = np.linalg.svd(so.matrix(m.e, mo, r, c, v, rng, km))
        out[t] = [float(f"{x:.1e}") for x in s]
        if t == "H H":
            k = [g["Hu-"][i] for i in m.e.hu].index(121)
            out["weight of H_u(121)"] = float(abs(u[k, -1]) ** 2)
    return out


def scatter(k=8, draws=2, starts=10, seed=5, steps=400):
    """Starts at random vevs of the 67 fields: does V stop at a positive value?"""
    m, rng, rows = Full(int(k)), np.random.default_rng(int(seed)), []
    for a in range(int(draws)):
        m.draw(rng)
        for _ in range(int(starts)):
            x = np.sqrt(rng.random(m.n) * 0.05) * (rng.random(m.n) < rng.uniform(0.2, 0.9)) + 1e-4
            v, cost, nf, gr = m.solve(x * np.exp(2j * np.pi * rng.random(m.n)), int(k), None, int(steps))
            rows.append({"draw": a, "V": cost, "evaluations": nf, "gradient": gr, "vevs above 1e-3": int((np.abs(v) > 1e-3).sum()),
                         "rank": int(np.linalg.matrix_rank(m.Q[np.abs(v) > 1e-5], 1e-6))})
            print(rows[-1], flush=True)
    return rows


def main(name, k0=6, k=7, draws=3, seed=1):
    t0, k0, k, rng = time.time(), int(k0), int(k), np.random.default_rng(int(seed))
    m = Full(k)
    on = stored(m.e.ids, name) if name[0] != "[" else json.loads(name)
    small, rows = so.Vacuum(m.e, on, k0), []
    print("A", on, len(on), "terms", len(np.vstack(m.vac.mono)), round(time.time() - t0), "s", flush=True)
    for _ in range(int(draws)):
        x, c = m.draw(rng)
        ok = (x.sum(1) <= k0) & (x[:, small.off].sum(1) <= 1)
        v0, size, _, _ = small.solve(rng, 10, drawn=(x[ok], c[ok]))
        f0 = m.f(v0, k)[0]
        a = np.abs(v0[on])
        print("\nstart: residual", f"{size:.1e}", "|v|", a.min().round(3), a.max().round(3), "| F of degree <=", k,
              {int(i): float(f"{abs(f0[i]):.1e}") for i in np.flatnonzero(np.abs(f0) > 1e-9)}, flush=True)
        rec = {"|v| at the start": [float(a.min()), float(a.max())], "largest F at the start": float(np.abs(f0).max()),
               "V at the start": float((np.abs(f0) ** 2).sum())}
        rows.append(rec)
        v1, cost, nf, gr = m.solve(v0, k, on, 200)
        rec["V, vevs of the set only"] = cost
        a = np.abs(v1[on])
        print("  vevs of A only: V", f"{cost:.2e}", nf, f"grad {gr:.0e}", "least |v|", np.sort(a)[:5].round(4).tolist(),
              round(time.time() - t0), "s", flush=True)
        r = rng.normal(size=m.n) + 1j * rng.normal(size=m.n)
        v2, cost, nf, gr = m.solve(v0 + 1e-6 * r, k, None, 3000)
        a = np.abs(v2)
        print("  all fields: V", f"{cost:.2e}", nf, f"grad {gr:.0e}", "least |v| of A", {on[i]: float(f"{a[on][i]:.0e}") for i in np.argsort(a[on])[:4]},
              "others", {i: float(f"{a[i]:.0e}") for i in small.off if a[i] > 1e-6}, round(time.time() - t0), "s", flush=True)
        rec |= {"V, all fields": cost, "gradient": gr, "vevs of the set below 1e-5": [on[i] for i in np.flatnonzero(a[on] < 1e-5)],
                "largest new vev": float(a[small.off].max())}
        if cost < 1e-24:
            rec["spectrum"] = spectrum(m, v2)
            print("  ", rec["spectrum"], round(time.time() - t0), "s", flush=True)
    p = L.DATA / "a2cubed_28_susybreak.json"
    old = json.loads(p.read_text()) if p.exists() else {}
    old[f"{name}, F = 0 to degree {k0}, V to degree {k}, seed {seed}"] = rows
    p.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")


if __name__ == "__main__":
    scatter(*sys.argv[2:]) if sys.argv[1] == "random" else main(*sys.argv[1:])
