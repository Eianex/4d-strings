# ruff: noqa: E501
r"""F = 0 and D = 0 together on the Z4^R support of M6 (E16B8B00F3E2) found by relations2_z4r.py (task relations-2).

Unknowns: the vevs of the set (all invariant under the Z4^R).  Equations: every F of phase 2 with a term of at most K vevs, the 11 Cartan D terms with the Fayet-Iliopoulos term (units 1/sqrt(alpha'),
as in a2cubed_28_z4r_vacuum.py).  F of the fields of the other phases and W vanish by the symmetry at every order; the D terms of the four hidden roots vanish because each root has odd phase (R7443).
Coefficients: exact at degree 3 and 4, zero where the picture rule says so, drawn above (0.5 to 2.5 times g^(n-3), any phase, one per monomial: no two of them are tied by the hidden groups, R7443).
Then: refinement to 60 digits, rank of the equations at the point, size of the first neglected terms of the equations that start above K, masses of all pairs and the three Yukawa matrices from the
lowest monomial of each entry.
Run: python FILE PHASES.pkl GAMMAS.pkl INDEX SET.pkl NUMBER COUPLINGS.json ZEROS.json K DRAWS STARTS OUT.json
"""

import json
import pickle
import sys
import time

import e16b_couplings_count as ec
import mpmath as mp
import numpy as np
import plane_exchange_flat as pf
import plane_exchange_vacuum as pv
import z4r_e16b_count as zc
from relations2_z4r import lowest
from scipy.optimize import least_squares
from z4r_e16b_gamma import load

G = 1.12
MS = 5e17


class Point:
    def __init__(self, phases, gam, index, sets, number, coup, zeros, K):
        d, fl, act = load(phases)
        self.d, self.st = d, pf.Study(act, pv.Labels(act))
        g = [x for x in pickle.load(open(gam, "rb"))["gammas"] if x["class"] == "clean"][index]
        r = pickle.load(open(sets, "rb"))["good"][number]
        self.S, self.X, self.y = r["on"], g["X"], g["y"]
        self.T = zc.Terms(d, fl)
        self.T.c3 = None
        if coup != "-":
            ec.Exact.c3, ec.Exact.lam = ec.couplings(coup)
            ec.Exact.zeros = frozenset((x, tuple(sorted(m))) for z in json.load(open(zeros))["gammas"] for x, m in z["zeros"])
            self.T = ec.Exact(d, fl)
        eq = self.T.equations(self.S, self.X, K)
        n = len(self.S)
        self.eq = {x: [(np.bincount(m, minlength=n), self.exact(x, m)) for k in sorted(v) for m in v[k]] for x, v in eq.items() if v}
        a = np.linalg.cholesky(np.array(d["gram"], float))
        q = np.array(d["q"], float) / 432 @ a
        u = np.linalg.svd(q[self.S], full_matrices=False)
        k = int((u[1] > 1e-8 * u[1][0]).sum())
        self.Q, self.xi = q[self.S] @ u[2][:k].T, -q.sum(0) @ u[2][:k].T / 48 / np.pi**2
        assert abs(np.linalg.norm(self.xi) * 48 * np.pi**2 - np.linalg.norm(q.sum(0))) < 1e-8
        self.E = np.vstack([e for v in self.eq.values() for e, _ in v])
        self.at = np.repeat(np.arange(len(self.eq)), [len(v) for v in self.eq.values()])
        self.known = [z for v in self.eq.values() for _, z in v]
        print("vevs", n, "charges broken", k, "equations", len(self.eq), "monomials", len(self.E), "exact", sum(z is not None for z in self.known), flush=True)

    def exact(self, x, m):
        if self.T.c3 is None:
            return None
        t = tuple(sorted([x, *(self.S[p] for p in m)]))
        return self.T.c3[t] if len(t) == 3 else G * self.T.lam[t] if len(t) == 4 else None

    def draw(self, rng):
        deg = self.E.sum(1) + 1
        c = rng.uniform(0.5, 2.5, len(self.E)) * np.exp(2j * np.pi * rng.random(len(self.E))) * G ** (deg - 3.0)
        self.c = np.array([z if z is not None else w for z, w in zip(self.known, c, strict=True)], complex)

    def parts(self, z):
        """Residual and Jacobian in log variables: v = exp(a + i b)."""
        n = len(self.S)
        m = self.c * np.exp(self.E @ (z[:n] + 1j * z[n:]))
        f = np.zeros(len(self.eq), complex)
        np.add.at(f, self.at, m)
        jf = np.zeros((len(self.eq), n), complex)
        np.add.at(jf, self.at, m[:, None] * self.E)
        w = np.exp(2 * z[:n])
        D = w @ self.Q - self.xi
        return f, jf, D, 2 * (w[:, None] * self.Q).T

    def sizes(self, z):
        """Sum of the absolute values of the terms of each equation, and its derivative: the zero is asked relative to it, so a point that only makes every term small does not pass."""
        n = len(self.S)
        m = np.abs(self.c) * np.exp(self.E @ z[:n])
        w = np.bincount(self.at, m, len(self.eq))
        j = np.zeros((len(self.eq), n))
        np.add.at(j, self.at, m[:, None] * self.E)
        return w, j

    def solve(self, rng, tries):
        n, out = len(self.S), []
        from scipy.optimize import linprog

        s = np.abs(self.xi).max()
        for _ in range(tries):
            lp = linprog(rng.exponential(size=n), A_eq=self.Q.T / s, b_eq=self.xi / s, bounds=[(s * 0.02, None)] * n, method="highs")
            z0 = np.r_[0.5 * np.log(np.maximum(lp.x, 1e-8)) if lp.status == 0 else rng.normal(-1.5, 0.5, n), 2 * np.pi * rng.random(n)]

            def fun(z):
                f, _, D, _ = self.parts(z)
                f = f / self.sizes(z)[0]
                return np.r_[f.real, f.imag, D / s]

            def jac(z):
                f, jf, _, jd = self.parts(z)
                w, jw = self.sizes(z)
                a = np.hstack([jf / w[:, None] - (f / w**2)[:, None] * jw, 1j * jf / w[:, None]])
                return np.vstack([a.real, a.imag, np.hstack([jd, np.zeros_like(jd)]) / s])

            r = least_squares(fun, z0, jac, bounds=(np.r_[np.full(n, -45), np.full(n, -200)], np.r_[np.full(n, 0.5), np.full(n, 200)]), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=600)
            out.append((2 * r.cost, r.x))
        return sorted(out, key=lambda t: t[0])

    def refine(self, z, digits=60):
        """Newton with minimal steps in high precision; (V, z, smallest over largest singular value of the equations)."""
        mp.mp.dps = digits
        n = len(self.S)
        z = [mp.mpf(float(t)) for t in z]
        c = [mp.mpc(complex(t)) for t in self.c]
        Q = [[mp.mpf(float(t)) for t in r] for r in self.Q]
        xi = [mp.mpf(float(t)) for t in self.xi]
        V = None
        for _ in range(12):
            f = [mp.mpc(0)] * len(self.eq)
            v = [mp.exp(mp.mpc(z[i], z[n + i])) for i in range(n)]
            for e, a, k in zip(self.E, self.at, c, strict=True):
                t = k
                for i in np.flatnonzero(e):
                    t *= v[i] ** int(e[i])
                f[a] += t
            D = [mp.fsum(mp.exp(2 * z[i]) * Q[i][k] for i in range(n)) - xi[k] for k in range(len(xi))]
            res = [t.real for t in f] + [t.imag for t in f] + D
            V = mp.fsum(t * t for t in res)
            if V < mp.mpf(10) ** (-2 * digits + 20):
                break
            fz = np.array([float(t) for t in z])
            _, jf, _, jd = self.parts(fz)
            a = np.hstack([jf, 1j * jf])
            J = np.vstack([a.real, a.imag, np.hstack([jd, np.zeros_like(jd)])])
            m = max(abs(t) for t in res)
            step = np.linalg.pinv(J, rcond=1e-13) @ np.array([float(t / m) for t in res])
            z = [t - m * mp.mpf(float(h)) for t, h in zip(z, step, strict=True)]
        fz = np.array([float(t) for t in z])
        _, jf, _, jd = self.parts(fz)
        a = np.hstack([jf, 1j * jf])
        J = np.vstack([a.real, a.imag, np.hstack([jd, np.zeros_like(jd)])])
        J = J / np.linalg.norm(J, axis=1, keepdims=True)
        s = np.linalg.svd(J, compute_uv=False)
        return V, fz, float(s[-1] / s[0]), J.shape

    def tables(self, top=60):
        """Lowest monomial of every entry of the mass and Yukawa matrices, and of the equations above K."""
        M, memo, full = zc.Mass(self.st, self.y), {}, self.st.full

        def low(e):
            k = tuple((np.array(pf.W) - sum(full.lab[z] for z in e)).tolist()), sum(self.st.fl.f[z].n[0] % 2 for z in e)
            if k not in memo:
                r = lowest(self.st, self.T.tensor, list(e), self.S, top)
                memo[k] = None if r is None or r[0] == "undecided" else (r[0], np.array([r[1].get(i, 0) for i in self.S]))
            return memo[k]

        self.mats = [(n, [[low(e) for e in r] for r in ent], w) for n, ent, w in M.blocks] + [(n, [[low(e) for e in r] for r in ent], 3) for n, hs in M.yuk.items() for ent in hs]
        self.rest = {x: low([x]) for x in self.X if x not in self.eq}
        print("lowest degree of the equations above K", {x: v and v[0] for x, v in self.rest.items()}, flush=True)

    def look(self, z, rng):
        n = len(self.S)
        a = z[:n]
        out = {}
        for name, m, want in self.mats:
            c = np.array([[0 if e is None else rng.uniform(0.5, 2) * np.exp(2j * np.pi * rng.random()) * np.exp(e[1] @ a) for e in r] for r in m], complex)
            if name.startswith("(") and len(m) == len(m[0]):
                pass
            s = np.linalg.svd(c, compute_uv=False)[:want]
            out.setdefault(name, []).append([float(t) for t in s])
        f = {int(x): float(np.exp(v[1] @ a)) for x, v in self.rest.items() if v}
        return out, f


def main(phases, gam, index, sets, number, coup, zeros, K, draws, starts, out):
    t0 = time.time()
    p = Point(phases, gam, int(index), sets, int(number), coup, zeros, int(K))
    p.tables()
    res = {"set": [int(i) for i in p.S], "equations": [int(x) for x in p.eq], "K": int(K), "points": []}
    for seed in range(int(draws)):
        rng = np.random.default_rng(seed)
        p.draw(rng)
        got = p.solve(rng, int(starts))
        print("draw", seed, "best V", [f"{v:.1e}" for v, _ in got[:6]], f"{time.time() - t0:.0f} s", flush=True)
        seen = 0
        for v0, z in got:
            if v0 > 1e-20 or seen >= 3:
                break
            V, z, cond, shape = p.refine(z)
            if V > mp.mpf(10) ** -50:
                print("   not refined", mp.nstr(V, 3))
                continue
            seen += 1
            v = np.exp(z[: len(p.S)])
            m, f = p.look(z, rng)
            rec = {"draw": seed, "V": mp.nstr(V, 3), "vevs |v|": [round(float(x), 5) for x in v], "least singular value of the equations": cond, "shape": shape, "masses and Yukawas (string units)": m, "first neglected term of the other equations": f}
            res["points"].append(rec)
            fmax = max(f.values())
            print("  V", rec["V"], "largest and least vev", v.max().round(3), f"{v.min():.1e}", "cond", f"{cond:.1e}", shape, "| largest neglected F", f"{fmax:.1e}", "| least mass of each kind in GeV", {k: f"{min(s[0]) * MS:.0e}" for k, s in m.items() if k.startswith("(")},
                  "| Yukawas", {k: [f"{t:.0e}" for t in s[0]] for k, s in m.items() if not k.startswith("(")}, flush=True)
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
