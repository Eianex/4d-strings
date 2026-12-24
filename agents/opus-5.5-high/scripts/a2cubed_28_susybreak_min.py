"""Tree-level minimum of V = sum |F|^2 on D = 0 for a set of vevs of content 28 (a2cubed-28-susybreak).

Terms: every allowed W monomial of degree <= K made of the set and at most one other even neutral field, generic
coefficients (modulus 0.5 to 1.5; the exact cubic ones do not change the exponents). log V is minimised over
|v|^2 in the polytope sum |v|^2 Q = xi and the phases. A run that ends with a vanishing vev has left the set.
Then lam from lam.Q_i = - dV/d|v_i|^2 (least squares on the set) and lam.Q_j for every other field.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE "[positions]" K DRAWS
"""

import json
import sys
import time
from collections import Counter

import a2cubed_28_susybreak_lib as L
import numpy as np
from scipy.optimize import linprog, minimize


class Potential:
    def __init__(self, b, on, kmax):
        self.b, self.on = b, list(on)
        self.a = [b.even[i] for i in on]
        self.Q, mo = b.Q[self.a], L.ao.Monomials(b.m, (kmax + 1) // 2, self.a)
        n, eq, ex, deg = len(on), [], [], {}
        for d in range(3, kmax + 1):
            for r in mo.find((), d).tolist():
                if mo.present((), r):
                    c = np.bincount(r, minlength=n)
                    for i in np.flatnonzero(c):
                        x = c.copy()
                        x[i] -= 1
                        eq.append(("on", self.a[i], c[i])), ex.append(x)
                        deg.setdefault(self.a[i], Counter())[d - 1] += 1
            for f in b.even:
                if f in self.a:
                    continue
                for r in mo.find((f,), d - 1).tolist():
                    if mo.present((f,), r):
                        eq.append(("off", f, 1)), ex.append(np.bincount(r, minlength=n))
                        deg.setdefault(f, Counter())[d - 1] += 1
        self.eq, self.ex, self.deg = eq, np.array(ex).reshape(-1, n), deg
        names = sorted({e[1] for e in eq})
        self.names, self.num = names, np.array([names.index(e[1]) for e in eq], int)

    def draw(self, rng):
        z = (0.5 + rng.random(len(self.eq))) * np.exp(2j * np.pi * rng.random(len(self.eq)))
        self.c = z * np.array([e[2] for e in self.eq])

    def value(self, x, p):
        """V, F and dV/dx, dV/dphase, at |v|^2 = x."""
        u = 0.5 * np.log(x) + 1j * p
        t = self.c * np.exp(self.ex @ u)
        f = np.zeros(len(self.names), complex)
        np.add.at(f, self.num, t)
        g = (np.conj(f)[self.num] * t) @ self.ex                    # sum conj(F) dF/du
        return float((np.abs(f) ** 2).sum()), f, g.real / x, -2 * g.imag

    def polytope(self):
        """An interior point (largest least |v|^2) and a basis of the D-flat directions."""
        n = len(self.a)
        r = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[self.Q.T, np.zeros(11)], b_eq=self.b.xi,
                    A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=(0, 20), method="highs")
        s, vt = np.linalg.svd(self.Q.T)[1:]
        return r.x[:n], vt[int((s > 1e-9).sum()):].T

    def minimise(self, rng, tries=6, floor=1e-7):
        x0, k = self.polytope()
        n, m, best = len(x0), k.shape[1], None
        for _ in range(tries):
            def fun(z):
                x = np.maximum(x0 + k @ z[:m], floor * 0.1)
                v, _, gx, gp = self.value(x, z[m:])
                return np.log(v + 1e-300), np.r_[k.T @ gx, gp] / (v + 1e-300)
            z0 = np.r_[k.T @ (rng.random(n) - 0.5) * x0.min(), 2 * np.pi * rng.random(n)]
            r = minimize(fun, z0, jac=True, method="SLSQP", options={"maxiter": 600, "ftol": 1e-11},
                         constraints=[{"type": "ineq", "fun": lambda z: (x0 + k @ z[:m] - floor) * 100,
                                       "jac": lambda z: np.c_[k, np.zeros((n, n))] * 100}])
            x = np.maximum(x0 + k @ r.x[:m], floor)
            if best is None or r.fun < best[0]:
                best = r.fun, x, r.x[m:]
        return best


def soft(p, x, ph):
    """lam in units V / |v|^2 -> lam.Q_j of all fields divided by sqrt; residual of the critical equations."""
    v, _, gx, _ = p.value(x, ph)
    lam, *_ = np.linalg.lstsq(p.Q, -gx, rcond=None)
    return v, lam, np.abs(p.Q @ lam + gx).max() / max(np.abs(gx).max(), 1e-300)


def report(b, on, kmax=8, draws=3, seed=1):
    t0, rng = time.time(), np.random.default_rng(seed)
    p = Potential(b, on, kmax)
    print("|A|", len(on), "rank", np.linalg.matrix_rank(p.Q), "F equations {field: {vevs: terms}}",
          {k: dict(c) for k, c in p.deg.items()}, round(time.time() - t0), "s", flush=True)
    out, g = [], b.m.sets()
    if not p.eq:
        return out
    print("start |v|^2", np.round(p.polytope()[0], 4).tolist())
    for _ in range(draws):
        p.draw(rng)
        lv, x, ph = p.minimise(rng)
        v, lam, res = soft(p, x, ph)
        s = b.Q @ lam
        zero = [on[i] for i in np.flatnonzero(x < 2e-6)]
        u = np.abs(s).max() or 1
        rec = {"log10 V": float(lv / np.log(10)), "vevs that vanish": zero, "|v|": np.sqrt(x).round(4).tolist(),
               "critical residual": float(res), "lam.Q/max": {k: np.round(s[g[k]] / u, 3).tolist() for k in
                                                             ("Q", "u", "d", "D", "L-", "Hu+", "e", "E")}}
        out.append(rec)
        print(rec, round(time.time() - t0), "s", flush=True)
    return out


if __name__ == "__main__":
    base = L.Base(half=1)
    a = sys.argv[1]
    a = [base.even.index(i) for i in base.flat_set(a)] if a[0] != "[" else json.loads(a)
    report(base, a, *map(int, sys.argv[2:4]))
