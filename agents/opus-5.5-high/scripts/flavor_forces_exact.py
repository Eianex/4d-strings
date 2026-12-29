# ruff: noqa: E501, E741
r"""c 5: F = 0 and D = 0 of the fitted points refined with 50 digits (residue in mpmath, steps with the double-precision slope), written to data/flavor_forces_points.json  (task flavor-forces)

Run: python flavor_forces_exact.py NAME=FILE.npy ...
"""
import json
import sys

import mpmath as mp
import numpy as np
from asym_planes2_tensors import EPS, C
from asym_planes_scan import basis
from flavor_forces_fit import ASK, DATA, Fit, string

mp.mp.dps = 50
G = 2.05


def big(a):
    f = np.frompyfunc(lambda x: mp.mpc(complex(x)), 1, 1)
    return f(np.asarray(a))


class Exact:
    """F = 0 and D = 0 with exact numbers: coefficients 1 and 1/2, integer charges, root matrices with entries +-1, and the trace vector in twelfths times 1 / 48 pi^2."""

    def __init__(self, F):
        w, m = F.w, F.m
        self.F, self.terms = F, []
        for mons, cs, T, K in ((w.m3, w.c3, EPS, mp.mpf(1)), (w.m4, w.c4, C, mp.mpf(F.K))):
            for q, c in zip(mons, cs, strict=True):
                c2 = round(4 * float(c)) / 4
                assert abs(c2 - c) < 1e-9
                for ix in zip(*np.nonzero(T), strict=True):
                    self.terms.append(([3 * int(s) + int(a) for s, a in zip(q, ix, strict=True)], K * mp.mpf(c2) * mp.mpf(float(T[ix]))))
        allq = np.vstack([np.array([z[1] for z in m.state[a]]) for a in m.state])
        B = np.linalg.pinv(basis(allq))
        q = np.array([z[1] for z in m.state["N"]]) @ B
        A = m.N.A @ B
        self.q, self.A = np.round(q).astype(int), np.round(A * 12).astype(int)
        assert np.abs(q - self.q).max() < 1e-6 and np.abs(A * 12 - self.A).max() < 1e-6
        _, sv, _ = np.linalg.svd(self.q)
        self.rank = int((sv > 1e-9).sum())
        self.E = [np.round(E).astype(int) for E in m.g.E]
        assert max(np.abs(a - b).max() for a, b in zip(self.E, m.g.E, strict=True)) < 1e-9
        self.E = [E for E in self.E if E.any()]
        self.unit = 1 / (48 * mp.pi**2)

    def __call__(self, v):
        out = np.array([mp.mpc(0)] * self.F.nN, object)
        for p, k in self.terms:
            for i in range(len(p)):
                r = k
                for j in range(len(p)):
                    if j != i:
                        r = r * v[p[j]]
                out[p[i]] += r
        x = v.reshape(-1, 3)
        n = [sum(abs(a)**2 for a in r) for r in x]
        D = [sum(int(c) * a for c, a in zip(self.q[:, j], n, strict=True) if c) + self.A[j] * self.unit / 12 for j in range(self.q.shape[1])]
        for E in self.E:                                               # complex: <v, E v>
            z = mp.mpc(0)
            for i, j in zip(*np.nonzero(E), strict=True):
                z += int(E[i, j]) * sum(mp.conj(x[i, a]) * x[j, a] for a in range(3))
            D += [mp.re(z), mp.im(z)]
        return [*[mp.re(a) for a in out], *[mp.im(a) for a in out], *D]

    def slope(self, v):
        x = v.reshape(-1, 3)
        n, N = len(v), len(x)
        H = self.F.w.H(x)
        rows = [np.hstack([H.real, -H.imag]), np.hstack([H.imag, H.real])]
        c = np.repeat(self.q, 3, 0).T
        rows.append(np.hstack([2 * c * v.real, 2 * c * v.imag]))
        for E in self.E:
            e = np.kron(E, np.eye(3))
            a, b = e @ v, e.T @ v.conj()                                # d<v,Ev> = conj(dv).a + b.dv
            rows.append(np.vstack([np.r_[(a + b).real, (a * -1j + b * 1j).real], np.r_[(a + b).imag, (a * -1j + b * 1j).imag]]))
        assert n == 3 * N
        return np.vstack(rows)


def refine(X, v, tol=1e-27, steps=40):
    """Newton with the slope of every step (one equation has a double root on the set of vacua: the residue falls by 4 a step there)."""
    n = len(v)
    on = np.abs(v) > 1e-11                                             # fields that are zero in the point are zero exactly and stay
    v = big(v * on)
    for _ in range(steps):
        f = X(v)
        e = max(abs(x) for x in f)
        d = np.array([complex(x) for x in v])
        u, s, wh = np.linalg.svd(X.slope(d) * np.r_[on, on], full_matrices=False)
        k = s > 1e-13
        print("   residue", mp.nstr(e, 3), "least slopes", s[k][-3:], flush=True)
        if e < tol:
            break
        y = u.T @ np.array([float(x / e) for x in f])
        q = -wh[k].T @ (y[k] / s[k]) * np.r_[on, on]
        v = v + np.array([mp.mpc(q[i], q[n + i]) * e for i in range(n)], object)
    return v, e, sum(x**2 for x in f)


if __name__ == "__main__":
    m, _ = string()
    F = Fit(m, G, ASK)
    X = Exact(F)
    f = DATA / "flavor_forces_points.json"
    out = json.loads(f.read_text()) if f.exists() else {}
    for arg in sys.argv[1:]:
        name, p = arg.split("=")
        z = np.load(p)
        v, e, V = refine(X, z[:135])
        out[name] = {"g": G, "largest |F| or |D|": mp.nstr(e, 3), "sum of squares": mp.nstr(V, 3), "moved": float(max(abs(a - b) for a, b in zip(v, z[:135], strict=True))),
                     "v": [[mp.nstr(mp.re(x), 45), mp.nstr(mp.im(x), 45)] for x in v]}
        if len(z) >= F.n:
            out[name]["hu"] = [[float(x.real), float(x.imag)] for x in z[F.block["hu"]]]
        print(name, out[name]["largest |F| or |D|"], out[name]["sum of squares"], "moved", out[name]["moved"], flush=True)
        f.write_text(json.dumps(out) + "\n")
