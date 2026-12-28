# ruff: noqa: E501, E741
r"""The one-loop mass of one scalar as a linear functional of the counting functions refined by its charge: bounds valid for every left lattice  (task origin-24).

m^2 and the massless tail A = -4 pi B are linear in the coefficients (>= 0) of the refined form of origin24_cubic.  inf and sup of m^2 at fixed B test whether the rule "B <= -16 falls" (R9563, R9564) follows from modular invariance and positivity alone.  It does not: see the report.
D = 4 half turn of three planes at the point D6 (right scalars of the sector h); D = 6 half turns at D4 as a control.
Run: python FILE [d4 | d6 | check]      (check: the masses and tails of the four-family string, recovered as values of the functionals)
"""
import itertools
import sys

import numpy as np
import origin23_torus as T23
from origin23_torus import MASS
from origin24_cubic import Refined
from origin24_mass import Masses, Tables, supercurrent
from origin24_modular import CLASSES, Class, D
from scipy.optimize import linprog

PI, TOL = np.pi, 1e-6
SPEC = {"d4": ("1/2,1/2,1/2 D6", (np.array(D(6)), np.array([.5, .5, .5, 0, 0, 0]), (.5, .5, .5), 4, False), 4), "d6": ("1/2,1/2 D4", CLASSES["1/2,1/2 D4"], 6)}


def current(C):
    if C.D == 6:
        return supercurrent(C.name)
    e = np.eye(10)
    return np.array([x * e[i] + y * e[i + 3] + z * e[7 + i] for i in range(3) for x, y, z in itertools.product((1, -1), repeat=3)])


class Bound:
    def __init__(self, which, i0=None, J=8, tab=None):
        name, spec, dim = SPEC[which]
        self.C = C = Class(name, spec, dim)
        C.memo = {}
        self.tab = T = tab or Tables(2, 2)
        X = Masses.__new__(Masses)                                     # only .right and .pieces are used
        X.C, X.tab, X.F = C, T, current(C)
        ks = [(i, k) for i, k in right_scalars(C) if i0 is None or i == i0]
        self.i0, self.k0 = ks[0]
        P = X.pieces(self.k0)
        assert len(P), self.k0
        self.R = R = Refined(C, self.i0, J=J, rank=26 - dim - 1)
        right = sum(X.right(k) for k in P) / len(P)                    # coset, nu, node
        JR = np.einsum("tmn,int->imt", T.J, right, optimize=True) * (T.t.imag / PI**2 / T.et)
        S = np.zeros((R.nb, len(T.t)), complex)                        # one class of the block stands for all: sum over the block / size
        for (i, m), k in R.lab.items():
            S[R.col[k]] += JR[i, m] / R.size[R.col[k]]
        ex = R.e[:, None] + np.arange(J)
        self.f = (S[:, None] * np.exp(2j * PI * ex[..., None] * T.t)).real * R.size[:, None, None]    # integrand of a unit coefficient of every class of the block
        I = T23.Integrator.__new__(T23.Integrator)
        I.t, I.w, I.i = T.t, T.w, T.i
        tot = lambda f: I.total(f, 3) if dim == 4 else T.total(f)      # noqa: E731
        z = np.array([[tot(self.f[b, j]) for j in range(J)] for b in range(R.nb)])
        self.m2, self.A, self.cub = (np.einsum("dbj,bj->d", R.F, z[..., q]) for q in (0, 1, 3))
        self.m2 *= -.5 * MASS
        self.z = z

    def constraints(self):
        C, R = self.C, self.R
        eq, rhs = [], []
        zero = R.col[R.lab[C.zero, 0]]
        for b in range(R.nb):
            if R.e[b] < 1e-6:
                eq.append(R.F[:, b, 0])
                rhs.append(float(b == zero))
        for i in range(C.N):
            for nr, kind in set(C.cont[i]):
                if nr < 1 - 1e-6 or (kind == "S" and not any(C.lab[i][1])):
                    for m in np.arange(-4, 4.5, .5):
                        if abs((m - C.dot[i, self.i0] + .25) % 1 - .25) < 1e-6:
                            x = R.coef(i, m, nr + 1)
                            if x is not None and not x[1]:
                                eq.append(x[0])
                                rhs.append(0.)
        return np.array(eq), np.array(rhs)

    def optimum(self, cost, more=(), rhs=()):
        """min cost.x with more.x = rhs.  The equations are eliminated first and the unknowns rescaled: the raw basis has low coefficients ~1e-6 and HiGHS then reports feasible programs as infeasible."""
        if not hasattr(self, "con"):
            self.con = self.constraints()
        A, b = self.con
        A, b = np.r_[A, np.array(more).reshape(-1, A.shape[1])], np.r_[b, rhs]
        R = self.R.F[:, :, :self.R.J - 1].reshape(len(self.R.F), -1).T
        ex = (self.R.e[:, None] + np.arange(self.R.J - 1)).ravel()
        rs = np.exp(4 * PI * np.sqrt(self.R.rank / 24 * ex)) / (1 + ex)**(self.R.rank / 4 + .5)      # Cardy growth: natural size of a coefficient
        U, sv, V = np.linalg.svd(R / rs[:, None], full_matrices=False)       # x = V^T (y / sv)
        back = V.T / sv
        A = A @ back
        n = len(self.con[1])
        s = np.r_[np.ones(n), np.abs(A[n:]).max(1)]
        A, b = A / s[:, None], b / s
        u, d, v = np.linalg.svd(A)
        r = int((d > 1e-9 * d[0]).sum())
        y0 = v[:r].T @ ((u[:, :r].T @ b) / d[:r])
        if np.abs(A @ y0 - b).max() > 1e-5 * max(1, np.abs(b).max()):
            return None, "equations inconsistent"
        Z = v[r:].T
        big = max(1., np.abs(y0).max())
        c = back.T @ cost
        cz = c @ Z
        cs = max(np.abs(cz).max(), 1e-300)
        res = linprog(cz / cs, A_ub=-U @ Z, b_ub=(U @ y0 + 1e-6) / big, bounds=(None, None), method="highs")
        if res.status:
            return None, res.message
        y = y0 + big * (Z @ res.x)
        return c @ y, back @ y


def right_scalars(C):
    from origin24_modular import R4, SD4, near
    out = []
    for a in itertools.product(*(range(o) for o in C.ord)):
        if not any(a):
            continue
        s = [sum(x * y[i] for x, y in zip(a, C.sh, strict=True)) for i in (0, 1)]
        for ic, c in enumerate(C.cl):
            for r in near(SD4, R4[1] + s[1], 1.):
                if np.abs(r[:C.sp]).max() > .5:
                    continue
                for u in near(C.S, c + s[0], 1 - r @ r + 1e-9):
                    if abs(u @ u + r @ r - 1) < 1e-5:
                        out.append((C.ix[C.key(ic, a, np.array([u @ x[0] + r @ x[1] for x in C.sh]) + 0.)], np.r_[u, r]))
    return out


def check(quiet=False):
    """The functionals on the counting functions of the four-family string of origin 22 (scalars of the sector h): [(m^2, B)], misfit, and whether the linear program contains it."""
    import json
    from pathlib import Path

    from origin23_torus import exact
    from origin24_string import Left, String
    S0 = json.loads((Path(__file__).parents[1] / "data/origin22_half.json").read_text())["strings"]
    M = exact(next(r for r in S0 if r["group"] == "A5+A5+A4+A4" and r["masses"] and min(x[2] for x in r["masses"]) > 20))
    C = Class(*SPEC["d4"][0:1], SPEC["d4"][1], 4)
    L = Left.__new__(Left)
    L.L, L.G, L.near, L.gl = M.left.L, M.left.L @ M.left.L.T, M.left.near, M.left.rep
    L.rep = L.match(C.cl)
    S = String(C, L, [M.sh[0][0]])
    v = [(w, i) for a in range(4) for _, w, i in S.vectors((a,), 2.)]
    vec, lab = np.array([x[0] for x in v]), np.array([x[1] for x in v])
    n2 = (vec**2).sum(1)
    out, tab = {}, Tables(2, 2)
    for i0 in sorted({i for i, _ in right_scalars(C)}):
        X = None
        for j in np.flatnonzero((np.abs(n2 - 2) < 1e-5) & (lab == i0)):
            X = X or Bound("d4", i0, tab=tab)
            R, low = X.R, np.zeros((X.R.nb, X.R.J))
            for i, m, n in zip(lab, vec @ vec[j], n2, strict=True):    # every part orthogonal to w once: |m| <= 1, the ends shared
                if abs(m) < 1 + 1e-6:
                    b = R.col[R.lab[i, round((m % 4) * 2) % 8]]
                    low[b, round((n - m * m / 2) / 2 - R.e[b])] += 1 if abs(m) < .99 else .5
            ok = R.e[:, None] + np.arange(R.J) < .76                    # all known below this power, and enough to fix the form
            A, y = R.F[:, ok].T, (low / R.size[:, None])[ok]
            x, _, rk, _ = np.linalg.lstsq(A, y, rcond=None)
            assert rk == len(R.F)
            key = round(X.m2 @ x, 2), round(-X.A @ x / 4 / PI, 2)
            if key not in out:
                lo, hi = X.optimum(X.m2, [X.A], [X.A @ x])[0], X.optimum(-X.m2, [X.A], [X.A @ x])[0]
                out[key] = float(np.abs(A @ x - y).max()), None if lo is None else (round(lo, 1), round(-hi, 1))
    return out


if __name__ == "__main__":
    if sys.argv[1:] == ["check"]:
        print(check())
        sys.exit()
    X = Bound(sys.argv[1] if len(sys.argv) > 1 else "d4")
    R = X.R
    print("right vector", X.k0, "classes", R.n, "blocks", R.nb, "forms", len(R.F), "gap", R.gap)
    print("range of m^2:", X.optimum(X.m2)[0], X.optimum(-X.m2)[0], "| range of B:", X.optimum(-X.A)[0], X.optimum(X.A)[0])
    for B in (-200, -100, -50, -30, -24, -20, -16, -12, -8, -4, 0, 4, 8, 12, 16, 24, 32, 48, 100, 200):
        lo, hi = X.optimum(X.m2, [X.A], [-4 * PI * B])[0], X.optimum(-X.m2, [X.A], [-4 * PI * B])[0]
        print("B =", B, "| m^2 between", None if lo is None else round(lo, 2), "and", None if hi is None else round(-hi, 2), flush=True)
