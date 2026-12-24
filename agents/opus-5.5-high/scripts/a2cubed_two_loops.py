# ruff: noqa: E501
"""Two-loop running of the three couplings with every multiplet of an a2cubed content as a step at its mass.

Unknowns z = (x, ln M_1, ..., ln M_n), x = 1/alpha_st. Condition, in the DR scheme:
    F_a(z) = 1/alpha_a(M_s) - k_a x - Delta_a / 4 pi = 0,   M_s = 5.27e17 GeV sqrt(4 pi / x).
Start at M_t with the matching formulas (57)-(60) of arXiv:1307.3536 and PDG 2026 inputs. Two-loop coefficients
are added field by field (Weyl fermions, complex scalars, gaugino Yukawas). RK4 on a batch of mass points.
Windows: sequential linear programmes with the numerical Jacobian. Second code: a2cubed_two_loops_check.py.
Masses are running masses at their own scale. Used by a2cubed_two_loops_run.py.
"""

from math import log, pi

import numpy as np
from scipy.optimize import linprog

K = np.array([2, 2, 10 / 3])
COL = {1: (0, 0), 3: (1 / 2, 4 / 3), 6: (5 / 2, 10 / 3), 8: (3, 3)}  # dimension: (index, Casimir)
WEAK = {1: (0, 0), 2: (1 / 2, 3 / 4), 3: (2, 2)}
CG = np.array([3.0, 2.0, 0.0])
FAM = {"sQ": (3, 2, 1), "su": (3, 1, 4), "sd": (3, 1, 2), "sL": (1, 2, 3), "se": (1, 1, 6)}
SPARTNERS = ("gluino", "wino", "higgsino", "H2", *FAM)
COLOURED = ("gluino", "sQ", "su", "sd", "6", "8", "Q", "u", "d")
EXTRA = {  # (colour dim, weak dim, 6Y, chiral multiplets in one unit)
    "6": (6, 1, 2, 2), "8": (8, 1, 0, 1), "Q": (3, 2, 1, 2), "u": (3, 1, 4, 2), "d": (3, 1, 2, 2),
    "T": (1, 3, 0, 1), "L": (1, 2, 3, 2), "e": (1, 1, 6, 2),
}  # fmt: skip
M28 = {"6": 1, "d": 9, "T": 1, "L": 8, "e": 7}
D28 = (-7.20075477, -7.66285289, -6.89057614)


def piece(col, weak, y6, num, kind):
    """(b, B without gaugino Yukawas, B of the gaugino Yukawas); B[a, b] multiplies alpha_b / 4 pi."""
    q = y6 * y6 / 36
    s = num * np.array([COL[col][0] * weak, WEAK[weak][0] * col, col * weak * q])
    c = np.array([COL[col][1], WEAK[weak][1], q])
    if kind == "f":
        return 2 / 3 * s, 2 * np.outer(s, c) + np.diag(10 / 3 * CG * s), np.zeros((3, 3))
    return (
        s / 3,
        4 * np.outer(s, c) + np.diag(2 / 3 * CG * s),
        2 * np.outer(s, c) + np.diag(2 * CG * s),
    )


def plus(*u):
    return tuple(sum(x) for x in zip(*u, strict=True))


SM = plus(
    (-11 / 3 * CG, -34 / 3 * np.diag(CG**2), np.zeros((3, 3))),
    *(piece(*r, 3, "f") for r in FAM.values()),
    piece(1, 2, 3, 1, "s"),
)
PARTS = {
    "gluino": piece(8, 1, 0, 1, "f"), "wino": piece(1, 3, 0, 1, "f"),
    "higgsino": piece(1, 2, 3, 2, "f"), "H2": piece(1, 2, 3, 1, "s"),
    **{s: piece(*r, 3, "s") for s, r in FAM.items()},
    **{t: plus(piece(*r, "f"), piece(*r, "s")) for t, r in EXTRA.items()},
}  # fmt: skip
MSSM = plus(SM, *(PARTS[s] for s in SPARTNERS))


def inputs(a3=0.1180, mt=172.60, mw=80.3625):
    """1/alpha_(3, 2, Y), y_t, y_b, y_tau at M_t, MS scheme: eqs. (57)-(60) of 1307.3536; y_b, y_tau rounded."""
    t, s, w = mt - 173.34, (a3 - 0.1184) / 0.0007, (mw - 80.384) / 0.014
    g = np.array(
        [
            1.1666 + 0.00314 * s - 0.00046 * t,
            0.64779 + 0.00004 * t + 0.00011 * w,
            0.35830 + 0.00011 * t - 0.00020 * w,
        ]
    )
    return log(mt), np.array(
        [*(4 * pi / g**2), 0.93690 + 0.00556 * t - 0.00042 * s, 0.0156, 0.0100]
    )


OLD = (log(91.19), np.array([1 / 0.118, 127.95 * 0.2312, 127.95 * 0.7688, 0, 0, 0]))
C_SM = np.array([[2, 3 / 2, 17 / 6], [2, 3 / 2, 5 / 6], [0, 1 / 2, 5 / 2]])  # rows: t, b, tau
C_MSSM = np.array([[4, 6, 26 / 3], [4, 6, 14 / 3], [0, 2, 6]])
G_SM = np.array([[8, 9 / 4, 17 / 12], [8, 9 / 4, 5 / 12], [0, 9 / 4, 15 / 4]])
G_MSSM = np.array([[16 / 3, 3, 13 / 9], [16 / 3, 3, 7 / 9], [0, 3, 3]])
Y_SM = np.array([[9 / 2, 3 / 2, 1], [3 / 2, 9 / 2, 1], [3, 3, 5 / 2]])
Y_MSSM = np.array([[6, 1, 0], [1, 6, 1], [0, 3, 4]])


def items_of(content, split=False, susy=True):
    """[(name, superpartner kinds, extra type, number)]; one step each. split: every copy on its own."""
    if susy == "nine":
        out = [(s, (s,), None, 0) for s in SPARTNERS]
    else:
        out = [("susy", SPARTNERS, None, 0)] if susy else []
    for t, n in content.items():
        if n:
            out += [(f"{t}{i}", (), t, 1) for i in range(n)] if split else [(t, (), t, n)]
    return out


class Model:
    def __init__(
        self,
        content=M28,
        delta=D28,
        split=False,
        susy=True,
        level="C",
        loops=2,
        start=None,
        tanb=10.0,
        yukawa=True,
        steps=6,
        susy_hi=1e12,
        k=K,
        coloured=1e16,
        floors=None,
        tie=None,
        fix=None,
    ):
        """floors: {type: GeV}, over the variant; tie: {step: (variable, offset of ln M)}; fix: {variable: mass in GeV}; susy: True or 'nine'."""
        self.items, self.xmin = items_of(content, split, susy), 1.0
        tie = tie or {}
        var = [tie.get(i[0], (i[0], 0.0)) for i in self.items]
        self.names = list(dict.fromkeys(v for v, _ in var))
        self.of = np.array([self.names.index(v) for v, _ in var])
        self.off = np.array([o for _, o in var])
        self.k, self.shift = np.array(k, float), np.array(delta) * k / 4 / pi
        self.loops, self.steps, self.tanb = loops, steps, tanb
        self.t0, y = start or inputs()
        self.y0 = np.array(y, float) * np.array([1, 1, 1, *3 * [float(yukawa)]])
        ev = [
            plus(
                *(PARTS[s] for s in sp),
                *([tuple(n * u for u in PARTS[t])] if t else []),
                (np.zeros(3), np.zeros((3, 3)), np.zeros((3, 3))),
            )
            for _, sp, t, n in self.items
        ]
        n = len(ev)
        self.b = np.array([e[0] for e in ev]).reshape(n, 3)
        self.bb, self.gy = (np.array([e[i] for e in ev]).reshape(n, 3, 3) for i in (1, 2))
        self.has = {
            s: np.array([s in i[1] for i in self.items])
            for s in ("gluino", "wino", "higgsino", "H2", "sQ", "su")
        }
        lo, hi = [], []
        for _, sp, t, _ in self.items:
            if sp:
                f = 2.5e3 if level != "A" and set(sp) & set(COLOURED) else 1e3
                lo.append(log(f))
                hi.append(log(susy_hi))
            else:
                f = {"A": 1e3, "B": 2.5e3, "C": coloured}[level] if t in COLOURED else 1e3
                f = (floors or {}).get(t, f)
                lo.append(log(f))
                hi.append(np.inf)
        n = range(len(self.names))
        self.gap = np.zeros(len(n))  # each mass stays below M_s exp(-gap)
        self.lo = np.array([(np.array(lo) - self.off)[self.of == i].max() for i in n])
        self.hi = np.array([np.array(hi)[self.of == i].min() for i in n])
        for v, m in (fix or {}).items():
            i = self.names.index(v)
            self.lo[i] = self.hi[i] = log(m)

    @staticmethod
    def end(x):
        return log(5.27e17) + 0.5 * np.log(4 * pi / np.asarray(x, float))

    def rhs(self, y, b, bb, cc, gg, yy, low):
        a = 1 / np.maximum(y[:, :3], 0.2)
        q = np.minimum(y[:, 3:] ** 2, 50)
        d = np.empty_like(y)
        d[:, :3] = b
        if self.loops == 2:
            d[:, :3] += (np.einsum("nij,nj->ni", bb, a) - np.einsum("nki,nk->ni", cc, q) / 4 / pi) / 4 / pi  # fmt: skip
        d[:, :3] /= -2 * pi
        d[:, 3:] = y[:, 3:] / 16 / pi**2 * (np.einsum("nki,ni->nk", yy, q) - 4 * pi * np.einsum("nki,ni->nk", gg, a))  # fmt: skip
        if self.loops == 2:  # two-loop y_t below the superpartners, eq. (101) of 1307.3536 without lambda, y_b
            g3, g2, g1 = (4 * pi * a * [1, 1, 5 / 3]).T
            v = q[:, 0] * (-12 * q[:, 0] + 36 * g3 + 225 / 16 * g2 + 393 / 80 * g1)
            v += -108 * g3**2 - 23 / 4 * g2**2 + 1187 / 600 * g1**2 + 9 * g3 * g2
            v += 19 / 15 * g3 * g1 - 9 / 20 * g2 * g1
            d[:, 3] += low * y[:, 3] * v / (16 * pi**2) ** 2
        return d

    def run(self, end, logm, full=False):
        """State (1/alpha_3, 1/alpha_2, 1/alpha_Y, y_t, y_b, y_tau) at ln(scale) = end; logm (points, items)."""
        logm = np.minimum(np.atleast_2d(logm), np.atleast_1d(end)[:, None])
        end = np.broadcast_to(np.asarray(end, float), len(logm))
        n, p = logm.shape
        order = np.argsort(logm, axis=1, kind="stable")
        on = np.zeros((n, p))
        y = np.repeat(self.y0[None], n, 0)
        low = y[:, :3].copy()
        t = np.full(n, self.t0)
        row = np.arange(n)
        for s in range(p + 1):
            to = logm[row, order[:, s]] if s < p else end
            h = (to - t) / self.steps
            if np.any(h > 1e-14):
                f = {k: (on @ v)[:, None, None] for k, v in self.has.items()}
                gau = np.concatenate(
                    [f["gluino"], f["wino"], np.maximum(f["gluino"], f["wino"])], 2
                )
                b = SM[0] + on @ self.b
                bb = (
                    SM[1]
                    + np.tensordot(on, self.bb, 1)
                    - (f["higgsino"] * SM[2] + np.tensordot(on, self.gy, 1)) * np.minimum(gau, 1)
                )
                st, h2 = np.minimum(f["sQ"], f["su"]), f["H2"]
                cc = C_SM + (C_MSSM - C_SM) * st
                gg = G_SM + (G_MSSM - G_SM) * st
                yy = Y_SM + (Y_MSSM - Y_SM) * h2
                g, lw = h[:, None], 1 - st[:, 0, 0]
                for _ in range(self.steps):
                    k1 = self.rhs(y, b, bb, cc, gg, yy, lw)
                    k2 = self.rhs(y + g / 2 * k1, b, bb, cc, gg, yy, lw)
                    k3 = self.rhs(y + g / 2 * k2, b, bb, cc, gg, yy, lw)
                    k4 = self.rhs(y + g * k3, b, bb, cc, gg, yy, lw)
                    y = y + g / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
                    low = np.minimum(low, y[:, :3])
            t = to
            if s < p:
                i = order[:, s]
                on[row, i] = 1
                if self.loops == 2:
                    y[self.has["gluino"][i], 0] -= 3 / 12 / pi
                    y[self.has["wino"][i], 1] -= 2 / 12 / pi
                    y[self.has["gluino"][i], 3:5] *= (
                        1 - 1 / 3 / pi / y[self.has["gluino"][i], :1]
                    )
                z = self.has["H2"][i]
                y[z, 3] *= np.sqrt(1 + self.tanb**-2)
                y[z, 4:] *= np.sqrt(1 + self.tanb**2)
        return (y, low) if full else y

    def miss(self, z):
        """F_a(z), rows of z = (x, ln masses)."""
        z = np.atleast_2d(z)
        return self.run(self.end(z[:, 0]), z[:, 1:][:, self.of] + self.off)[:, :3] - self.k * z[:, :1] - self.shift

    def jac(self, z, h=1e-3):
        n = len(z)
        s = 1.0 - 2 * (z[None, 1:] + h > self.end(z[0] + h))[0]  # step away from the string scale
        st = np.diag(h * np.concatenate([[1.0], s]))
        f = self.miss(np.vstack([z, z + st]))
        return f[0], ((f[1:] - f[0]) / np.diag(st)[:, None]).T.reshape(3, n)

    def solve(self, c=None, z=None, x_fixed=None, **kw):
        """c None: least largest |F|; else least c.z on F = 0. Returns (value, z) or None if empty."""
        best = self.solve1(c, z, x_fixed, **kw)
        if c is None and z is None and best[0] > 1e-3:  # again from another point
            for x, u in ((13.0, 0.3), (8.0, 0.7)):
                top = np.minimum(self.hi, self.end(x) - self.gap)
                s = self.solve1(c, [x_fixed or x, *(self.lo + u * (top - self.lo))], x_fixed, **kw)
                best = min(best, s or best, key=lambda q: q[0])
        return best

    def solve1(self, c, z, x_fixed, tol=1e-5, it=40):
        n = len(self.names)
        if z is None:
            z = np.concatenate([[x_fixed or 10.0], self.start_masses()])
        z = np.array(z, float)
        r = np.concatenate([[3.0], np.full(n, 60.0)])
        last = None
        for step in range(it):
            f, j = self.jac(z)
            e0, de = float(self.end(z[0])), -0.5 / z[0]
            up = np.zeros((n, n + 2))
            up[:, 0] = -de
            up[:, 1 : n + 1] = np.eye(n)
            ub = e0 - self.gap - z[1:]
            bnd = [(max(self.xmin - z[0], -r[0]), min(40 - z[0], r[0]))]
            if x_fixed:
                bnd = [(x_fixed - z[0],) * 2]
            bnd += [
                (max(a, -q), min(b, q))
                for a, b, q in zip(self.lo - z[1:], self.hi - z[1:], r[1:], strict=True)
            ]
            if c is None:
                a = np.block([[j, -np.ones((3, 1))], [-j, -np.ones((3, 1))]])
                s = linprog(np.eye(n + 2)[n + 1], np.vstack([a, up]), np.concatenate([-f, f, ub]),
                            bounds=[*bnd, (0, None)])  # fmt: skip
            else:
                s = linprog([*c, 0], up, ub, np.hstack([j, np.zeros((3, 1))]), -f,
                            bounds=[*bnd, (0, 0)])  # fmt: skip
            if s.status:
                return None
            d = s.x[: n + 1]
            z = z + d
            z[1:] = np.minimum(z[1:], self.end(z[0]) - self.gap)
            val = float(np.abs(self.miss(z)).max()) if c is None else float(np.dot(c, z))
            if last is not None and abs(val - last) < tol and (np.abs(self.miss(z)).max() < 1e-4 or c is None):  # fmt: skip
                return val, z
            last = val
            if step > 8:
                r *= 0.6
        if c is not None and np.abs(self.miss(z)).max() > 1e-3:
            return None
        return val, z

    def start_masses(self):
        guess = {"susy": 3e3, "T": 1e9, "6": 1.2e16, "d": 1.2e16}
        g = [guess.get(i[2] or "susy", 5e17) for i in self.items]
        g = [log(g[list(self.of).index(i)]) for i in range(len(self.names))]
        return np.clip(g, self.lo, self.hi)

    def window(self, masses=True):
        """None if no exact fit; else {name: [low, high]}, x and log10 of the masses in GeV; masses: a list of positions."""
        best = self.solve()
        if best is None or best[0] > 1e-3:
            return None
        out, n = {}, len(self.names)
        for i in masses if isinstance(masses, list) else range(n + 1 if masses else 1):
            c = np.eye(n + 1)[i]
            e = [self.solve(s * c, best[1]) for s in (1, -1)]
            out[(["x"] + self.names)[i]] = [
                float(u[1][i]) / (log(10) if i else 1) if u else None for u in e
            ]  # None: the search ran into a pole
        return out


def gev(names, z):
    return {
        "x": round(float(z[0]), 3),
        **{a: f"{np.exp(v):.2e}" for a, v in zip(names, z[1:], strict=True)},
    }
