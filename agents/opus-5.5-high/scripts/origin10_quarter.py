# ruff: noqa: E501, E731, E741
r"""D = 8 with a quarter turn (90 degrees) of the only right plane, square point A1 + A1 (task origin-10).

Parents: left lattice X + D_n glued to the right A1 + A1 (classes O, V, S, C <-> (0,0), (1,1), (1,0), (0,1)): E8 E8 D2, D16+ D2, E8 D10, D18.
Generator g: right plane turned by 1/4 = swap of the two right axes with shift 1/(4 sqrt2) of both and H-momentum shift 1/4; left: reflection of the last coordinate of D_n and
shift v = (V; u).  g^4 = (-1)^F times a left shift, so the order is 8 or more.
Weights of the turned plane, angle phi: phi/2 + a phi + (1/2 - phi) f + ... = 1/2 only for phi = 1/(2a + 1): a quarter or a half turn gives no massless scalar.
Massless scalars are in the sectors with even a, with right parts psi = (h = +-1), chi = (1, 1)/sqrt2, rho = (1, -1)/sqrt2: three free fermions, orthogonal to each other.
rho is real: any scalar there is a flat direction.  psi, chi: flat only if 0 is in the hull of the charges.  Orthogonal classes commute, so a mixed flat direction is a sum of flat ones.
Control: t1 = 0 and t5/5! = (z^2/24) t3/3! for the charge sums of the fermions (origin-3), exact.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE PARENT SEED [MAX]     PARENT: E8E8D2, D16D2, E8D10, D18
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
from origin9_frozen import EPS, fac, join, shifts
from scipy.optimize import linprog

R2 = np.sqrt(2)
CLS = [(0, 0), (1, 1), (1, 0), (0, 1)]  # right A1 + A1 classes of O, V, S, C


def massless_twists(top=30):
    """Angles where a twisted scalar can be massless, from phi/2 + a phi + b (1 - phi) + f (1/2 - phi) + g (1/2 + phi) = 1/2."""
    out = set()
    for n in range(2, top):
        for m in range(1, n // 2 + 1):
            p = Fr(m, n)
            if any(p / 2 + a * p + b * (1 - p) + f * (Fr(1, 2) - p) + g * (Fr(1, 2) + p) == Fr(1, 2) for a in range(n + 1) for b in range(3) for f in (0, 1) for g in (0, 1)):
                out.add(p)
    return out


def cubic(n, half, w, cap, parity=None):
    """All x + w with x in Z^n (or (Z + 1/2)^n) and norm <= cap; parity: sum of x mod 2 (minus n/2 for half-integers)."""
    out, nrm, par = np.zeros((1, 0)), np.zeros(1), np.zeros(1)
    for i in range(n):
        c = np.arange(-np.ceil(abs(w[i])) - 2, np.ceil(abs(w[i])) + 3) + (0.5 if half else 0)
        c = c[(c + w[i]) ** 2 < cap + EPS]
        a, b = np.nonzero(nrm[:, None] + (c + w[i])[None] ** 2 < cap + EPS)
        out, nrm, par = np.c_[out[a], c[b] + w[i]], nrm[a] + (c[b] + w[i]) ** 2, par[a] + c[b]
    if parity is not None:
        out = out[np.abs((par - (n / 2 if half else 0) - parity) % 2) < 0.1]
    return out


class Parent:
    def __init__(self, name):
        self.x, self.n = {"E8E8D2": (["E8", "E8"], 2), "D16D2": (["D16"], 2), "E8D10": (["E8"], 10), "D18": ([], 18)}[name]
        self.nx = 8 * len(self.x) if self.x != ["D16"] else 16

    def xpart(self, w):
        if self.x == ["D16"]:
            return [np.vstack([cubic(16, False, w, 2.0, 0), cubic(16, True, w, 2.0, 0)])]
        return [fac("E8").coset(0, w[8 * i:8 * i + 8], 2.0) for i in range(len(self.x))]

    def draw(self, rng):
        """A left shift of order 8 with level matching."""
        e = shifts("E8", 8)
        while True:
            if self.x == ["D16"]:
                h = rng.integers(2)
                V = (rng.integers(0, 5, 16) + 0.5 * h) / 8
                if (8 * V.sum() - 8 * h) % 2 > 0.1:
                    continue
            else:
                V = np.concatenate([e[rng.integers(len(e))] for _ in self.x] + [np.zeros(0)])
            u = np.r_[rng.integers(0, 5, self.n - 1) / 8, 0.0]
            u[0] += rng.integers(2)
            if round(8 * u.sum()) % 2 == 0 and self.level(V, u):
                return V, u

    @staticmethod
    def level(V, u):
        x = 4 * (V @ V + u @ u - 1 / 8)
        return abs(x - round(x)) < 1e-6

    def spectrum(self, V, u, N=8):
        n, v2 = self.n, V @ V + u @ u - 1 / 8
        out = dict(tach=Counter(), psi=[], chi=[], rho=0, roots=0.0, fe=[])
        for a in range(N):
            X = join(self.xpart(a * V), 2) if self.x else np.zeros((1, 0))
            if a % 2 == 0:
                for i, (c, d) in enumerate(CLS):
                    xr = [np.array([(e + 2 * z) / R2 + a / (4 * R2) for z in range(-a // 8 - 2, 3)]) for e in (c, d)]
                    rs = [(x1, x2) for x1 in xr[0] for x2 in xr[1] if x1 * x1 + x2 * x2 < 1 + EPS]
                    P = join([X, cubic(n, i > 1, a * u, 2.0, i % 2)], 2)
                    if not rs or not len(P):
                        continue
                    q, pv, sym = (P**2).sum(1), P @ np.r_[V, u], np.abs(P[:, -1]) < EPS
                    bar = P[:, :-1]
                    for x1, x2 in rs:
                        for kind, z in itertools.product("OVR", range(-a // 8 - 3, 4)):
                            hi = {"O": 1 + 2 * z, "V": 2 * z, "R": 0.5 + z}[kind]
                            h = hi + a / 4
                            R = x1 * x1 + x2 * x2 + h * h
                            if (kind == "O" and R > 1 + EPS) or (kind == "V" and R > EPS) or (kind == "R" and abs(R - 0.25) > EPS):
                                continue
                            ph = pv - (x1 + x2) / (4 * R2) - h / 4 - a / 2 * v2
                            fix = sym & (abs(x1 - x2) < EPS)
                            near = lambda y: np.abs(y - np.round(y)) < 1e-5
                            m = (np.abs(q - (1 + R if kind == "O" else 2)) < 1e-5) & near(2 * ph) & (~fix | near(ph))
                            if not m.any():
                                continue
                            w = np.where(fix[m], 1.0, 0.5)  # an orbit of the reflection is listed twice
                            if kind == "V":
                                out["roots"] += w.sum()
                            elif kind == "R":
                                out["fe"].append((round(hi - 0.5) % 2, bar[m], w))
                            elif R < 1 - 1e-5:
                                out["tach"][a] += w.sum()
                            elif abs(abs(h) - 1) < EPS:
                                out["psi"] += list(bar[m] * np.sign(h))
                            elif abs(x1 - x2) < EPS:
                                out["chi"] += list(bar[m] * np.sign(x1))
                            else:
                                out["rho"] += int(m.sum())
            else:
                for e in range(2):
                    P = join([X, cubic(n - 1, e == 1, a * u[:-1], 2.0)], 2)
                    if not len(P):
                        continue
                    left = 1 / 16 + (P**2).sum(1) / 2
                    for y, z in itertools.product([(e + 2 * z) / 2 + a / 4 for z in range(-a // 4 - 2, 3)], range(-a // 4 - 3, 4)):
                        r = 1 / 16 + (y * y + (1 + 2 * z + a / 4) ** 2) / 2
                        for o in (0, 0.5):
                            if r + o < 0.5 - EPS:
                                x = r + o + 0.5 - left
                                out["tach"][a] += int(((np.abs(2 * x - np.round(2 * x)) < 1e-5) & (x > -EPS)).sum())
                        if abs(1 / 16 + (y * y + (0.5 + z + a / 4) ** 2) / 2 - 1 / 8) < EPS:
                            x = 1 - left
                            m = (np.abs(2 * x - np.round(2 * x)) < 1e-5) & (x > -EPS)
                            if m.any():
                                out["fe"].append((z % 2, P[m], np.ones(m.sum())))
        return out


def hull(P):
    """0 in the convex hull of the charges."""
    if not len(P):
        return False
    P = np.array(P)
    return linprog(np.zeros(len(P)), A_eq=np.vstack([P.T, np.ones(len(P))]), b_eq=np.r_[np.zeros(P.shape[1]), 1], method="highs").status == 0


def study(par, V, u):
    r = par.spectrum(V, u)
    q = par.nx + par.n - 1
    P = [np.vstack([p for c, p, _ in r["fe"] if c == k] + [np.zeros((0, q))]) for k in (0, 1)]
    w = [np.concatenate([x for c, _, x in r["fe"] if c == k] + [np.zeros(0)]) for k in (0, 1)]
    z = np.random.default_rng(0).normal(size=q)
    s, s1 = ([float((w[k] * (P[k] @ z) ** m).sum()) for m in (0, 1, 3, 5)] for k in (0, 1))
    size = 1 + float((w[0] * np.abs(P[0] @ z) ** 5).sum())
    law = max(abs(s[1]), abs(s[3] / 120 - z @ z / 24 * s[2] / 6), abs(s[0] - s1[0]), abs(s[2] + s1[2])) / size
    return dict(tach=dict(r["tach"]), roots=r["roots"], psi=len(r["psi"]), chi=len(r["chi"]), rho=r["rho"], fermions=s[0], cviol=abs(s[2]) / size > 1e-7, law=law, open=(hull(r["psi"]), hull(r["chi"]), r["rho"] > 0))


if __name__ == "__main__":
    par, rng, top = Parent(sys.argv[1]), np.random.default_rng(int(sys.argv[2])), int(sys.argv[3]) if len(sys.argv) > 3 else 1000
    res, op, sect, worst, seen = Counter(), Counter(), Counter(), 0, set()
    for _ in range(top):
        d = study(par, *par.draw(rng))
        worst = max(worst, d["law"])
        t0 = sum(d["tach"].values()) == 0
        seen.add((d["roots"], d["psi"], d["chi"], d["rho"], d["fermions"], sum(d["tach"].values())))
        res["no tachyon" if t0 else "tachyon", "C violated" if d["cviol"] else "t3 = 0", "open" if any(d["open"]) else "CLOSED"] += 1
        op[d["open"]] += 1
        sect[tuple(sorted(a for a, k in d["tach"].items() if k))] += 1
        if t0 or not any(d["open"]):
            print("***", d, flush=True)
    print(sys.argv[1], "drawn", top, "different spectra", len(seen), "largest violation of the charge law", worst)
    print(dict(res), "\n(psi, chi, rho) open:", dict(op), "\nsectors with tachyons:", sect.most_common(8))
