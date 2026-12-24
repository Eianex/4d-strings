"""Mass ranges of the surviving cases of e6_dot_three_forces.py, and the couplings at two loops.

ranges: for every type, the lightest and the heaviest mass in the one-loop region of miss <= 0.5.
two:    general two-loop coefficients field by field (Weyl fermions, complex scalars, gauginos), top
        Yukawa included; the masses come from the linear programme with the two-loop shift iterated,
        and the final point is integrated again with another integrator and a finer step.
Charged massive vectors enter the running of Y at one loop only; hidden gauge couplings and exotic
Yukawas are left out at two loops (see the report for their size).
Run: python FILE
"""

from fractions import Fraction as Fr
from math import log, pi

import e6_dot_three_forces as f1
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import linprog

CG = np.array([3., 2., 0.])
CAS = {3: 4 / 3, 2: 3 / 4, 1: 0.}


def field(col, weak, y6, num, kind):
    """(one-loop b, two-loop b_ij without gaugino Yukawas, gaugino-Yukawa piece) of a field."""
    dim = col * weak * num
    s = np.array([num * weak / 2 * (col == 3), num * col / 2 * (weak == 2), dim * y6**2 / 36])
    c = np.array([CAS[col], CAS[weak], y6**2 / 36])
    if kind == "f":
        return 2 / 3 * s, 2 * np.outer(s, c) + np.diag(10 / 3 * CG * s), np.zeros((3, 3))
    return (1 / 3 * s, 4 * np.outer(s, c) + np.diag(2 / 3 * CG * s),
            2 * np.outer(s, c) + np.diag(2 * CG * s))


def adjoint(i, kind="f", num=1):
    s = np.zeros(3)
    s[i] = CG[i] * num
    if kind == "f":
        return 2 / 3 * s, np.diag((2 + 10 / 3) * CG * s), np.zeros((3, 3))
    return 1 / 3 * s, np.diag((4 + 2 / 3) * CG * s), np.diag((2 + 2) * CG * s)


def plus(*u):
    return tuple(sum(x) for x in zip(*u, strict=True))


FAM = [(3, 2, 1, 3), (3, 1, 4, 3), (3, 1, 2, 3), (1, 2, 3, 3), (1, 1, 6, 3)]
BASE = plus((-11 / 3 * CG, -34 / 3 * np.diag(CG**2), np.zeros((3, 3))),
            *(field(*u, "f") for u in FAM), field(1, 2, 3, 1, "s"))
SP = {"gluino": adjoint(0), "wino": adjoint(1), "higgsino": field(1, 2, 3, 2, "f"),
      "H2": field(1, 2, 3, 1, "s"),
      **{n: field(*u, "s") for n, u in zip(("sQ", "su", "sd", "sL", "se"), FAM, strict=True)}}
REP = {"u": (3, 1, 4), "d": (3, 1, 2), "L": (1, 2, 3), "e": (1, 1, 6), "T0": (3, 1, 0),
       "T1/6": (3, 1, 1), "e1/6": (1, 1, 1), "e1/2": (1, 1, 3), "L0": (1, 2, 0)}


def extra(name, s):
    n, d, _ = f1.CASES[name][1][s]
    if s in ("8", "w"):
        i = 0 if s == "8" else 1
        return plus(adjoint(i, "f", n), adjoint(i, "s", n))
    if s == "W":
        return np.array(d, float), np.zeros((3, 3)), np.zeros((3, 3))
    return plus(field(*REP[s], 2 * n, "f"), field(*REP[s], 2 * n, "s"))


def selfcheck():
    b, bb, _ = BASE
    assert np.allclose(b, f1.SM)
    assert np.allclose(bb, [[-26, 9 / 2, 11 / 6], [12, 35 / 6, 3 / 2], [44 / 3, 9 / 2, 199 / 18]])
    m = plus(BASE, *SP.values())
    m = m[0], m[1] - m[2]
    assert np.allclose(m[0], (-3, 1, 11)), m[0]
    assert np.allclose(m[1], [[14, 9, 11 / 3], [24, 25, 3], [88 / 3, 9, 199 / 9]]), m[1]
    for name, (_, ex, _) in f1.CASES.items():
        for s, (n, d, _) in ex.items():
            assert np.allclose(extra(name, s)[0], n * np.array(d, float)), (name, s)
    return m[1]


def run(name, names, masses, end, top=True, fine=False):
    """1/alpha_i at scale end and the largest coupling on the way."""
    mass = dict(zip(names, masses, strict=True))
    if "susy" in mass:
        mass |= {s: mass["susy"] for s in SP}
    part = {s: SP.get(s) or extra(name, s) for s in mass if s != "susy"}
    cuts = sorted({log(f1.MZ), log(end), *(log(mass[s]) for s in part if mass[s] < end)})
    a = np.array([*(1 / f1.INV), .97 if top else 0.])      # alphas and y_t(M_Z)
    big = a[:3].max()
    for u, v in zip(cuts, cuts[1:], strict=False):
        mid = (u + v) / 2
        if v - u < 1e-9:
            continue
        on = {s for s in part if log(mass[s]) < mid}
        b, bb, gy = plus(BASE, *(part[s] for s in on))
        # the gaugino-Yukawa piece needs the gaugino of group j
        g = np.array([("gluino" in on), ("wino" in on), ("gluino" in on or "wino" in on)], float)
        bb = bb - gy * g[None, :]
        sup = {"sQ", "su"} <= on
        ct = np.array([4, 6, 26 / 3] if sup else [2, 1.5, 17 / 6])
        cy = np.array([16 / 3, 3, 13 / 9] if sup else [8, 9 / 4, 17 / 12])

        def rhs(_, z, b=b, bb=bb, ct=ct, cy=cy, sup=sup):
            al, yt = z[:3], z[3]
            da = al**2 / 2 / pi * (b + bb @ al / 4 / pi - ct * yt**2 / 16 / pi**2)
            return np.append(da, yt / 16 / pi**2 * ((6 if sup else 4.5) * yt**2 - 4 * pi * cy @ al))
        if fine:
            s = solve_ivp(rhs, (u, v), a, method="DOP853", rtol=1e-10, atol=1e-12)
            if not s.success:
                return np.full(3, np.nan), np.inf
            a = s.y[:, -1]
        else:
            n = max(2, int((v - u) / .5))
            h = (v - u) / n
            for _ in range(n):
                k1 = rhs(0, a)
                k2 = rhs(0, a + h / 2 * k1)
                k3 = rhs(0, a + h / 2 * k2)
                k4 = rhs(0, a + h * k3)
                a = a + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        big = max(big, a[:3].max())
        if not np.isfinite(a).all() or big > 3:
            return np.full(3, np.nan), np.inf
    return 1 / a[:3], big


def variant(name, x, v):
    """Bounds of the variants: A, B, C; suffix 1 = one M_susy; suffix t = superpartners 1-10 TeV
    (coloured 2.5-10 for B, C)."""
    kw = {"one_susy": True} if v[1:] == "1" else {}
    if v[1:] == "t":
        kw["susy_hi"] = 1e4
    return f1.setup(name, x, v[0], **kw)


def ranges(name, v, tol=.5):
    lo_m, hi_m, xx = {}, {}, []
    for x in np.arange(5, 30, .1):
        names, g, lo, hi, r = variant(name, x, v)
        a = np.array(g, float).T
        ub = np.vstack([a, -a]), np.concatenate([r + tol, tol - r])
        for j, s in enumerate(names):
            for sign in (1, -1):
                c = np.zeros(len(names))
                c[j] = sign
                z = linprog(c, *ub, bounds=list(zip(lo, hi, strict=True)))
                if z.status:
                    break
                m = f1.ms(x) * np.exp(-2 * pi * z.x[j])
                if sign > 0:
                    hi_m[s] = max(hi_m.get(s, 0), m)
                else:
                    lo_m[s] = min(lo_m.get(s, 1e99), m)
            else:
                continue
            break
        else:
            xx.append(x)
    if not xx:
        return print(f"  {v}: empty")
    print(f"  {v}: x in [{min(xx):.1f}, {max(xx):.1f}]; lightest, heaviest mass allowed (GeV):",
          ", ".join(f"{s} {lo_m[s]:.0e}..{hi_m[s]:.0e}" for s in lo_m))


def two(name, v, top=True):
    k = np.array(f1.CASES[name][0], float)
    best = (9e9,)
    good = []
    for x in np.arange(5, 30, .25):
        names, g, lo, hi, r = variant(name, x, v)
        end = f1.ms(x)
        b = np.array(g, float).T
        delta = np.zeros(3)
        point = (9e9,)
        for _ in range(12):
            s, t = f1.lp(g, lo, hi, r + delta)
            m = end * np.exp(-2 * pi * t)
            inv, big = run(name, names, m, end * (1 + 1e-12), top)
            if not np.isfinite(inv).all():
                break
            new = inv - k * x - (r - b @ t)
            miss = np.abs(inv - k * x).max()
            if miss < point[0]:
                point = (miss, x, dict(zip(names, m, strict=True)), inv, big, new)
            if np.abs(new - delta).max() < 1e-3:
                break
            delta = (delta + new) / 2
        if point[0] <= 1:
            good.append(x)
        if point[0] < best[0] - 1e-3:
            best = point
    if len(best) == 1:
        return print(f"  {v} top={top}: nothing perturbative")
    miss, x, m, inv, big, d = best
    again, _ = run(name, list(m), list(m.values()), f1.ms(x) * (1 + 1e-12), top, fine=True)
    print(f"  {v} top={top}: miss {miss:.3f} (other integrator "
          f"{np.abs(again - k * x).max():.3f}) at x = {x:.2f}; largest alpha {big:.3f}; two-loop shift "
          f"{np.round(d, 2).tolist()}; miss <= 1 for x in "
          + (f"[{min(good)}, {max(good)}]" if good else "none"))
    print("     ", {s: f"{u:.0e}" for s, u in m.items()}, flush=True)


if __name__ == "__main__":
    print("two-loop MSSM matrix (3, 2, Y):", np.round(selfcheck(), 3).tolist())
    for c in ("golay 13/3", "golay 5/3", "1010 14/3", "1010 8/3"):
        print("==", c)
        print(" one loop, mass ranges of miss <= 0.5")
        for v in ("A", "C", "B1", "Bt") if c[0] == "g" else ("A", "B1", "Bt", "C"):
            ranges(c, v)
        print(" two loops")
        for v in ("A", "B", "C", "B1", "C1", "Bt", "Ct"):
            two(c, v)
        two(c, "B", top=False)
    assert Fr(1, 2) == .5
