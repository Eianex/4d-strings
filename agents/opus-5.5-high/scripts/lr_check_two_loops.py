# ruff: noqa: E501
"""lr-check, point 4 at two loops: own integrator with four gauge couplings (X, R, weak, colour) above v_R and three below.

Two-loop gauge terms from the field list, one-loop top Yukawa (as in the MSSM also above v_R: assumption), step thresholds, DR-bar shift at m_S.
The one-loop linear programme is repeated with the two-loop shift evaluated at its own solution until it settles.
Self-test: MSSM coefficients. Run: python FILE"""

from math import log, pi

import lr_check_forces as fo
import numpy as np

# fields: (number, colour dim, weak dim, R dim, X, Y values are T3R + X); right-handed singlets of R have Y = X
CAS = {1: (0, 0), 2: (0.5, 0.75), 3: (0.5, 4 / 3)}
PAIR = {  # chiral multiplets of one pair, R singlets and R doublets
    ("d", 0): [(2, 3, 1, 1, 1 / 3)], ("L", 0): [(2, 1, 2, 1, 1 / 2)], ("e", 0): [(2, 1, 1, 1, 1)], ("u", 0): [(2, 3, 1, 1, 2 / 3)],
    ("e", 1): [(2, 1, 1, 2, 1 / 2)], ("L", 1): [(1, 1, 2, 2, 0)], ("ud", 3): [(2, 3, 1, 2, 1 / 6)],
}  # fmt: skip
FAM = [(3, 3, 2, 1, 1 / 6), (3, 1, 2, 1, 1 / 2)]
LIGHT = {
    "847A0ABC2637": [*FAM, (3, 3, 1, 1, 2 / 3), (3, 3, 1, 1, 1 / 3), (3, 1, 1, 1, 1), (2, 1, 2, 1, 1 / 2), (2, 1, 1, 2, 1 / 2)],
    "0:2:1": [*FAM, (3, 3, 1, 2, 1 / 6), (5, 1, 1, 2, 1 / 2), (1, 1, 2, 2, 0)],
}
BELOW = [*FAM, (3, 3, 1, 1, 2 / 3), (3, 3, 1, 1, 1 / 3), (3, 1, 1, 1, 1), (2, 1, 2, 1, 1 / 2)]


def coeff(fields):
    """b (4) and b_ij (4, 4) of a supersymmetric spectrum, order X, R, weak, colour; d(1/alpha_i)/dlnQ = -(b_i + b_ij alpha_j/4 pi)/2 pi."""
    cg = np.array([0, 2, 2, 3.0])
    b, bb = -3 * cg, np.diag(-6 * cg**2)
    for n, c, w, r, x in fields:
        s = n * np.array([c * w * r * x * x, CAS[r][0] * c * w, CAS[w][0] * c * r, CAS[c][0] * w * r])
        k = np.array([x * x, CAS[r][1], CAS[w][1], CAS[c][1]])
        b = b + s
        bb = bb + 4 * np.outer(s, k) + np.diag(2 * cg * s)
    return b, bb


b0, bb0 = coeff(BELOW)
assert np.allclose(b0[[0, 2, 3]], [11, 1, -3]) and np.allclose(bb0[3], [11 / 3, 0, 9, 14]) and np.allclose(bb0[2], [3, 0, 25, 24])
BSM = np.array([[199 / 18, 9 / 2, 44 / 3], [3 / 2, 35 / 6, 12], [11 / 6, 9 / 2, -26]])
MT = 172.6
START = np.array([4 * pi / 0.3583**2, 4 * pi / 0.6478**2, 4 * pi / 1.1666**2])  # Y, weak, colour at M_t, 1307.3536 (as quoted in a2cubed_two_loops.py)
YT = 0.937


def split(b, bb):
    """Below v_R: groups (Y, weak, colour)."""
    i = [0, 2, 3]
    return b[i], bb[np.ix_(i, i)]


def run(a, y, lo, hi, b, bb, cy, gy, own, loops, n=24):
    """RK4 for (1/alpha, y_t)."""
    if hi <= lo:
        return a, y
    h = (hi - lo) / n

    def f(a, y):
        al = 1 / a
        d = -(b + loops * (bb @ al / 4 / pi - cy * y * y / 16 / pi**2)) / 2 / pi
        return d, y * (own * y * y / 16 / pi**2 - (gy @ al) / 4 / pi)

    for _ in range(n):
        k1 = f(a, y)
        k2 = f(a + h / 2 * k1[0], y + h / 2 * k1[1])
        k3 = f(a + h / 2 * k2[0], y + h / 2 * k2[1])
        k4 = f(a + h * k3[0], y + h * k3[1])
        a = a + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        y = y + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
    return a, y


def up(name, x, eps, msusy, vr, loops):
    """(1/alpha_Y - 10/3 x, 1/alpha_2 - 2 x, 1/alpha_3 - 2 x) at M_s, and 1/alpha_R(v_R)."""
    m = fo.MODELS[name]
    ms, st = fo.scale(x)
    a, y = run(START, YT, log(MT), log(msusy), fo.SM, BSM, np.array([17 / 6, 3 / 2, 2]), np.array([17 / 12, 9 / 4, 8]), 9 / 2, loops)
    a = a - loops * np.array([0, 2, 3]) / 12 / pi
    pairs = sorted([(min(ms, st * eps**k), t, nd) for t, k, nd in m["pairs"]] + [(vr * eps**k, t, 0) for t, k in m["low"]])
    f = list(BELOW)
    q = msusy
    for mass, t, nd in [p for p in pairs if p[0] < vr]:
        a, y = run(a, y, log(q), log(mass), *split(*coeff(f)), np.array([26 / 3, 6, 4]), np.array([13 / 9, 3, 16 / 3]), 6, loops)
        if nd:  # an R doublet pair below v_R is not treated
            return None
        f, q = [*f, *PAIR[t, 0]], max(mass, q)
    a, y = run(a, y, log(q), log(vr), *split(*coeff(f)), np.array([26 / 3, 6, 4]), np.array([13 / 9, 3, 16 / 3]), 6, loops)
    light = [*LIGHT[name]]
    for _, t, _ in [p for p in pairs if p[0] < vr and p[1] != "low"]:
        # the low pair of 0:2:1 is the R singlet d pair
        light += PAIR[t, 0]
    ar = fo.fit(m, x, eps, vr=vr, susy=(1e3, 1e4))
    ar = ar[3] if ar else 10.0
    old = None
    for _ in range(12):  # 1/alpha_R(v_R) such that 1/alpha_R(M_s) = k_R x
        z, yy, f, q = np.array([a[0] - ar, ar, a[1], a[2]]), y, list(light), vr
        for mass, t, nd in [p for p in pairs if p[0] >= vr] + [(ms, None, 0)]:
            z, yy = run(z, yy, log(q), log(mass), *coeff(f), np.array([26 / 3 - 6, 6, 6, 4]), np.array([1 / 9, 3, 3, 16 / 3]), 6, loops)
            if t:
                f = [*f, *PAIR[t, nd]]
            q = mass
        e = z[1] - m["kR"] * x
        if abs(e) < 1e-6:
            break
        sl = 1.0 if old is None else (e - old[1]) / (ar - old[0])
        old = (ar, e)
        ar = ar - e / sl
        if not ar > 0.3:
            return None
    return np.array([z[0] + z[1] - 10 / 3 * x, z[2] - 2 * x, z[3] - 2 * x]), ar


def solve(name, eps, loops=1, alpha=1.0):
    """One-loop programme with the shift (two loops minus one loop) taken at its own solution, repeated until it settles."""
    best = None
    for x in np.arange(8, 16.01, 0.5):
        shift, last = np.zeros(3), None
        for _ in range(15):
            f = fo.fit(fo.MODELS[name], x, eps, alpha=alpha, shift=shift)
            if f is None:
                break
            if last is not None and max(abs(log(f[1] / last[1])), abs(log(f[2] / last[2]))) < 0.02:
                break
            last = f
            z = up(name, x, eps, f[1], f[2], loops)
            if z is None:
                f = None
                break
            m = fo.MODELS[name]
            ms, st = fo.scale(x)
            one = fo.INV - fo.SM / 2 / pi * log(ms / fo.MZ) - fo.K * x + (fo.MSSM - fo.SM) / 2 / pi * -log(ms / f[1]) - fo.WR / 2 / pi * log(ms / f[2])
            for t, k, _ in m["pairs"]:
                one = one - np.array(fo.B[t]) * log(ms / min(ms, st * eps**k)) / 2 / pi
            for t, k in m["low"]:
                one = one - np.array(fo.B[t]) * log(ms / (f[2] * eps**k)) / 2 / pi
            shift = 0.5 * shift + 0.5 * (z[0] - one) if last is not None else z[0] - one
            real = float(np.abs(z[0]).max()), float(x), f[1], f[2], float(z[1])
        if f is not None and last is not None and (best is None or real < best):
            best = real
    return best


if __name__ == "__main__":
    for name, es in (("0:2:1", (0.09, 0.13, 0.2, 0.3, 0.5, 0.7)), ("847A0ABC2637", (0.05, 0.1, 0.2, 0.3, 0.5))):
        for eps in es:
            for loops in (0, 1):
                b = solve(name, eps, loops)
                print(name, "eps", eps, "loops", loops + 1, "none" if b is None else fo.show(b), flush=True)
