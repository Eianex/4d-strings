# ruff: noqa: E501
"""core-exists3: exact and numerical checks of (O), the growth of a joining, the charges and the
fixed-point label on M50-26 (string as defined in core_review23.py; no new string, no scan).

  short     a short string of length eps joins a string of length 1 - eps: elements from the map
            rho = (1-eps) ln z + eps ln(z-1), read at the instant of the joint.  Is it a power series?
  interior  first order in eps on the interior (weight h, content c): turned and unturned strings,
            against the change of coordinates G of core-final, Lemma 4
  growth    norm of the state made by a joining of two finite strings, with heavy states damped
  charges   exact: colour and weak roots against the shift, the line and E8 + E8; Dynkin labels of the
            stored massless states of all sectors
  points    commutator of momentum-winding fields on a string turned a third, one torus plane
Usage: python core_exists3.py        (under a minute, one process)
"""
import itertools
from collections import Counter

import core_review23 as C
import mpmath as mp
import numpy as np

mp.mp.dps = 40


def rho0(e):
    """Real part of rho at the joint z = 1 - eps."""
    return (1 - e) * mp.log(1 - e) + e * mp.log(e)


def made(m, e):
    """A weight-1 leg makes quantum m on the long outgoing string (its value at eps = 0 is m)."""
    return mp.exp(-m * rho0(e)) * (-1) ** (m - 1) * mp.binomial(e * m - 2, m - 1)


def taken(n, e):
    """A weight-1 leg absorbs quantum n of the long incoming string (value n at eps = 0)."""
    s = e / (1 - e)                       # own coordinate = z (1-z)^s exp(-rho0/(1-e))
    return mp.exp(n * rho0(e) / (1 - e)) * (-1) ** (n - 1) * mp.binomial(-n * s - 2, n - 1)


def slope(f, e):
    return (f(e) / f(mp.mpf(10) ** -30) - 1) / e


def short():
    print("(O): [element(eps)/element(0) - 1] / eps.  A power series gives a constant column")
    fs = {"left +3 (energy not equal)": lambda e: made(3, e),
          "left +3, right -3 (energy equal)": lambda e: made(3, e) * taken(3, e),
          "left -2, right +5 (not equal)": lambda e: taken(2, e) * made(5, e)}
    print("  eps    |", " | ".join(fs))
    for k in (3, 5, 7, 9):
        e = mp.mpf(10) ** -k
        print(f"  1e-{k}   |", " | ".join(mp.nstr(slope(f, e), 8) for f in fs.values()))
    a, b = mp.mpf(10) ** -9, mp.mpf(10) ** -11
    for name, f in fs.items():
        c = (slope(f, a) - slope(f, b)) / (mp.log(a) - mp.log(b))
        print(f"  coefficient of eps ln eps, {name}: {mp.nstr(c, 8)}")


def t_mode(h, c, e, n=2):
    """<h| L_n U |h> on the outgoing string: the lowest state seen through the bent coordinate."""
    # t = 1/z; own coordinate w = 1/zeta = t (1-t)^(-e) R, R = exp(rho0)
    order, r = n + 3, mp.exp(rho0(e))
    w = [mp.mpf(0)] + [r * (-1) ** j * mp.binomial(-e, j) for j in range(order)]

    def f(t):
        return sum(a * t ** j for j, a in enumerate(w))
    # T_w = (dt/dw)^2 [h/t^2 - c/12 {w; t}]; mode n = coefficient of w^(n-2)

    def tw(t):
        d1, d2, d3 = (mp.diff(f, t, k) for k in (1, 2, 3))
        return (h / t ** 2 - c / 12 * (d3 / d1 - 1.5 * (d2 / d1) ** 2)) / d1 ** 2
    pts, rad, tot = 32, mp.mpf(1) / 50, 0
    for k in range(pts):
        t = rad * mp.expjpi(mp.mpf(2 * k) / pts)
        tot += tw(t) * f(t) ** (1 - n) * mp.diff(f, t) * t
    return (tot / pts).real


def interior():
    print("first order on the interior: graviton takes quantum 2 of X, interior gets L_-2; exact map | G of Lemma 4")
    e = mp.mpf(10) ** -10
    for name, h, c in (("side of 24, not turned", 0, 22), ("side of 24, turned a third", mp.mpf(1) / 3, 22),
                       ("side of 12, not turned", 0, 11), ("side of 12, turned a third", mp.mpf(1) / 3, 11)):
        val = taken(2, e) * t_mode(h, c, e) / e
        print(f"  {name:27s} h = {mp.nstr(h, 4):7s}: {mp.nstr(val, 9)} | {mp.nstr(-(4 * h + mp.mpf(c) / 2), 9)}")


def growth(top=1500):
    """-1/2 ln det(1 - S^2) for one free field on one side; S = out-out matrix of the joining."""
    print("norm^2 of the made state, heavy levels damped by exp(-t N): local power p in t^(-p); an exponential would grow")
    for a1 in (.5, .3):
        a2, a3 = 1 - a1, -1.
        tau0 = a1 * np.log(a1) + a2 * np.log(a2)
        m = np.arange(1, top + 1)
        # N_m of the outgoing string: f_m(g) = Gamma(m g)/(m! Gamma(m g + 1 - m)), g = -a1/a3
        g = -a1 / a3
        x = m * g
        lg = np.array([float(mp.log(abs(mp.gamma(xx) * mp.rgamma(mm + 1) * mp.rgamma(xx + 1 - mm))))
                       if abs(mp.rgamma(xx + 1 - mm)) > 0 else -np.inf for mm, xx in zip(m.tolist(), x.tolist(), strict=True)])
        sg = np.array([float(mp.sign(mp.rgamma(xx + 1 - mm))) for mm, xx in zip(m.tolist(), x.tolist(), strict=True)])
        fm = sg * np.exp(lg - m * tau0) / a3          # exp(m tau0 / a3)
        n33 = -a1 * a2 * a3 * np.outer(m * fm, m * fm) / (a3 * (m[:, None] + m[None, :]))
        s0 = n33 * np.sqrt(np.outer(m, m))        # exponent (1/2) a N a, [a_m, a_-m] = m
        print(f"  lengths {a1}, {a2}: largest |S| eigenvalue {np.abs(np.linalg.eigvalsh(s0)).max():.6f} (must be < 1)")
        ts, ln = [.16, .08, .04, .02], []
        for t in ts:
            d = np.exp(-t * m)
            s = s0 * np.outer(d, d) ** .5
            ln.append(-.5 * np.linalg.slogdet(np.eye(top) - s @ s)[1])
        print("    p between successive t:", [round(float((ln[i + 1] - ln[i]) / np.log(2)), 4) for i in range(3)], "expected 1/8")


def charges():
    u = C.U
    roots = {"colour": C.COLOUR, "weak": np.array([C.WEAK])}
    a = (16 * C.A3).astype(int)
    e8 = [np.eye(8, dtype=int)[i] + s * np.eye(8, dtype=int)[j] for i, j in itertools.combinations(range(8), 2) for s in (1, -1)]
    e8 = [2 * v for v in e8] + [np.ones(8, dtype=int)]              # generators x 2
    for name, rs in roots.items():
        for r in rs:
            lat = all(int(r[8 * i:8 * i + 8] @ v) % 2 == 0 for i in range(2) for v in e8)
            print(f"  {name} root: |r|^2 = {r @ r}, r.V = {(r @ C.X12) / u:g}, r.A = {(r @ a) / u / 4:g}, r.(E8+E8) whole: {lat}")
    st = C.m50().build()
    seen = {k: Counter() for k in roots}
    for _, p, _, _, c, _ in st.states:
        for name, rs in roots.items():
            for r in rs:
                v = int(r @ np.array(p))
                assert v % u == 0
                seen[name][v // u] += c
    print("  Dynkin labels on all stored massless states, all sectors:", {k: dict(sorted(v.items())) for k, v in seen.items()})
    print("  sectors with states:", sorted({s for *_, s, _, _ in st.states}))


def points():
    """Gamma(2,2): vectors (n, w), <,> = n.w' + n'.w; g acts on w by a third of a turn, on n dually."""
    t = np.array([[0, -1], [1, -1]])
    g = np.block([[np.linalg.inv(t).T.round().astype(int), np.zeros((2, 2), int)], [np.zeros((2, 2), int), t]])
    q = np.block([[np.zeros((2, 2), int), np.eye(2, dtype=int)], [np.eye(2, dtype=int), np.zeros((2, 2), int)]])
    assert (g.T @ q @ g == q).all() and (np.linalg.matrix_power(g, 3) == np.eye(4)).all()
    c = sum(k * np.linalg.matrix_power(g, k).T @ q for k in range(3)) % 3        # commutator exp(2 pi i a.c.b/3)
    vs = list(itertools.product(range(3), repeat=4))
    rad = [v for v in vs if not (np.array(v) @ c % 3).any()]
    print(f"  one plane: {len(vs)} classes mod 3, {len(rad)} commute with all; irreducible size = sqrt({len(vs) // len(rad)}) = {(len(vs) / len(rad)) ** .5:g}, fixed points = {round(abs(np.linalg.det(np.eye(2) - t)))}")


if __name__ == "__main__":
    short()
    interior()
    growth()
    print("charges")
    charges()
    print("fixed points")
    points()
