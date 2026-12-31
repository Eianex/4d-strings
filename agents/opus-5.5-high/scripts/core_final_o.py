"""Check for core-final, assumption (O): where eps ln eps comes from (mpmath, one second).

A string of length eps joins one of length 1 - eps: rho(z) = (1 - eps) ln z + eps ln(z - 1), with
the short string at z = 1 and the joint where rho' = 0, z0 = 1 - eps, at the time
tau0 = Re rho(z0) = eps ln eps + (1 - eps) ln(1 - eps).  Each long string has its own coordinate,
exp((rho - tau) / length); tau is the time at which the joining is read.  A leg of weight 1 at z = 1
makes quantum m on the outgoing string and takes quantum n from the incoming one.
Read at tau = tau0 the elements contain ln eps when the energy changes; read at tau = 0 they are
power series in eps for all levels.  With equal energy the two readings agree at first order.
"""

import mpmath as mp

mp.mp.dps = 60


def tau0(e):
    return e * mp.log(e) + (1 - e) * mp.log(1 - e)


def contour(f, radius, pts=128):
    """Coefficient of 1/u in f(u), by the trapezoid rule on a circle."""
    us = [radius * mp.expjpi(mp.mpf(2 * k) / pts) for k in range(pts)]
    return (sum(f(u) * u for u in us) / pts).real


def taken(n, e, tau):
    """Mode n of the field dz/(1 - z)^2, in w = z (1 - z)^(e/(1-e)) e^(-tau/(1-e))."""
    s = e / (1 - e)
    return contour(
        lambda z: (1 - z) ** -2 * (z * (1 - z) ** s * mp.exp(-tau / (1 - e))) ** -n, mp.mpf(1) / 8
    )


def made(m, e, tau):
    """The same at z = 1/u large, with w = u (1 - u)^(-e) e^(tau)."""
    return contour(
        lambda u: (1 - u) ** -2 * (u * (1 - u) ** (-e) * mp.exp(tau)) ** -m, mp.mpf(1) / 8
    )


CASES = {
    "+3 (energy changes)": lambda e, t: made(3, e, t),
    "-2 +5 (energy changes)": lambda e, t: taken(2, e, t) * made(5, e, t),
    "-3 +3 (equal energy)": lambda e, t: taken(3, e, t) * made(3, e, t),
}
TINY = mp.mpf(10) ** -40


def slope(f, e, at_joint):
    zero = f(TINY, mp.mpf(0))
    return (f(e, tau0(e) if at_joint else mp.mpf(0)) / zero - 1) / e


for name, f in CASES.items():
    for at_joint in (True, False):
        a, b = mp.mpf(10) ** -8, mp.mpf(10) ** -12
        sa, sb = slope(f, a, at_joint), slope(f, b, at_joint)
        log = (sa - sb) / (mp.log(a) - mp.log(b))
        where = "at the joint" if at_joint else "at time 0   "
        print(f"{name:24s} read {where}: slope {mp.nstr(sb, 9):>12s}, ln eps x {mp.nstr(log, 6)}")
        change = {"+3 (": -3, "-2 +": -3, "-3 +": 0}[name[:4]]
        assert abs(log - (change if at_joint else 0)) < 1e-5
