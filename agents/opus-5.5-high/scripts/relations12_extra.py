# ruff: noqa: E501, E741
r"""Two numbers asked after the declared run (not reserved tests): relations-12.

a) lambda at the string scale with the pole mass of the top from cross sections, 172.1 +- 0.6 GeV.
b) One new heavy quark pair with a Yukawa coupling y' to the Higgs from 1 TeV (one loop for y', same form as the top, no gauge effect of the pair): y' that gives y_t = g2 at the string scale, and lambda there.
Run: python FILE
"""
import numpy as np
from e6_high_scale import L, sm_rhs, standard
from relations12_scales import C, at_gravity, error, p2
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

if __name__ == "__main__":
    v, _, d = error(lambda **c: at_gravity(**c)[4])
    d["mt"] *= .6 / .27
    m = at_gravity(**(C | {"mt": 172.1}))[4]
    print("lambda, cross-section top mass:", m, "error", np.sqrt(sum(x * x for x in d.values())), "sigmas", m / np.sqrt(sum(x * x for x in d.values())), " direct:", p2()["sigmas"])

    def up(q, M=5.27e17 * .5154):
        def f(t, z):
            r = np.array(sm_rhs(t, z[:5]))
            y, l, p = z[3], z[4], z[5]
            r[3] += y * L * 3 * p * p
            r[4] += L * (12 * l * p * p - 6 * p**4)
            return np.r_[r, p * L * (4.5 * p * p + 3 * y * y - 8 * z[2]**2 - 9 / 4 * z[1]**2 - 17 / 20 * z[0]**2)]
        stop = lambda t, z: min(2. - abs(z[4]), 3 - z[3])  # noqa: E731
        stop.terminal = True
        return solve_ivp(f, (np.log(1e3), np.log(M)), np.r_[standard(**C)(np.log(1e3)), q], rtol=1e-8, atol=1e-10, events=stop)
    for q in (0., .3, .5, .7):
        r = up(q)
        print("y'(1 TeV)", q, " reached 10^", round(r.t[-1] / np.log(10), 2), " y_t/g2", r.y[3, -1] / r.y[1, -1], " lambda", r.y[4, -1])
    try:
        q = brentq(lambda q: (lambda r: r.y[3, -1] / r.y[1, -1] - 1)(up(q)), 0, .8)
        r = up(q)
        print("y_t = g2 for y'(1 TeV) =", q, "lambda", r.y[4, -1], "at 10^", r.t[-1] / np.log(10))
    except ValueError as e:
        print("no solution", e)
