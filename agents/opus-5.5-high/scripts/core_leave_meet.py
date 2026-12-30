# ruff: noqa: E501, E741
r"""core-leave, part A: wound strings in the 10D closed string before any turn.  Do they meet fast enough to free 3 space directions and not 4?  (report core-leave.md, R13681 and R13682)

Published equations of arXiv:0908.0955: background (10), energy (11), numbers (12), (13), rate (18); d equal directions of size R = e^l, the other 9 - d still at the string size.
Two starts: 'half' = half of the energy in wound strings (a large fluctuation); 'heat' = the number of wound strings of the hot phase, equation (14), the rest in heavy strings without pressure.
Two rates for d > 3: 'spread' = the strings are anywhere (impact parameter averaged); 'typical' = straight strings that miss by half of the largest distance.
Imposed: d(phi)/dt = -1 at the start (as published), expansion speed 1/2 of the largest allowed.  Run: python core_leave_meet.py   (under one minute)
"""
import numpy as np
from scipy.integrate import solve_ivp

STRENGTH = (1e-6, 1e-4, 1e-2, .1, 1.)


def run(d, g2, l0, start, typical, speed=.5, share=.5):
    phi0, v = np.log(g2) - d * l0, speed / np.sqrt(d)
    E = 4 * np.pi**2 * np.exp(-phi0) * (1 - speed**2)
    W0 = share * E / (2 * d * np.exp(l0)) if start == "half" else np.sqrt(E / np.pi) / 12 * np.exp(-l0)
    K0 = (1 - share) * E * np.exp(l0) / (2 * d) if start == "half" else 0.

    def rate(phi, l):
        g = np.exp(phi + 2 * l) / 4                                       # pi/4 x kappa^2/V x (2R)^2 with kappa^2/V = e^phi / 4 pi
        if typical and d > 3:
            w2 = 8 * max(l, .05)                                          # quantum thickness squared, 4 log R^2
            g *= max(1., 2 * np.pi * np.exp(l) / np.sqrt(np.pi * w2))**(d - 3) * np.exp(-(np.pi * np.exp(l) / 2)**2 / w2)
        return g

    def f(t, y):
        phi, dp, l, dl, W, K = y
        r = rate(phi, l) * W * W
        return [dp, (dp * dp + d * dl * dl) / 2, dl, dp * dl + np.exp(phi) * 2 * (K * np.exp(-l) - W * np.exp(l)) / 8 / np.pi**2, -r, r * np.exp(2 * l)]
    stop, free = lambda t, y: y[3], lambda t, y: y[4] - .5
    stop.terminal = free.terminal = True
    stop.direction = -1
    s = solve_ivp(f, (0, 1e5), [phi0, -1, l0, v, W0, K0], rtol=1e-8, atol=1e-12, method="LSODA", events=[stop, free])
    end = "none" if W0 < .5 else "FREE" if len(s.t_events[1]) else "stops" if len(s.t_events[0]) else "frozen"
    return end, W0, s.y[4, -1], np.exp(s.y[2, -1]), rate(phi0, l0) * W0 / v


if __name__ == "__main__":
    print("FREE: fewer than half a wound string is left; stops: expansion turned back by them; frozen: they stay, no more meetings; none: less than half a string at the start")
    for l0 in (1., 2.):
        for start in ("half", "heat"):
            for typical in (False, True):
                print(f"\nR = {np.exp(l0):.1f}, start {start}, rate {'typical' if typical else 'spread'}   (end; wound at start -> end; meetings / expansion at the start)")
                for g2 in STRENGTH:
                    print(f"  g_s^2 {g2:6.0e}", *(f"| d={d} {r[0]:6s} {r[1]:7.1e} -> {r[2]:7.1e}; {r[4]:7.1e}" for d in (2, 3, 4) for r in [run(d, g2, l0, start, typical)]))
    print("\nleast g_s^2 that frees d directions, start 'half'.  With this start g_s^2 W obeys an equation without g_s, so the least strength is 2 x (g_s^2 W at the end)")
    for l0 in (.5, 1., 2., 3.):
        for speed in (.2, .5, .9):
            for share in (.1, .5, .9):
                m = [2e-4 * run(d, 1e-4, l0, "half", t, speed, share)[2] for d, t in ((2, False), (3, False), (4, False), (4, True))]
                print(f"  R {np.exp(l0):5.1f} speed {speed} share wound {share}: d=2 {m[0]:8.2g} | d=3 {m[1]:8.2g} | d=4 spread {m[2]:8.2g}, typical {m[3]:8.2g}")
