# ruff: noqa: E501, E741
r"""core-history: do wound strings meet and let go faster than space expands, for d = 1..9 open directions?  (report core-history.md, R15480-R15489)

Units alpha' = 1.  Published equations: background and constraint (10), (11), wound number (14), rate (18) of arXiv:0908.0955; rate bonus (16/9) E of the dense phase, same paper.
Strength: with the other directions one string length wide, 4D gravity gives kappa_4^2 = pi g_s^2 and the closed string with 24 + 12 has g^2 = 4 kappa_4^2, so g^2/4 pi = g_s^2 = 1/25.
Q = rate of meetings that let go, per wound string / expansion rate H.
'easy' = strings anywhere (averaged over the distance); 'straight' = classical straight strings at the root mean square distance: one factor per direction in which they can miss.
Imposed: d equal directions, the others still at size 1, shifted dilaton speed 1 at the dense start.  Run: python core_history.py  (a few seconds)
"""
from math import comb, exp, factorial, gamma, log, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import zeta

G2, TH = 1 / 25, 1 / ((2 + sqrt(2)) * pi)          # strength; limiting temperature of 24 + 12: 1/T = 2 pi (1 + 1/sqrt 2)
MASSLESS = 4032                                    # bosons of the 24 + 12 string in ten dimensions, as many fermions (type II: 128)


def rho_h(d, n=MASSLESS, t=TH):
    """energy density of massless radiation at the limiting temperature"""
    return n * 2 * factorial(d) * zeta(d + 1) / ((4 * pi)**(d / 2) * gamma(d / 2)) * (2 - .5**d) * t**(d + 1)


def miss(d, R):
    """factor per collision for straight strings, d - 3 directions in which they can miss, rms distance in a box of side 2 pi R"""
    w2 = 8 * max(log(R), .05)
    return (2 * pi * R / sqrt(pi * w2) * exp(-(2 * pi * R)**2 / 12 / w2))**max(d - 3, 0)


def rate(d, R, g2=G2):
    return g2 * R**(2 - d) / 4


def dense(d, g2=G2):
    E = 4 * pi**2 / g2                             # size 1, almost still
    W = sqrt(E / pi) / 12
    bare = rate(d, 1., g2) * W
    fastest, typical = 1 / sqrt(d), sqrt(TH * g2 / (8 * pi**2 * d))     # largest H allowed; thermal H
    return E, W, bare / fastest, bare * 16 * E / 9 / fastest, bare / typical, bare * 16 * E / 9 / typical


def dilute(d, R, s=.5):
    """one wound pair per direction, radiation at the limiting density; H with the dilaton moving (share s of its limit) and still"""
    q = rho_h(d) * (2 * pi)**(d - 2) * G2
    speed = sqrt(q / (1 - s * s))                  # shifted dilaton speed; > 1: outside the published equations
    moving, still = s * speed / sqrt(d), sqrt(q / d / (d - 1)) if d > 1 else float("nan")
    return speed, rate(d, R) / moving, rate(d, R) * miss(d, R) / moving, rate(d, R) / still, rate(d, R) * miss(d, R) / still


def still_history(d, R0, straight, W0=1.5, radiation=True, lmax=60., g2=G2, k=1.):
    """still dilaton: wound number at the end and ln R when it falls below 1/2, in Einstein gravity with radiation and wound strings"""
    c = (2 * pi)**(d - 2) * g2 / d / (d - 1)
    K0 = rho_h(d) * (2 * pi * R0)**d * R0 if radiation else 0.

    def f(l, y):
        R, W, K = exp(l), max(y[0], 0.), y[1]
        H = sqrt(c * (K / R + 2 * d * W * R) / (2 * pi * R)**d)
        x = k * rate(d, R, g2) * (miss(d, R) if straight else 1.) * W * W / H
        return [-x, 2 * d * x * R * R]

    def free(l, y):
        return y[0] - .5
    free.terminal = True
    s = solve_ivp(f, (log(R0), lmax), [W0, K0], rtol=1e-8, atol=1e-10, method="LSODA", events=free)
    return s.y[0, -1], s.t[-1] if len(s.t_events[0]) else float("inf")


def moving_history(d, R0, straight, W0=1.5, s=.5, g2=G2, k=1.):
    """moving dilaton: published equations from the limiting density on"""
    V, phi = (2 * pi * R0)**d, log(g2) - d * log(R0)
    E, K = rho_h(d) * V, (rho_h(d) * V - 2 * d * W0 * R0) * R0 / 2 / d
    p = sqrt(E * exp(phi) / 4 / pi**2 / (1 - s * s))
    if K < 0:
        return "no room", W0, R0

    def f(t, y):
        ph, dp, l, dl, W, K = y
        r = k * exp(ph + 2 * l) / 4 * (miss(d, exp(l)) if straight else 1.) * W * W
        return [dp, (dp * dp + d * dl * dl) / 2, dl, dp * dl + exp(ph) * 2 * (K * exp(-l) - W * exp(l)) / 8 / pi**2, -r, r * exp(2 * l)]
    def stop(t, y): return y[3]
    def free(t, y): return y[4] - .5
    stop.terminal = free.terminal = True
    stop.direction = -1
    z = solve_ivp(f, (0, 1e7), [phi, -p, log(R0), s * p / sqrt(d), W0, K], rtol=1e-8, atol=1e-12, method="LSODA", events=[stop, free])
    return "free" if len(z.t_events[1]) else "stops" if len(z.t_events[0]) else "frozen", z.y[4, -1], exp(z.y[2, -1])


if __name__ == "__main__":
    # controls
    assert abs(rho_h(3, 1, 1.) - pi**2 / 30 * 15 / 8) < 1e-12
    for d in (1, 3, 9):                            # no pressure: total growth ln R = ln[(1+s)/(1-s)]/sqrt d
        z = solve_ivp(lambda t, y, d=d: [(y[0]**2 + d * y[1]**2) / 2, y[0] * y[1], y[1]], (0, 1e7), [-1, .5 / sqrt(d), 0], rtol=1e-10, atol=1e-14)
        assert abs(z.y[2, -1] - log(3) / sqrt(d)) < 1e-5
    E, W = dense(3)[:2]
    print(f"strength 1/25; start at size 1: energy {E:.0f}, wound strings per direction and sense {W:.2f}")
    print("\nTABLE 1. Q = meetings that let go / expansion")
    print("     dense, H at its largest | dense, thermal H      | dilute R = 3: dilaton moving     | dilaton still         | dilute R = 10: moving | still")
    print("  d    bare      with bonus  |   bare    with bonus  | speed    easy     straight       | easy      straight    | easy      straight    | easy      straight")
    for d in range(1, 10):
        a, b, c = dense(d), dilute(d, 3.), dilute(d, 10.)
        print(f"  {d}  {a[2]:8.3f} {a[3]:10.1f}    | {a[4]:8.2f} {a[5]:9.0f}   | {b[0]:5.2f} {b[1]:9.2g} {b[2]:9.2g}      | {b[3]:9.2g} {b[4]:9.2g} | {c[1]:9.2g} {c[2]:9.2g} | {c[3]:9.2g} {c[4]:9.2g}")
    print("  growth of the still, easy ratio with size: R^((5-d)/2) with radiation, R^((3-d)/2) once wound strings weigh most")

    print("\nTABLE 2. strings followed to the end, 1.5 per direction and sense at the start; 'free' = fewer than 1/2 left")
    for R0 in (3., 10.):
        print(f"  R0 = {R0:.0f}")
        for d in range(1, 10):
            m = [moving_history(d, R0, x) for x in (False, True)]
            k = [still_history(d, R0, x) for x in (False, True)] if d > 1 else []
            print(f"   d={d} moving:", *(f"{x[0]:7s} W {x[1]:5.2f} R {x[2]:8.3g} |" for x in m), "still:", *(f"W {x[0]:5.2f} free at ln R {x[1]:5.1f} |" for x in k))
    print("\n  still dilaton, wound strings alone (no radiation), easy, R0 = 3:", *(f"d={d} W {x[0]:.2f} ln R {x[1]:.1f};" for d in range(2, 7) for x in [still_history(d, 3., False, radiation=False)]))

    print("\nTABLE 3. leaving the dense phase from size 1 (no pressure): size where radiation begins, or where fewer than 1/2 string is expected; share s of the largest H needed; ln of its probability")
    for d in range(1, 10):
        out = []
        for n, t in ((MASSLESS, TH), (128, 1 / (pi * sqrt(8)))):
            R = max(1., (E / rho_h(d, n, t))**(1 / d) / 2 / pi)
            R = min(R, max(1., 2 * W))
            s = np.tanh(sqrt(d) * log(R) / 2)
            out.append(f"R {R:5.2f} s {s:.2f} ln P {-E * s * s / t:8.0f}")
        thermal = sqrt(TH / 2 / E)
        print(f"   d={d}  24+12: {out[0]}  | type II: {out[1]}  | thermal s {thermal:.4f}, growth {100 * (((1 + thermal) / (1 - thermal))**(1 / sqrt(d)) - 1):.2f} %")

    print("\nTABLE 4. directions with no wound string at the start, if each count is Poisson with mean W: chance of n free directions out of nine")
    for g2 in (1 / 50, 1 / 25, 1 / 10, 1 / 5, .35, 1.):
        w = dense(3, g2)[1]
        p = exp(-w)
        P = [comb(9, n) * p**n * (1 - p)**(9 - n) for n in range(10)]
        print(f"   strength {g2:5.3f} W {w:4.2f} | " + " ".join(f"{x:5.3f}" for x in P) + f" | most likely {int(np.argmax(P))}")

    print("\nTABLE 5. least strength that frees d directions (easy rate; grid of factors 1.25 from 0.0001 to 100)")
    grid = [1e-4 * 1.25**i for i in range(62)]

    def least(d, R0, W0, s):
        """s = share of the largest H with the dilaton moving; None = dilaton still"""
        return next((g for g in grid if (still_history(d, R0, False, W0, g2=g)[0] < .501 if s is None else moving_history(d, R0, False, W0, s, g)[0] == "free")), float("inf"))
    for R0, W0, s in ((3., 1.5, .5), (10., 1.5, .5), (3., 1.5, .2), (3., 1.5, .9), (3., .8, .5), (3., 5., .5)):
        print(f"   R0 {R0:3.0f} W0 {W0} share {s}: moving", *(f"d={d} {least(d, R0, W0, s):7.2g}" for d in (1, 2, 3, 4)),
              "| still", *(f"d={d} {least(d, R0, W0, None):7.2g}" for d in (3, 4, 5)))
    print("   published rate divided by 2 pi (count by hand with g^2/(16 pi v) per crossing): moving", *(f"d={d} {moving_history(d, 3., False, k=1 / 2 / pi)[0]}" for d in (1, 2, 3, 4)),
          "| still ln R:", *(f"d={d} {still_history(d, 3., False, k=1 / 2 / pi)[1]:.1f}" for d in (2, 3, 4)))

    print("\nTABLE 6. still dilaton, ten-dimensional gravity: push on a direction = 1/4 - (its share of the wound energy)")
    print("   n equally wound directions:", *(f"n={n} {1 / 4 - 1 / n:+.3f}" for n in range(1, 10)), "| a free direction +0.250")
