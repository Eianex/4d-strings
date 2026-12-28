# ruff: noqa: E501, E731, E741
"""Does (1 - 2 s) mu = t need E8 x E8, or D = 4?  (task origin-9, first step)

Lattice part: lambda = electric charge minus colour part.  If every state has whole lambda-charge, Z(tau, z) is periodic under z -> z + lambda, and the S transformation turns that
into invariance of the spectrum under p -> p + lambda.  Acting on the gauge bosons (right side unchanged) level matching gives lambda^2 / 2 integral.  No lattice, D or twist is used.
With levels k3, k2:  lambda^2 = L = k_Y/2 + k2/2 + 2 k3/3.
Anomaly part (t = class of W, N_g families, one Hu Hd pair, Yukawas Q u Hu, Q d Hd, L e Hd, one universal axion).
Run: python FILE
"""
import itertools

import sympy as sp


def relation(extra=()):
    """A2 + AY = (k2 + kY)/k3 A3 with classes eliminated: returns the linear form in (mu, t)."""
    q, l, hu, hd, t, N, k3, k2, kY, mu = sp.symbols("q l hu hd t N k3 k2 kY mu")
    u, d, e = t - q - hu, t - q - hd, t - l - hd
    f = lambda r: r - t / 2  # fermion class
    H = sp.Rational(1, 2)
    A3 = N * H * (2 * f(q) + f(u) + f(d)) + 3 * t / 2
    A2 = N * H * (3 * f(q) + f(l)) + H * (f(hu) + f(hd)) + 2 * t / 2
    Y2 = lambda m, y: m * sp.Rational(*y) ** 2
    AY = N * (Y2(6, (1, 6)) * f(q) + Y2(3, (2, 3)) * f(u) + Y2(3, (1, 3)) * f(d) + Y2(2, (1, 2)) * f(l) + Y2(1, (1, 1)) * f(e)) + Y2(2, (1, 2)) * (f(hu) + f(hd))
    # AY is the sum of Y^2; the level of Y in the same normalisation (1/2 per doublet) is kY/... : k_Y = 2 Y^2 gives ratio AY : A2 = kY : k2
    w = sp.expand((A2 + AY - (k2 + kY) / k3 * A3).subs(hd, mu - hu))
    assert not (w.free_symbols & {q, l, hu, hd})
    L = sp.symbols("L")
    w = sp.expand(w.subs(kY, 2 * L - k2 - sp.Rational(4, 3) * k3))
    return sp.factor(sp.expand(w * -3 * k3)), (N, k3, L, mu, t)


def allowed(k3, k2, L, n=4, t=2):
    """All classes mod n (W of class t) with the Yukawas and universal anomalies 2 A_i = k_i a: values of mu that are left."""
    out = set()
    for q, l, hu, mu in itertools.product(range(n), repeat=4):
        hd = (mu - hu) % n
        u, d = t - q - hu, t - q - hd
        a3 = 3 * (2 * q + u + d - 2 * t) + 3 * t
        a2 = 3 * (3 * q + l - 2 * t) + (mu - t) + 2 * t
        if any((a3 - k3 * a) % n == 0 and (a2 - k2 * a) % n == 0 for a in range(n)) and ((3 * L - 5 * k3) * mu - (3 * L - 2 * k3) * t) % n == 0:
            out.add(mu)
    return sorted(out)


if __name__ == "__main__":
    r, (N, k3, L, mu, t) = relation()
    print("0 =", r)
    print("three families:", sp.factor(r.subs(N, 3)))
    for a, b in ((1, 1), (2, 2), (2, 1), (3, 3), (3, 1)):
        for x in (2, 4, 6, 8):
            ky = sp.Rational(2) * x - b - sp.Rational(4, 3) * a
            if ky > 0:
                print(f"k3 = {a}, k2 = {b}, L = {x}, k_Y = {ky}: mu classes left by W -> -W (N = 4, t = 2; mu = 2 means a mass term is allowed): {allowed(a, b, x)}")
