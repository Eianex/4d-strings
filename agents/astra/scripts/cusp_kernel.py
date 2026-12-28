"""Denominator-free in the quadratic moment: compare with the pinned kernel."""

import numpy as np


def simple(z, tau, r):
    def XY(z):
        return r.plane(r.AL, r.WL, z[:, None] * r.RHO, tau, r.Z3, r.Z3)[:2]

    X, Y = XY(z)
    P, R = XY(2 * z)
    T = r.modulus(Y / X)[0]
    (A, a, _), (B, b, _) = r.thetas(T)
    H = X / A
    g = (P * b - R * a) / (A * b - B * a)
    w = (R * A - P * B) / (A * b - B * a)
    f = 1 / r.theta1(z, tau) ** 2 / complex(r.ve.eta(tau)) ** 12 / 3

    def theta(x):
        return r.th1x(0.5, -1, x, tau, 0, 0) ** 4

    u = f * theta(2 * z / 3) * H
    v = f * theta(z / 3) / H
    return np.array([u + 2 * v * g * g, 4 * v * g * w, v * w * w])


if __name__ == "__main__":
    import astra_ref19 as r

    for tau in [0.21 + 1.23j, 0.125 + 3j]:
        z = np.array(
            [0.21 + 0.12j, 0.14 + 0.55j]
            + [0.19 + 0.23j + a * tau + b for a in range(-1, 2) for b in (-1, 0, 1)]
        )
        a = simple(z, tau, r)
        b = np.array(r.blocks(z, tau)[2])
        print(np.max(abs(a / b - 1), axis=1), a[:, 0] / b[:, 0])
