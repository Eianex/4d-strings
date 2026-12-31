# ruff: noqa: E501, E701, E702, E731, E741, UP031, B023
r"""BUILD-brane3, step 5: which strengths do whole fluxes give on the six-torus that keeps the turn of a third?  (R17927)

Only Omega and its conjugate survive the turn. Omega = dz1 dz2 dz3, z = x + w y, is a + w b with a, b whole; |int a b| gives the charge.
F = f1 a + f2 b, H = h1 a + h2 b; the equation of the dilaton gives tau = conj(f / h) up to the orientation, f = f1 + f2 w' and so on.
"""

import itertools

import numpy as np

w = np.exp(2j * np.pi / 3)


def omega_parts():
    """Coefficients of dx or dy in each plane: Omega = product (dx + w dy) = a + w b."""
    a, b = {}, {}
    for s in itertools.product((0, 1), repeat=3):
        c = w ** sum(s)
        y = round(c.imag / w.imag)
        b[s], a[s] = y, round((c - y * w).real)
    return a, b


def pair(a, b):
    """int a ^ b with int dx1 dy1 dx2 dy2 dx3 dy3 = 1."""
    tot = 0
    for s in a:
        t = tuple(1 - k for k in s)
        idx = [2 * i + s[i] for i in range(3)] + [2 * i + t[i] for i in range(3)]
        tot += a[s] * b[t] * round(np.linalg.det(np.eye(6)[idx]))
    return tot


if __name__ == "__main__":
    n = abs(pair(*omega_parts()))
    print("int a ^ b = %d: three-brane charge of the fluxes = %d x (f1 h2 - f2 h1)" % (n, n))
    for step, name in ((1, "all whole fluxes"), (2, "even fluxes only")):
        best = {}
        for h1, h2, f1, f2 in itertools.product(range(-12 * step, 12 * step + 1, step), repeat=4):
            det = abs(f1 * h2 - f2 * h1)
            nh = h1 * h1 - h1 * h2 + h2 * h2
            if det and nh and n * det <= 32:
                best[round(np.sqrt(3) / 2 * det / nh, 4)] = det
        print("%s, charge at most 32: largest Im tau = 1/g_s = %.3f" % (name, max(best)))
    for x, d, what in ((20.0, 3, "turn of a third"), (27.2, 9, "order 27")):
        print("%s: X = %.1f needs 1/g_s = %.0f, a determinant of at least %.0f and charge %.0f" % (what, x, d * x, d * x / 0.866, n * d * x / 0.866))
