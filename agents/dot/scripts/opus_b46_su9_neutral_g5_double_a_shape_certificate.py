"""Enclose AA rational-collar Q=-J0-J1 and J1 by elliptic periods."""

from itertools import permutations
from multiprocessing import Pool

import opus_b46_su9_neutral_g5_crossed_shape_norms as src
import sympy as sp
from flint import arb
from opus_b46_su9_neutral_g5_four_cauchy_limit import log_square_primitive

ONE = src.ONE
THIRD = src.THIRD
PI = src.PI


def polys(t, c):
    return -2 * t * c * c + 2 * t * c + t + c * c + 2 * c - 2, 2 * t * t - t * c * c - t + 2 * c * c


def density(which, u, v):
    rmax, dang, _, t, c = src.chart(which, u, v)
    K, KC = t.elliptic_k(), c.elliptic_k()
    K1, KC1 = (1 - t).elliptic_k(), (1 - c).elliptic_k()
    E, EC = t.elliptic_e(), c.elliptic_e()
    E1, EC1 = (1 - t).elliptic_e(), (1 - c).elliptic_e()
    G = 4 * (K * KC1 + KC * K1)
    M = 4 * ((K - E) * KC1 + E1 * KC)
    Mc = 4 * ((KC - EC) * K1 + EC1 * K)
    a, b = polys(t, c)
    aa, bb = polys(c, t)
    g = G * G
    d = (1 - t + t * t) * (1 - c + c * c)
    s = 1 + t * c + (1 - t) * (1 - c)
    jac = (
        6
        * dang
        * src.powr(rmax, THIRD)
        * src.powr((1 - t) * (1 - c), -5 * ONE / 6)
        / s.sqrt(analytic=True)
    )
    return 4 * d * g * jac, (G * (a * M + aa * Mc) - g * (b + bb)) * jac / 2


def majorant(which, u, v):
    rmax, dang, _, t, c = src.chart(which, u, v)
    q = max(arb(0), t.real.upper(), c.real.upper())
    if not q < 1 or not rmax.real > 0:
        return None
    if not all(z.real.lower() + z.imag.abs_lower() > 0 for z in (t, c)):
        return None
    s = 1 + t * c + (1 - t) * (1 - c)
    if not s.real.lower() > 0:
        return None
    T = max(abs(t).upper(), abs(c).upper())
    m = min(abs(t).lower(), abs(c).lower())
    if not m > 0:
        return None
    b = 1 - q
    K = PI / (2 * b.sqrt())
    K1 = 5 + 2 * max(arb(0), -m.log().lower())
    E = PI * (1 + T).sqrt() / 2
    E1 = PI * (2 + T).sqrt() / 2
    G = 8 * K * K1
    M = 4 * ((K + E) * K1 + E1 * K)
    aa = 2 * T**3 + 3 * T * T + 3 * T + 2
    bb = T**3 + 4 * T * T + T
    h = max(4 * (1 + T + T * T) ** 2 * G * G, aa * M * G + bb * G * G)
    return (
        6 * dang * abs(rmax).upper() ** THIRD * b ** (-5 * THIRD) * h / s.real.lower().sqrt()
    ).upper()


def tail(radial):
    r = ONE / 2**15
    # K<=2, E<=2, E(1-t)<=3, K(1-t)<=5+2 log(1/r)
    # imply G<=16(5+2 log), |M|<=16(7+2 log).
    assert 4 * (1 + r + r * r) ** 2 * 16**2 < 3000
    assert (2 * r**3 + 3 * r * r + 3 * r + 2 + r**3 + 4 * r * r + r) * 16**2 < 3000
    eps = ONE / 2 ** (3 * radial)
    wedge = PI / (3 * 2**16)
    assert 2 * (wedge / 2).sin() < r
    H = 3000 * (1 - r) ** (-5 * THIRD)
    giant = (
        H
        * (
            2 * PI * log_square_primitive(eps, (ONE * 7, ONE * 2))
            + wedge * log_square_primitive(r, (ONE * 7, ONE * 2))
        )
    ).upper()

    # Small t: K-E has a factor t. In the Legendre representation this
    # caps M by 25, rather than a logarithm. r log(1/r) is increasing here.
    log_weight = 5 - 2 * r.log()
    assert 4 * (2 * r * log_weight + 6) < 25
    assert 2 * r**3 + 3 * r * r + 3 * r + 2 < 3
    assert r**3 + 4 * r * r + r < 2 * r
    assert 512 * r * log_weight < 1

    def log_mass(q):
        return 3 * q**THIRD * (11 - 2 * q.log())

    odd = (1201 * (1 - r) ** (-5 * THIRD) * (2 * PI * log_mass(eps) + wedge * log_mass(r))).upper()
    return giant, odd


def check_fold_polynomials():
    t, c = sp.symbols("t c")
    z, zz = (0, 1, t), (0, 1, c)
    aa = bb = 0
    for i, j, k in permutations(range(3)):
        d, e = z[j] - z[i], z[k] - z[i]
        p = (2 * d - e) * (zz[j] - zz[i]) * (zz[k] - zz[i])
        aa += p
        bb += z[j] * p
    a, b = polys(t, c)
    assert sp.expand(a - aa) == sp.expand(b - bb) == 0


def check_majorant_constants():
    # For |arg(z)|<3*pi/4 use the chord bound for a+b*z, a,b>=0.
    # Split the resulting real K(1-|z|) defining integral at cos(theta)=1/sqrt(2).
    s = (3 * PI / 8).cos().sqrt()
    assert (arb(2).sqrt() * (1 + arb(2).sqrt()).log() + PI / (2 * arb(2).sqrt())) / s < 5
    assert arb(2).sqrt() / (2 * s) < 2


def worker(job):
    which, index = job
    radial = 16
    src.density = density
    src.majorant = majorant
    old = src.shells

    def shell(n, d):
        return old(radial, 3) if n == 12 else old(n, d)

    src.shells = shell
    try:
        return src.tile((which, index))
    finally:
        src.shells = old


def integrate():
    check_fold_polynomials()
    check_majorant_constants()
    cap, odd = tail(16)
    print("AA caps for Q and J1", cap, odd, flush=True)
    jobs = list((i, j) for j in range(48) for i in (0, 1))
    out = [arb(0), arb(0)]
    count = 0
    with Pool(5) as pool:
        for i, (n, bb) in enumerate(pool.imap_unordered(worker, jobs), 1):
            count += n
            for k, (m, r, e) in enumerate(bb):
                out[k] += arb(m, r) * arb(10) ** e
            if i % 12 == 0:
                print(i, "cells", count, *out, flush=True)
    box = (out[0] + arb(0).union(cap), out[1] + arb(0, odd))
    assert count == 47392
    for lo, m, hi in zip((43513, -2411), box, (49011, -2355), strict=True):
        assert lo < m < hi, (lo, m, hi)
    print("AA certified Q=-J0-J1, J1", *box, flush=True)
    return box


if __name__ == "__main__":
    integrate()
