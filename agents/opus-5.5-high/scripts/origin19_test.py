# ruff: noqa: E501
"""Focused checks of the task origin-19.   Run: python -m pytest -o addopts= -q FILE   (about a minute)"""
from fractions import Fraction as Fr

import numpy as np
from origin18_masses import A8, Golay, func
from origin19_count import bound
from origin19_half import SHIFT
from origin19_half_energy import String
from origin19_half_fall import cubics
from origin19_half_scalars import fermion_charge
from origin19_half_spectrum import anomalies, spectrum
from origin19_road import (
    AL,
    FAC,
    RHO,
    WL,
    Z3,
    Node,
    blocks,
    cell,
    far_period,
    grid,
    modulus,
    plane,
    ratio,
    su39,
    su99,
    thetas,
    vectors,
)

A1 = [[0] * 8, [0, 0, 0, 0, 0, 0, 0, -2]]
LINES = {0: (A1, [[0] * 8, [0, 0, 0, 1, -1, 0, -1, -1]]), 1: (A1, [[0, 0, 0, 0, 0, 0, -1, -1]] * 2)}
BEST = np.array([-.8361, -.5007, -.1438, -.5001])


def half(k):
    return np.array([SHIFT["7/8"]] * 2), [np.array(a) / 2 for a in LINES[k]]


def test_odd_orders_have_tachyons_by_counting():
    assert all(bound(M)[0] > Fr(-1, 4) for M in (5, 7, 9, 21, 25, 27))
    assert not any(bound(M)[0] > Fr(-1, 4) for M in (3, 4, 8, 12))


def test_twisted_two_point_function_at_the_two_known_points():
    z, tau = np.array([.21 + .17j, -.12 + .4j]), .13 + 1.07j
    for S, left in ((A8(), su99), (Golay(), su39)):
        tot = 0
        for a in range(3):
            for b in range(3):
                T, U, co = blocks(z + a * tau + b, tau)
                assert blocks.err < 1e-10                              # two equations, one unknown
                t = thetas(T)
                r = [np.conj(sum(co[i] * t[k][i] for i in range(3))) for k in (0, 1)]
                x = left(t)
                tot = tot + U * (x[0] * r[0] + 2 * x[1] * r[1]) / tau.imag**3 / 3
        F = func(S, [s for s in S.scalars if s[0] == (1, 1, -1)][:1], z, tau)[:, 0]
        assert np.abs(tot / F - 1).max() < 1e-7


def quotient(z, tau):
    p = plane(AL, WL, z[:, None] * RHO, tau, Z3, Z3)
    return p[1] / p[0]


def test_inversion_of_the_theta_quotient_at_a_cusp():
    """Bug found by Astra (R2424): at large height the old formula passed an absolute control and failed by order one in relative terms.  The heights of the registered tables (3.4 at most) were not affected."""
    s = quotient(cell(.25 + 6j, .2)[0] + 1, .25 + 6j)
    old = np.abs(ratio(far_period(s)) - s)
    assert old.max() < 1e-5 and (old / np.abs(s)).max() > .1
    assert modulus(s)[1].max() < 1e-12
    tau = max((t for t, _ in grid(5, 3.4, 7)), key=lambda t: t.imag)
    s = np.concatenate([quotient(cell(tau, .2)[0] + a * tau + b, tau) for a in range(3) for b in range(3)])
    assert np.abs(ratio(far_period(s)) / s - 1).max() < 1e-7 and modulus(s)[1].max() < 1e-10


def test_mass_integrand_is_modular_away_from_the_special_points():
    P = [vectors("nine", .3, np.pi / 6), vectors("size", .6, np.pi / 3)]
    tau = .23 + 1.05j
    a, b = ([N.value(*p) * FAC for p in P] for N in (Node(tau), Node(-1 / tau)))
    assert np.abs(np.array(a) - b).max() < .01
    assert a[0].real < -5 and a[1].real > 50


def test_half_turn_strings():
    for k, n, h in ((0, 64, 64), (1, 48, 48)):
        V, A = half(k)
        o, c, s = spectrum(V, A)
        assert (o["untwisted"], o["g"], o["h"]) == (n, [64] * 4, (h, h)) and abs(min(o["g below"]) - 1.75) < 1e-9
        t1, t3, rel = anomalies(c, s)
        assert t1 < 1e-9 and t3 > 1 and rel < 1e-9
        assert cubics(V, A, BEST) == ((96, 16, 92), (288, 54, 60))[k]
        assert set(o["h, energy -1/2: phase P.V - V^2 (removed if 1/4)"]) == {.25}


def test_half_turn_modular_invariance():
    S, t = String(*half(1)), .13 + 1.07j
    for f in (S.zg, lambda y: S.zh(BEST, y)):
        assert abs(f(t + 1) / f(t) - 1) < 1e-6 and abs(f(-1 / t) * abs(t)**6 / f(t) - 1) < 1e-6
    assert abs(fermion_charge(6j) + 1j) < 1e-6                         # vectors 4, spinors: -4i/4
