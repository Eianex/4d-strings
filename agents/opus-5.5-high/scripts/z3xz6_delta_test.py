# ruff: noqa: E501
"""Tests of z3xz6_delta_fast.py and z3xz6_delta_model.py (task z3xz6-delta).

`fast TYPE N`     N random classes: Family.counts against zx.Model.net for the nine variants, with the
                  Green-Schwarz identity of each; Tables against direct enumeration.
`reduced`         the constants of the right side depend on 3 H^2, 3 H.S, 3 S^2 only modulo 6.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE MODE ...
"""

import sys
import time

import numpy as np
import z3xz6_delta_fast as fa
import z3xz6_delta_model as dm
import z3xz6_index as zx


def random_pair(rng, orb, two):
    while True:
        c, x = orb.digits(rng.choice(orb.code, 2))
        d = int(rng.integers(28))
        if (2 * c + 3 * two.rows[d]) @ orb.g @ x % 3 == 0 and orb.index(x):
            return c, d, x


def fast(number, count, *_):
    fr = dm.Frame(int(number))
    t0 = time.time()
    orb, two = fa.Orbits(fr), fa.TwoParts(fr)
    print(fr.name, fr.key, "orbits of h3", len(orb.reps), "outer", len(orb.outer), end=" ")
    print(len(two.rows), "order-2 parts,", round(time.time() - t0, 1), "s", flush=True)
    tab, rng = fa.Tables(orb, two), np.random.default_rng(1)
    v = np.random.default_rng(2).normal(size=(14, 2))
    worst = gs = 0.0
    t1 = 0.0
    for _ in range(int(count)):
        c, d, x = random_pair(rng, orb, two)
        t = time.time()
        f = fa.Family(tab, c, d, x)
        got = f.counts(lambda q: q @ v)
        t1 += time.time() - t
        for i in range(3):
            h, s = f.ambient(i)
            for k in range(3):
                m = dm.Model(fr, h, s, k)
                q, n = m.net()
                gs = max(gs, zx.gs(m.case, q, n))
                e = 6 * q @ tab.back @ v
                err = np.abs(n @ e - got[i, k]).max()
                worst = max(worst, err)
                if "-v" in sys.argv:
                    print(
                        i,
                        k,
                        f.lifts[i][0] @ fr.g @ f.s * 6,
                        err,
                        (n @ e)[0],
                        got[i, k][0],
                        zx.gs(m.case, q, n),
                    )
    print("fast minus direct", worst, "GS", gs, "ms per class", 1000 * t1 / int(count))
    assert worst < 1e-3 and gs < 1e-6


def reduced():
    rng = np.random.default_rng(0)
    for _ in range(60):
        ip = 2 * rng.integers(0, 60, 3)
        for k in range(3):
            a, b = zx.tables(*ip.tolist(), k), zx.tables(*(ip % 6).tolist(), k)
            assert all((a[g] == b[g]).all() for g in a)
    print("tables: period 6")


if __name__ == "__main__":
    {"fast": fast, "reduced": reduced}[sys.argv[1]](*sys.argv[2:])
