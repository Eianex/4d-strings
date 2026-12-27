# ruff: noqa: E501
r"""m_S from the hidden condensate with ITS OWN light matter, against the forces (task hidden-su3, question 3 before any vacuum).

SU(N) of level 1 with n fundamental pairs of mass m, scale at the string W = C0 (N/2) exp(-2 pi x / N) (hidden_condense_min.py):   W_np = C0 (N/2) exp(-2 pi x / N) (m / M_s)^(n/N) M_P^3.
If those pairs take their mass from K, m = c m_3/2, the gravitino mass solves  m_3/2 = F(x) (c m_3/2 / M_s)^(n/N),  F = m_3/2 of the pure group at the minimum with a constant W0 put by hand (or its runaway value), so
    m_3/2 = [F (c / M_s)^(n/N)]^(N/(N-n)),   exponent  exp(-2 pi x / (N - n)):   the group acts as SU(N - n) = SU(C_eff).
Then the forces are evaluated along m_S = m_3/2(x): nothing is left free but x and the masses of the heavy visible pairs (above a floor).  c = 1 is an assumption; c = 0.01 and 10 give the band.
Meson: <T Tbar> = M_P^2 / (N c) for n = 1 (see `meson`): the description fails if its root reaches M_s, and the group is then broken to SU(N - 1) at the string scale.
With the exact Z3 every term of W vanishes on class-0 vevs: W0 = 0, so the first columns are the values without it.  P = 1: every other hidden pair at M_s (upper bound); P = 0.03: size found at the zeros of 1AC4FB002B50.
Run: python FILE OUT.json
"""

import json
import sys
from math import log10, pi, sqrt

import high_scale_forces as f
import numpy as np
from hidden_condense_min import MP, single

XS = np.round(np.arange(3, 16.01, 0.1), 2)


def gravitino(x, n_c=3, n=1, c=1.0, w0=True, p=1.0):
    """m_3/2 in GeV for SU(n_c) with n pairs of mass c m_3/2; P: product of the hidden masses that come from W, power 1/N included."""
    g = single(x, 1, n_c)[1] * p / (1 if w0 else 4 * pi * x / n_c)
    return (g * (c / f.big(x)) ** (n / n_c)) ** (n_c / (n_c - n))


def meson(x, c=1.0, w0=False, n_c=3):
    """sqrt(<T Tbar>) / M_s for one pair of mass m = c W / M_P^2: F = 0 gives m <T Tbar> = W_np / N, so <T Tbar> = M_P^2 / (N c), whatever the coupling; W = W_np (1 + 4 pi x / N) with W0 by hand."""
    return MP / sqrt(n_c * c * (1 + 4 * pi * x / n_c if w0 else 1)) / f.big(x)


def error(groups, x, ms, light="Q", loops=1):
    """Least largest error of the three 1/alpha at this x and m_S."""
    i, j = int(np.argmin(abs(f.X - x))), log10(ms)
    if not f.LOGS[0] <= j <= f.LOGS[-1]:
        return None
    q = f.left(light, loops)[:, i]
    q = np.array([np.interp(j, f.LOGS, q[:, k]) for k in range(3)])
    n = f.normals(sorted({k for k, *_ in groups}))
    v = n @ q
    for k, c, z in groups:
        v = v - np.maximum(0, n @ f.beta(k)) * c * max(0.0, -np.log(z)) / 2 / pi
    return float(max(v.max(), 0))


def line(groups, **k):
    """Best point along m_S = m_3/2(x): (error, x, log10 m_S)."""
    out = []
    for x in XS:
        m = gravitino(x, **k)
        e = error(groups, x, m)
        if e is not None:
            out.append((round(e, 2), float(x), round(log10(m), 2)))
    return min(out) if out else None


def main(out):
    res, cs = {"note": __doc__, "curve": {}, "forces": {}}, f.contents()
    for x in (4, 5, 6, 7, 8, 9, 10, 11, 12):
        r = {}
        for lab, k in (("one pair, c = 1", {"w0": False}), ("one pair, c = 0.01", {"c": 0.01, "w0": False}), ("one pair, c = 10", {"c": 10.0, "w0": False}), ("one pair, c = 1, W0 by hand", {}), ("no pair, W0 by hand (R8750; forbidden)", {"n": 0})):
            m = gravitino(x, **k)
            r[lab] = round(log10(m), 2)
        r["sqrt(<T Tbar>) / M_s, c = 1: no W0, W0 by hand"] = [float(f"{meson(x, 1.0, w):.2g}") for w in (False, True)]
        res["curve"][str(x)] = r
        print(x, r)
    for key in ("3D9BBDB6B447", "1AC4FB002B50", "DC325ED092F7", "2F95BE78E13E", "B5D572C08D8E"):
        res["forces"][key] = {}
        for fl in (1e-2, 1e-3, 1e-4):
            g = f.groups(cs[key], "Q", fl)
            row = {"one pair, c = 1": line(g, w0=False), "c = 0.01": line(g, c=0.01, w0=False), "c = 10": line(g, c=10.0, w0=False), "c = 1, P = 0.03": line(g, w0=False, p=0.03), "c = 1, W0 by hand": line(g), "no pair, W0 by hand (R8750; forbidden)": line(g, n=0)}
            res["forces"][key][f"floor {fl:g}: [error, x, log10 m_S]"] = row
            print(key, fl, row, flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(sys.argv[1])
