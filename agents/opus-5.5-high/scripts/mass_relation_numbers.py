# ruff: noqa: E501, E741
r"""Numbers to compare with experiment from the relation of mass_relation.py  (task mass-relation, step 5)

a  for k_Y = 5/3: alpha_3(M_Z) that the relation asks, for every mu and m_S, and its width;
b  for each k_Y: common gaugino mass that the relation asks;  width of that mass at k_Y = 5/3;
c  the family relations of the kind Y_ij Y_kl = Y_il Y_kj, which need no string: V_us V_cb / V_ub, the same for neutrinos, and the lightest neutrino.  Inputs: arXiv:2007.14792 (oscillations) and CKM rounded.
Run: python FILE OUT.json
"""
import json
import sys

import mass_relation as m
import numpy as np
from scipy.optimize import brentq

A3 = m.G0[2]**2 / 4 / np.pi


def alpha3(k, mu, ms, mf, x=20., tb=2., thr=(0, 0, 0), dm=(0, 0, 0)):
    return A3 + brentq(lambda d: m.ratio(*m.at(mu, ms, mf, x, tb, da3=d, dm=dm), thr) - k, -.045, .08)


def gaugino(k, mu, ms, x=20., tb=2., thr=(0, 0, 0), **kw):
    f = lambda l: m.ratio(*m.at(mu, ms, 10**l, x, tb, **kw), thr) - k             # noqa: E731
    lo, hi = 1., np.log10(ms)
    return float(10**brentq(f, lo, hi, xtol=1e-3)) if f(lo) * f(hi) < 0 else None


def draws(fun, coef, n=200, seed=0):
    """2.5, 16, 50, 84, 97.5 % of fun(c, x, tan beta, threshold, da3, quark masses), same errors as mass_relation.spread."""
    r, s, v = np.random.default_rng(seed), np.log(coef), []
    for _ in range(n):
        c = r.uniform(-s, s, (3, 3)).sum(1)
        v.append(fun(float(np.exp(r.uniform(-s, s))), r.uniform(10, 30), 10**r.uniform(0, 1), r.normal(size=3) * .15, r.normal() * 1e-3, (r.normal() * .19 - c[0], r.normal() * .11 - c[1], -c[2])))
    bad = sum(z is None for z in v)
    return [float(f"{z:.3g}") for z in np.percentile([z for z in v if z is not None], (2.5, 16, 50, 84, 97.5))] + ([f"{bad} without solution"] if bad else [])


if __name__ == "__main__":
    out = {"alpha_3 used": round(A3, 4), "a: alpha_3 at k_Y = 5/3, gauginos 3 TeV": {}, "b: gaugino mass (GeV) at mu = 94 GeV and mu = m_S": {}}
    for ms in (1e6, 1e8, 1e10, 1e12):
        out["a: alpha_3 at k_Y = 5/3, gauginos 3 TeV"][f"m_S = {ms:.0e}"] = {f"mu = {mu:.0e}": round(float(alpha3(5 / 3, mu, ms, 3e3)), 4) for mu in (94., 1e3, 1e6, ms)}
    for k in (7 / 5, 67 / 45, 1.55, 5 / 3, 31 / 15, 3.):
        out["b: gaugino mass (GeV) at mu = 94 GeV and mu = m_S"][f"{k:.3f}"] = {f"m_S = {ms:.0e}": [z and float(f"{z:.2g}") for z in (gaugino(k, 94., ms), gaugino(k, ms, ms))] for ms in (1e8, 1e9, 1e10, 1e11)}
    for nm, c in (("exact coefficients", 1.), ("factor 3 in the light terms", 3.)):
        out["a: width, mu = 1 TeV, m_S = 1e10, " + nm] = draws(lambda q, x, tb, thr, da, dm: float(alpha3(5 / 3, 1e3 * q, 1e10, 3e3, x, tb, thr, dm)), c)
        for k in (5 / 3, 67 / 45):
            out[f"b: width of the gaugino mass, k_Y = {k:.3f}, mu = 1 TeV, m_S = 1e10, " + nm] = draws(lambda q, x, tb, thr, da, dm, k=k: gaugino(k, 1e3 * q, 1e10, x, tb, thr, da3=da, dm=dm), c)
    s12, s23, s13, d21, d31 = .310**.5, .57**.5, .0224**.5, 7.39e-5, 2.5e-3
    out["c"] = {"V_us V_cb / V_ub (1 asked)": round(.225 * .0418 / .0037, 2), "s12 s23 / s13 (1 asked)": round(s12 * s23 / s13, 2), "(m2 / m3) / s23^2 (1 asked)": round((d21 / d31)**.5 / s23**2, 2),
                "m1 (eV) from s13^2 m3 and s12^2 m2": [round(s13**2 * d31**.5, 4), round(s12**2 * d21**.5, 4)]}
    print(json.dumps(out, indent=1))
    json.dump(out, open(sys.argv[1], "w"), indent=0)
