# ruff: noqa: E501
"""core-kills: what the window of M1 (551D40AD725A, field 104.0 on) predicts and what kills it  (report core-kills.md, R13940 to R13959)

window of m_S: core-protonmix @ 3d748344 (R13880 to R13889), floor 1.5e7 (0.8e7 to 2.6e7), ceiling 1.0e8 (0.5e8 to 2e8) GeV, gauginos 3 TeV, tan(beta) = 1; floors at other gaugino masses copied from its core_protonmix.txt
gluino  : lifetime, formula (63) and figure 5 of hep-ph/0506214, times the loss of phase space for a heavy daughter; m_S read back from a measured lifetime
proton  : lifetimes over the window, part of the window Hyper-Kamiokande covers, ratio e eta / e pi0
higgs   : ceiling against gaugino mass, top mass, alpha_3, Higgs mass (gap of core_m1scale.py); top mass that would close the window
forces  : miss of the three forces against the gaugino mass, stored draws of core_dpair.json (running of core_review104.py)
axion   : order of magnitude only
Run: WORK=<folder of core_dpair.json> PYTHONPATH=../../../src:. python core_kills.py gluino | proton | higgs | forces P1+0.05 | axion      (each about a minute or less)
"""
import sys

import numpy as np

LOW, HIGH = (.8e7, 1.5e7, 2.6e7), (.5e8, 1e8, 2e8)
FLOOR = {3e3: 1.5e7, 1e5: 7.9e7, 1e6: 2.4e8, 1e8: 2.2e9}               # P1 + 0.05, d = 0.01, medians of core_protonmix.txt


def life(ms, m, n=.7, r=0.):
    """seconds; n of figure 5 for a gluino of 2 TeV at m_S from 1e7 to 1e8 (0.68 to 0.73); r = daughter mass / gluino mass, massless quarks, one daughter"""
    x = r * r
    f = 1 - 8 * x + 8 * x**3 - x**4 - (12 * x * x * np.log(x) if x else 0)
    return 4 / n * (ms / 1e9)**4 * (1e3 / m)**5 / f


def gluino():
    print("control, their text: 1 TeV at m_S = 1e9 and N = 1:", life(1e9, 1e3, 1.), "s")
    for m in (1e3, 2.3e3, 3e3, 3.4e3, 5e3, 1e4, 1e5):
        t = [life(s, m) for s in (LOW[0], LOW[1], HIGH[1], HIGH[2])]
        print(f"gluino {m / 1e3:g} TeV | lifetime in s at m_S = 0.8e7, 1.5e7, 1e8, 2e8:", " ".join(f"{x:.1e}" for x in t), "| c tau in m", " ".join(f"{3e8 * x:.1e}" for x in t))
    print("factor on the lifetime for a daughter of 0.2, 0.4, 0.6, 0.8 of the gluino mass:", [round(float(life(1e8, 3e3, r=r) / life(1e8, 3e3)), 1) for r in (.2, .4, .6, .8)])
    print("m_S from a lifetime: m_S goes as (tau m^5)^(1/4); an error of 2 in tau is", round(2**.25, 2), "in m_S, of 10 per cent in the mass", round(1.1**1.25, 2))
    for m in (2.3e3, 3e3, 1e4):
        print(f"   gluino {m / 1e3:g} TeV with c tau under 0.1 mm means m_S under", f"{1e9 * (1e-4 / 3e8 * .7 / 4 * (m / 1e3)**5)**.25:.1e} GeV")

    for m in (2.3e3, 3e3, 1e4):                                         # floor and gluino width both go as 1 / m_S^4: m_S drops out
        f = LOW[1] * (m / 3e3)**.5
        print(f"   gluino {m / 1e3:g} TeV: lifetime where p -> e pi0 is at today's limit {life(f, m):.1e} s (floor from 0.8e7 to 2.6e7: {life(f * .8 / 1.5, m):.1e} to {life(f * 2.6 / 1.5, m):.1e}), at the reach of Hyper-Kamiokande {life(f, m) * 7.8 / 2.4:.1e} s")


def proton():
    lim, hk = {"e pi0": 2.4e34, "nu K": 5.9e33, "e eta": 1.4e34}, {"e pi0": 7.8e34, "nu K": 3.2e34, "e eta": 4.3e34}
    for f, c in ((LOW[1], HIGH[1]), (LOW[0], HIGH[2]), (LOW[2], HIGH[0])):
        print(f"floor {f:.1e} ceiling {c:.1e} | longest life / limit {(c / f)**4:.2g} | e pi0 to {lim['e pi0'] * (c / f)**4:.1e} y, nu K to {lim['nu K'] * (c / f)**4:.1e} y",
              "| Hyper-Kamiokande sees m_S up to", {k: f"{f * (hk[k] / lim[k])**.25:.2g}" for k in lim}, "| part of the window in log", {k: round(float(np.log(hk[k] / lim[k]) / 4 / np.log(c / f)), 2) for k in lim})
    ps = ((1 - (.547862 / .938272)**2) / (1 - (.134977 / .938272)**2))**2
    print("e eta / e pi0, phase space", round(ps, 3), "| one hand (gluino loop on u u d e)", round((.113 / .134)**2 * ps, 2), "| mixed hands (gauge boson)", round((.006 / .131)**2 * ps, 4), "(W0 of arXiv:1705.01338)")


def higgs():
    import core_m1scale as h
    from scipy.optimize import brentq

    def top(mf, mt=172.60, a3=.1180, mh=125.13):
        def f(t):
            return h.gap(10**t, mf, mh, 1., mt, a3)
        g = np.arange(max(5.6, np.log10(mf) + .1), 11.5, .4)
        v = [f(t) for t in g]
        return next((10**brentq(f, g[i - 1], g[i], xtol=.004) for i in range(1, len(g)) if v[i] < 0 < v[i - 1]), None)
    for mf in (1e3, 3e3, 1e4, 1e5, 1e6):
        print(f"gauginos {mf:.0e} | ceiling {top(mf):.2e}", f"| floor by the square root of the gaugino mass {LOW[1] * (mf / 3e3)**.5:.1e}, computed {FLOOR.get(mf, 0):.1e}", flush=True)
    c = np.log10(top(3e3))
    print("slopes at 3 TeV, log10 of the ceiling: per GeV of top", round((np.log10(top(3e3, mt=173.1)) - c) / .5, 2), "| per 0.001 of alpha_3", round((np.log10(top(3e3, a3=.1190)) - c), 2), "| per GeV of Higgs", round((np.log10(top(3e3, mh=125.63)) - c) / .5, 2))
    for f in LOW:
        print(f"top mass at which the ceiling (tan beta 1, no mixing, 3 TeV) falls to {f:.1e}:", *(f"alpha_3 {a}: {brentq(lambda m, a=a, f=f: h.gap(f, 3e3, 125.13, 1., m, a), 170, 180, xtol=.01):.2f} GeV" for a in (.1171, .1180, .1189)), flush=True)


def forces(tag="P1+0.05"):
    import core_review104 as r
    r.running(tag, "5e7,1e3 5e7,3e3 5e7,1e4 2e8,1e5 5e8,1e6")


def axion():
    for x in (20., 23., 25.):
        f = 2.435e18 / x / 2 / 2**.5 / np.pi
        m = 5.7e-6 * 1e12 / f
        s = {k: (1e8 * 2.435e18)**2 * np.exp(-2 * np.pi * k * x) for k in (.5, 1.)}
        print(f"1/alpha_3 at the string {x:g} | f = {f:.1e} GeV | mass if only the strong force pushes {m * 1e9:.2f} neV | first angle for all dark matter about {(6e11 / f)**(7 / 12):.1e}",
              "| push of string-size instantons over the strong force (3.2e-5 GeV^4): one copy of level 1", f"{s[.5] / 3.2e-5:.0e}, diagonal {s[1.] / 3.2e-5:.0e}")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
