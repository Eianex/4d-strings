# ruff: noqa: E501
r"""Is three exceptional?  The proton operators against the masses for any number n of families (task relations-2, question Q1 of the review).

Three is not in the hypotheses.  Anomaly identities for n families (exact, relations2_check.py, colours = 3):
  mu = 4 t + (dD - dE)                         no n in it: the 4 is ((colours + 1)/2)^2, from the gluinos (3 x 8/3 / 2 = 4)
  sum over families of (3 Q + L) = 2 (n + 1) t - (n + 1) mu + dU + dD
With every quark and charged lepton massive (dU = dD = dE = 0), extra pairs massive from W, one class for each of Q, u, d, L, e (observed mixing, for n > 1) and with x = QQQL, y = uude, z = udd, k = L - Hd:
  n x = - 2 (n+1) t      n y = - 2 (n-1) t      n z = (n+2) t + n k      Q d L: t + k      L Hu: k + 4 t      L L Hu Hu: 2 k + 8 t      Q Q u* e* and Q L u* d* in K: x + 2 t
A product is allowed in W when its class is t (in K when it is 0), so with the neutrino operator allowed (2 k = - 7 t)
  QQQL needs (3n+2) t = 0    uude (3n-2) t = 0    udd (7n-4) t = 0    Q d L: 7 t = 0    L Hu: t = 0    (necessary)
For orders made of 2 and 3 only the common factor of these numbers with 6 matters.  Every statement is also found by listing all charges in Z_N, N = 2^a 3^b.
With n = 1 QQQL, uude, udd and L L e vanish by Fermi or Bose symmetry of one family: they need two flavours.
Run: python FILE [OUT.json]
"""

import json
import sys
from math import gcd

import numpy as np

NEED = {"QQQL": lambda n: 3 * n + 2, "uude": lambda n: 3 * n - 2, "udd": lambda n: 7 * n - 4, "QdL": lambda n: 7, "LHu": lambda n: 1}
SIZES = [2**a * 3**b for a in range(6) for b in range(4) if 1 < 2**a * 3**b <= 72]


def scan(n, sizes=SIZES):
    """{(order of t, neutrino operator): {set of allowed operators}} for n families, from the anomaly conditions with n in them; q = 0 by a hypercharge rotation."""
    out = {}
    for m in sizes:
        r = np.arange(m)
        l, hu, t = (x.ravel() for x in np.meshgrid(r, r, r[1:], indexing="ij"))  # noqa: E741
        mu = 4 * t
        hd = (mu - hu) % m
        ok = (n * l - 2 * (n + 1) * t + (n + 1) * mu) % m == 0
        l, hu, hd, t = l[ok], hu[ok], hd[ok], t[ok]  # noqa: E741
        u, d, e = t - hu, t - hd, t - l - hd
        on = lambda x, t=t, m=m: (x - t) % m == 0  # noqa: E731
        z = {"QQQL": on(l), "uude": on(2 * u + d + e), "udd": on(u + 2 * d), "QdL": on(d + l), "LHu": on(l + hu), "dimension 6": (-u - e) % m == 0}
        w = on(2 * l + 2 * hu)
        o = m // np.gcd(m, t)
        code = sum(v.astype(int) << i for i, v in enumerate(z.values()))
        for a in np.unique(np.stack([o, w, code], 1), axis=0).tolist():
            out.setdefault((a[0], bool(a[1])), set()).add(tuple(k for i, k in enumerate(z) if a[2] >> i & 1))
    return out


def ordinary(n, sizes=SIZES):
    """Orders N of an ordinary symmetry (t = 0) that can forbid QQQL and uude for n families; n x = 0, so N and n must share a factor.  Every listed solution has uude = - QQQL."""
    out = set()
    for m in sizes:
        r = np.arange(m)
        l, hu = (x.ravel() for x in np.meshgrid(r, r, indexing="ij"))  # noqa: E741
        ok = (n * l) % m == 0
        l, hu = l[ok], hu[ok]  # noqa: E741
        assert ((-2 * hu + hu - l + hu + l) % m == 0).all()                  # uude + QQQL = 0
        if (l % m != 0).any():
            out |= {m // gcd(m, int(x)) for x in l if x}
    return sorted(out)


def pole(n, scale=5e17, ms=3e3):
    """1/alpha of the three forces at the string scale, one loop, n families with superpartners at MS (measured values run up with three families: only a guide for n different from 3)."""
    a = np.array([59.01, 29.59, 1 / 0.118]) - np.array([41 / 10, -19 / 6, -7]) / (2 * np.pi) * np.log(ms / 91.19)
    return (a - (np.array([3 / 5, -5, -9]) + 2 * n) / (2 * np.pi) * np.log(scale / ms)).round(1).tolist()


def main(out=None):
    rows = {}
    for n in range(1, 10):
        s = scan(n)
        with_nu = {k: sorted({o for (o, w), v in s.items() if w for c in v if k in c}) for k in (*NEED, "dimension 6")}
        without = {k: sorted({o for (o, w), v in s.items() if not w for c in v if k in c}) for k in (*NEED, "dimension 6")}
        both = sorted({o for (o, w), v in s.items() for c in v if "udd" in c and "QdL" in c})
        for k, f in NEED.items():                                          # the listed orders obey the necessary condition by hand
            assert all(f(n) % o == 0 for o in with_nu[k]), (n, k)
        safe = not any(with_nu[k] for k in NEED)
        hand = gcd(NEED["QQQL"](n) * NEED["uude"](n) * NEED["udd"](n), 6) == 1
        rows[n] = {"numbers 3n+2, 3n-2, 7n-4": [f(n) for f in list(NEED.values())[:3]], "orders of t that allow each operator, neutrino operator allowed": with_nu, "the same, neutrino operator forbidden": without,
                   "orders of t with udd and QdL together": both, "every R symmetry forbids all five": safe, "by hand": hand, "orders of the class of QQQL under an ordinary symmetry that forbids it": ordinary(n), "1/alpha at 5e17 GeV, one loop": pole(n)}
        assert hand == safe or n % 6 == 1 or not hand, n
        print(n, rows[n]["numbers 3n+2, 3n-2, 7n-4"], "| with neutrino operator", {k: v for k, v in with_nu.items() if v}, "| without", {k: v for k, v in without.items() if v}, "| udd + QdL", both, "| all forbidden", safe, hand, "| ordinary", rows[n]["orders of the class of QQQL under an ordinary symmetry that forbids it"], "|", pole(n))
    if out:
        json.dump(rows, open(out, "w"), indent=1)
    return rows


if __name__ == "__main__":
    main(*sys.argv[1:])
