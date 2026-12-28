# ruff: noqa: E501, E731, E741
r"""D = 4 without supersymmetry: FOUR fermions of one hand with equal charges (task origin-14, counterexample to "at most three").

E8 x E8 on T^6 divided by X -> -X (all six directions), lifted to order 4 on fermions: phi = (1/2, 1/2, 1/2), shift V of order 4, no Wilson lines, generic torus.
theta^2 = (-1)^F e(2 V.P).  Spin fields of one hand all have phase 3/4 = -1/4, those of the other hand 1/4: every charge with p.V = -1/4 (mod 1) comes four times.
Sectors: 0 and 2: fermions p^2 = 2 (p in Lambda, Lambda + 2V), four copies; 1 (3 is its conjugate): 64 fixed points, one spin field, (P + V)^2 = 5/4, or 1/4 with one of the six oscillators 1/2.
Tachyons: sector 2, (P + 2V)^2 = 1 with projection.  Sectors 1, 3 have right energy 1/4 above zero.
Test of the whole: with one B field, sum q^3 = (z^2/4) sum q in every direction, sum over one hand with sign.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
import itertools
from collections import Counter

import numpy as np
import origin2_weights as ow

E8 = ow.e8_vectors(8) / 2
N2 = np.rint((E8**2).sum(1)).astype(int)
ROOT = E8[N2 == 2]
CARTAN = np.zeros((1, 8))
near = lambda x, y: np.abs(x - y) < 1e-6
whole = lambda x: near(x, np.round(x))


def halves():
    """Shifts v (one E8) with 4 v in E8, one per class under equal counts of roots by phase and short vectors by class."""
    out = {}
    for w in ow.e8_vectors(16) / 2:       # every class of E8/4E8 has a vector of norm <= 16
        v = w / 4
        c = Counter(np.round(ROOT @ v % 1, 4) % 1)
        out.setdefault(tuple(sorted(c.items())), []).append(v)
    return [min(x, key=lambda v: v @ v) for x in out.values()]


def coset(v, cap):
    v = v - E8[((E8 - v) ** 2).sum(1).argmin()]      # shortest representative, norm <= 1
    p = E8 + v
    return p[(p**2).sum(1) < cap + 1e-6]


def join(a, b, n):
    i, j = np.nonzero(near((a**2).sum(1)[:, None] + (b**2).sum(1)[None], n))
    return np.hstack([a[i], b[j]])


def model(v1, v2):
    V = np.r_[v1, v2]
    vv = V @ V - 0.75
    if not whole(2 * vv):       # 4 (V^2 - phi^2) even
        return None
    p0 = join(coset(0 * v1, 2), coset(0 * v2, 2), 2)
    roots = p0[whole(p0 @ V)]
    out = Counter()
    # phase of the spin fields of hand + : s.phi = 3/4; bosons of the left with p.V - 3/4 whole
    m = [p0[whole(p0 @ V - 0.75)]]
    P2 = join(coset(2 * v1, 2), coset(2 * v2, 2), 2)
    # sector 2: the massless spin fields s have the opposite hand rule (parity of r + 2 phi); hand + has now internal phase 1/4
    m2 = P2[whole(P2 @ V - 0.25 - vv)]
    t = join(coset(2 * v1, 1), coset(2 * v2, 1), 1)
    tach = int(whole(t @ V - vv).sum())
    P1 = join(coset(v1, 1.25), coset(v2, 1.25), 1.25)
    P1o = join(coset(v1, 0.25), coset(v2, 0.25), 0.25)
    out = {"roots": len(roots), "tachyons": tach, "sector 0": m[0], "sector 2": m2, "sector 1": P1, "sector 1 osc": P1o}
    return V, roots, out


def matter(o, sign1, sign2):
    """(charges, multiplicity with sign of hand); sector 2 and 1 hands relative to sector 0 as signs."""
    return [(o["sector 0"], 4), (o["sector 2"], 4 * sign2), (o["sector 1"], 64 * sign1), (o["sector 1 osc"], 6 * 64 * sign1)]


def anomaly(ms, z):
    s1 = sum(m * (p @ z).sum() for p, m in ms)
    s3 = sum(m * ((p @ z) ** 3).sum() for p, m in ms)
    return s3 - s1 * (z @ z) / 4, s1, s3


if __name__ == "__main__":
    h = halves()
    print("classes of shifts in one E8:", len(h))
    rng = np.random.default_rng(0)
    seen = set()
    for a, b in itertools.product(h, repeat=2):
        r = model(a, b)
        if r is None:
            continue
        V, roots, o = r
        z = rng.normal(size=(6, 16))
        res = {(s1, s2): max(abs(anomaly(matter(o, s1, s2), x)[0]) for x in z) for s1 in (1, -1) for s2 in (1, -1)}
        best = min(res, key=res.get)
        A = max(abs(anomaly(matter(o, *best), x)[2]) for x in z)
        k = (len(roots), o["tachyons"], *(len(o[x]) for x in ("sector 0", "sector 2", "sector 1", "sector 1 osc")))
        if k in seen:
            continue
        seen.add(k)
        print("4V =", np.round(4 * V, 2).tolist(), "\n   roots, tachyons, charges in sectors 0, 2, 1, 1osc:", k, "best signs", best, "residual", f"{res[best]:.1e}", "size", f"{A:.1e}")
