# ruff: noqa: E501
r"""Exact zeros with two twist fields on the cover (task m12-higher). The integral int d^2w_1..d^2w_n F(w) does not change under the substitutions
   w_i -> s_i w_g(i) / (s_0 w_g(0)), signs s, permutations g of 0..n (w_0 = 1), and w -> 1/w, each with its Jacobian. If the average of F over this group (order 2^n (n+1)! 2)
vanishes identically, a convergent integral is zero. Tested at random complex points in double precision: |average| / average of |F| (rounding 1e-13, a generic value 1e-2 to 1).
coefficient_rule_pictures.symmetric skips every ordering that does not reduce to the z plane; this is the rule for those.
"""

import itertools

import higher_couplings_mc as mc
import numpy as np


def matrix(acc):
    """(pairs, exponents left + right, left - right, weights) of the pieces, exponents snapped to twelfths."""
    pairs = sorted({nm for k in acc for nm, _, _ in k}, key=str)
    at = {nm: i for i, nm in enumerate(pairs)}
    s, d = np.zeros((len(acc), len(pairs))), np.zeros((len(acc), len(pairs)))
    for i, k in enumerate(acc):
        for nm, a, b in k:
            a, b = (round(12 * float(x)) / 12 for x in (a, b))
            s[i, at[nm]], d[i, at[nm]] = a + b, round(a - b)
    return pairs, s, d, np.array(list(acc.values()), complex)


def integrand(m, w):
    """Sum of the pieces at w (array points x (n + 1), or n + 2 with the field at 0 for amplitudes without twist fields)."""
    pairs, s, d, c = m
    y = np.array([w[:, nm[0]] if nm[1] == "0" else w[:, nm[0]] - w[:, nm[1]] if nm[2] == "-" else w[:, nm[0]] + w[:, nm[1]] for nm in pairs])
    return c @ np.exp(s @ np.log(np.abs(y)) + 1j * (d @ np.angle(y)))


def group(n):
    for g in itertools.permutations(range(n + 1)):
        for s in itertools.product((1, -1), repeat=n):
            for inv in (False, True):
                yield g, (1, *s), inv


def cover(acc, n, points=1, seed=5, block=20000):
    """[(sum_g F(g w) J_g, sum_g |F(g w)| J_g)] at random points of the cover (twist fields at infinity and 0)."""
    rng = np.random.default_rng(seed)
    out = []
    m, G = matrix(acc), list(group(n))
    g = np.array([x[0] for x in G])
    s = np.array([x[1] for x in G])
    inv = np.array([x[2] for x in G])
    for _ in range(points):
        w = np.r_[1, np.exp(rng.normal(size=n) * 0.4 + 2j * np.pi * rng.random(n))]
        y = s * w[g]
        x = y / y[:, :1]
        lj = -2 * (n + 1) * np.log(np.abs(y[:, 0]))
        lj = lj + np.where(inv, -4 * np.log(np.abs(x[:, 1:])).sum(1), 0)      # w -> 1/w after the first map
        x = np.where(inv[:, None], 1 / x, x)
        v = np.concatenate([integrand(m, x[i : i + block]) for i in range(0, len(x), block)]) * np.exp(lj)
        out.append((v.sum(), np.abs(v).sum()))
    return np.array(out)


def ratio(acc, n, points=1, seed=5):
    """max over the points of |sum_g F(g w) J_g| / sum_g |F(g w)| J_g."""
    v = cover(acc, n, points, seed)
    return float((np.abs(v[:, 0]) / np.abs(v[:, 1])).max())


def zero(amp, ids, tol=1e-11):
    """(ordering, ratio, margin) of the first ordering whose average vanishes and whose integral converges, else the smallest ratio seen."""
    tw = [i for i in ids if amp.al.tw[i]]
    ev = [i for i in ids if not amp.al.tw[i]]
    assert len(tw) == 2
    best = None
    for c in sorted(set(ev)):
        r = list(ev)
        r.remove(c)
        for t in (tw, tw[::-1]):
            o = (*t, c, *r)
            acc = {k: v for k, v in mc.pieces(amp, o)[0].items() if abs(v) > 1e-12}
            if not acc:
                return o, 0.0, None
            x = ratio(acc, len(ids) - 3)
            m = float(mc.margin(acc, len(ids) - 3, True))
            if x < tol and m > 1e-6:
                return o, x, m
            if best is None or x < best[1]:
                best = o, x, m
    return best


def moduli(acc, n, tw, x):
    """The same integrand as a density on configurations of k = n + 3 points of the sphere: x (points x k), the first at infinity, the second at 1, the last at 0 after the
    Moebius map; twist fields sit at infinity and 0 and the sheets of z = w^2 are summed. The integral is the same for x and for any permutation of its k points."""
    a, b, c = x[:, :1], x[:, 1:2], x[:, -1:]                    # to infinity, 1, 0
    z = x[:, 2:-1]
    k = (b - a) / (b - c)
    m = k * (z - c) / (z - a)
    lj = 2 * np.log(np.abs(k * (c - a) / (z - a) ** 2)).sum(1) - 2 * np.log(np.abs((a - b) * (b - c) * (c - a)))[:, 0]
    one = np.ones((len(x), 1))
    if not tw:
        v = integrand(acc, np.hstack([one, m, 0 * one])) * np.exp(lj)
        return v, np.abs(v)
    r = np.sqrt(m)
    lj = lj - np.log(4 * np.abs(m)).sum(1)
    v = np.array([integrand(acc, np.hstack([one, r * np.array(s)])) for s in itertools.product((1, -1), repeat=n)]) * np.exp(lj)
    return v.sum(0), np.abs(v).sum(0)


def fingerprint(acc, n, tw, points=3, seed=7, block=20000):
    """Averages over all (n + 3)! permutations at fixed random points, and the averages of the moduli (before the two sheets are added). Two amplitudes with proportional fingerprints have coefficients in that ratio; a fingerprint
    of zeros is a zero. (Convergent integrals; an identity between functions, tested at the points.)"""
    rng = np.random.default_rng(seed)
    m, g = matrix(acc), np.array(list(itertools.permutations(range(n + 3))))
    out = []
    for _ in range(points):
        x = np.exp(rng.normal(size=n + 3) * 0.5 + 2j * np.pi * rng.random(n + 3))
        v = np.concatenate([np.array(moduli(m, n, tw, x[g[i : i + block]])) for i in range(0, len(g), block)], 1)
        out.append(v.sum(1))
    return np.array(out)
