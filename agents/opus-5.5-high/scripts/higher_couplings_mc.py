# ruff: noqa: E501
r"""N-point coefficients of W by Monte Carlo over the N - 3 positions, zero or two twist fields.

mu = d^N W / (g_st^(N-2) alpha'^((N-3)/2)) = I / (2 pi)^(N-3). Direct integral, no continuation: it needs a picture
assignment whose exponents all give convergent integrals (`amplitude` reports the worst one).
0 twist fields: positions (oo, 1, z_1..z_n, 0), pictures (-1/2, -1/2, 0..., -1).
2 twist fields: twist fields at oo and 0 (-1/2), the other fields at w = 1 (-1) and w_i (0), z = w^2.
"""

import itertools

import numpy as np


np.seterr(all="ignore")                                        # points on top of a centre are dropped below


def power(z, a, b):
    """z^a conj(z)^b for a - b integer."""
    n = round(a - b)
    r = np.abs(z)
    out = r ** (2 * b + n) if n >= 0 else r ** (2 * a - n)
    return out * (z / r) ** n


class Sampler:
    """Points one after another; each from a mixture of g(|w - c|) around the fixed and the earlier points."""

    def __init__(self, n, fixed, mirror, rng, near=5 / 3, far=7 / 3):
        self.a, self.b = 2 - near, far - 2                      # int r g dr with g = r^-near / (1 + r^(far - near))
        self.k = far - near
        self.n, self.fixed, self.mirror, self.rng = n, fixed, mirror, rng
        # radial cdf: with t = r^k, int r^(a-1)/(1+r^k) dr ; k = a + b
        self.c = self.a / self.k
        self.norm = 2 * np.pi * np.pi / np.sin(np.pi * self.c) / self.k

    def g(self, r):
        return r ** (self.a - 2) / (1 + r**self.k) / self.norm

    def draw(self, m):
        z, dens = [], np.ones(m)
        for _ in range(self.n):
            cen = [np.full(m, c, complex) for c in self.fixed]
            for x in z:
                cen += [x, -x] if self.mirror else [x]
            cen = np.array(cen)
            pick = self.rng.integers(len(cen), size=m)
            t = self.rng.beta(self.c, 1 - self.c, size=m)           # t/(1+t) of r^k is Beta(c, 1 - c)
            r = (t / (1 - t)) ** (1 / self.k)
            w = cen[pick, np.arange(m)] + r * np.exp(2j * np.pi * self.rng.random(m))
            dens = dens * self.g(np.maximum(np.abs(w - cen), 1e-300)).mean(0)
            z.append(w)
        return z, dens


def pieces(A, ids, lead=None):
    """({exponents: weight}, twisted). Exponent keys: tuples (pair or point, left, right)."""
    al = A.al
    tw = [i for i in ids if al.tw[i]]
    ev = [i for i in ids if not al.tw[i]]
    acc = {}
    if tw:
        assert len(tw) == 2
        (a, b) = tw
        ket, ph0 = A.tket(b, -1)
        end = A.K0 - A.tket(a, 1)[0]
        f = np.sqrt(2) if A.moved(ev[0]) else 1.0
        for i in ev[1:]:
            f *= 2 * np.sqrt(2) if A.moved(i) else 2.0              # 4 |w|^2 / (sqrt 2 or 2)
        lists = [A.terms(ev[0], -1, 0, False)] + [A.terms(i, 0, 0, False) for i in ev[1:]]
        for u in itertools.product(*lists):
            v = [z[1] for z in u]
            e = [al.e(x) for x in v]
            if np.abs(ket + sum(e) - end).max() > 1e-6:
                continue
            n, w, sg = u[0][0], complex(u[0][2]), 0
            for z in u[1:]:
                sg += al.eps(n, z[0])
                n, w = n + z[0], w * complex(z[2])
            o = [x - y for x, y in zip(v, e, strict=True)]
            two = sum(al.ip(x, x, mt) for x in o for mt in (al.metl, al.metr))
            w *= f * 2**-two * (-1) ** sg * np.exp(2j * np.pi * float(A.kappa[a] + ph0 + al.c(n, ket)))
            key = []
            for i in range(1, len(v)):
                x = [2 * al.ip(e[i], ket, mt) - al.ip(o[i], o[i], mt) + 1 for mt in (al.metl, al.metr)]
                key.append(((i, "0"), *np.round(x, 9)))
            for i in range(len(v)):
                for j in range(i + 1, len(v)):
                    for nm, y in (("-", v[j]), ("+", v[j] @ al.N)):
                        key.append(((i, j, nm), *np.round([al.ip(v[i], y, mt) for mt in (al.metl, al.metr)], 9)))
            key = tuple(key)
            acc[key] = acc.get(key, 0) + w
        return acc, True
    lists = [A.terms(ids[0], -0.5, 1, True), A.terms(ids[1], -0.5, -1, True)]
    lists += [A.terms(i, 0, 0, True) for i in ids[2:-1]] + [A.terms(ids[-1], -1, 0, True)]
    for u in itertools.product(*lists):
        if np.abs(sum(z[1] for z in u) - A.K0).max() > 1e-6:
            continue
        n, w, sg = u[0][0], complex(u[0][2]), 0
        for z in u[1:]:
            sg += al.eps(n, z[0])
            n, w = n + z[0], w * complex(z[2])
        v = [z[1] for z in u]
        key = []
        for i in range(1, len(v)):
            for j in range(i + 1, len(v)):
                key.append(((i - 1, j - 1, "-"), *np.round([al.ip(v[i], v[j], mt) for mt in (al.metl, al.metr)], 9)))
        key = tuple(key)
        acc[key] = acc.get(key, 0) + w * (-1) ** sg
    return acc, False


def amplitude(A, ids, samples=400000, seed=1, blocks=20):
    """(mu, error, number of different pieces, lowest pair exponent left + right)."""
    acc, tw = pieces(A, ids)
    acc = {k: w for k, w in acc.items() if abs(w) > 1e-12}
    n = len(ids) - 3
    if not acc:
        return 0.0, 0.0, 0, None
    low = min(a + b for k in acc for (nm, a, b) in k)
    s = Sampler(n, (0, 1, -1) if tw else (0, 1), tw, np.random.default_rng(seed))
    vals = []
    for _ in range(blocks):
        z, d = s.draw(samples // blocks)
        m = len(d)
        one = np.ones(m, complex)
        p = [one, *z] if tw else [one, *z, 0 * one]
        tot = np.zeros(m, complex)
        base = {}
        for k, w in acc.items():
            x = np.full(m, w, complex)
            for nm, a, b in k:
                if (nm, a, b) not in base:
                    if nm[1] == "0":
                        y = p[nm[0]]
                    else:
                        y = p[nm[0]] - p[nm[1]] if nm[2] == "-" else p[nm[0]] + p[nm[1]]
                    base[nm, a, b] = power(y, a, b)
                x = x * base[nm, a, b]
            tot += x
        tot = np.where(np.isfinite(tot), tot, 0)
        vals.append((tot / d).mean())
    v = np.array(vals) / (2 * np.pi) ** n
    return v.mean(), abs(v.std() / np.sqrt(blocks - 1)), len(acc), low


def pair_sum(e, i, j, s):
    return e.get((i, j, s), e.get((j, i, s), 0.0))


def margin(acc, n, tw):
    """Worst power-counting margin over all collisions of integrated points (positive: convergent)."""
    worst = 9.0
    pts = range(1, n + 1)
    for k in acc:
        e = {nm: a + b for nm, a, b in k}
        for m in range(1, n + 1):
            for sub in itertools.combinations(pts, m):
                inner = [pair_sum(e, i, j, "-") for i, j in itertools.combinations(sub, 2)]
                same = sum(inner)
                rest = [j for j in range(n + (1 if tw else 2)) if j not in sub]
                if tw:                                           # images: relative signs of the colliding points
                    both = same + sum(pair_sum(e, i, j, "+") for i, j in itertools.combinations(sub, 2))
                    zero = both + sum(e[i, "0"] for i in sub)
                    worst = min(worst, zero + 2 * m)
                    out = zero + sum(pair_sum(e, i, j, s) for i in sub for j in rest for s in "-+")
                    worst = min(worst, -out - 2 * m)
                    for sg in itertools.product("-+", repeat=m):
                        x = sum(pair_sum(e, i, j, "-" if a == b else "+") for (i, a), (j, b) in itertools.combinations(zip(sub, sg, strict=True), 2))
                        if m > 1:
                            worst = min(worst, x + 2 * (m - 1))
                        worst = min(worst, *(x + sum(pair_sum(e, i, j, a) for i, a in zip(sub, sg, strict=True)) + 2 * m for j in rest if j == 0))
                else:
                    if m > 1:
                        worst = min(worst, same + 2 * (m - 1))
                    for j in (0, n + 1):
                        worst = min(worst, same + sum(pair_sum(e, i, j, "-") for i in sub) + 2 * m)
                    out = same + sum(pair_sum(e, i, j, "-") for i in sub for j in rest)
                    worst = min(worst, -out - 2 * m)
    return worst


def best(A, ids, tries=12, seed=0):
    """Order of the fields with the largest margin: (order, margin); (order, None) if there is nothing to integrate."""
    al, rng = A.al, np.random.default_rng(seed)
    tw = [i for i in ids if al.tw[i]]
    ev = [i for i in ids if not al.tw[i]]
    out = None
    for t in range(tries):
        o = [*tw, *(ev[(k + t) % len(ev)] for k in range(len(ev)))] if tw else list(rng.permutation(ids))
        if tw and t >= len(ev):
            break
        acc, w = pieces(A, o)
        acc = {k: v for k, v in acc.items() if abs(v) > 1e-12}
        if not acc:
            return o, None
        m = margin(acc, len(ids) - 3, w)
        if out is None or m > out[1] + 1e-9:
            out = o, m
    return out
