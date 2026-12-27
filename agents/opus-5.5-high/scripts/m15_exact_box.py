# ruff: noqa: E402, E501, I001
r"""How far the coefficients that are not calculated may move before a zero of M15 is lost, and a certificate of existence (task m15-exact).

box     every hidden invariant that is not calculated gets a factor 10^u e^(i a), |u| <= SIZE, a free; the zero is followed from the old coefficients to the new ones (Newton, small steps), 'kept' if it survives with rho below 1
krawczyk   existence for ALL values c (1 + eps z), |z| <= 1, of those coefficients at once: unknowns y0 + J^+ u on 66 independent conditions; |Phi(0)| + |Phi' - 1| r <= r in the largest norm, with bounds of every term over the whole box.
        Double precision, no directed rounding: the margins are far above 1e-10.  The terms that are left out of W are not in it: tail().
"""

import numpy as np
import scipy.linalg as sl

import m15_exact as mx  # before controlled_sets_zero
import m15_exact_zero as mz


def groups(p):
    """Number of the product of multiplets of every term (one or more hidden invariants with a common factor)."""
    c, no = p.t.c, {}
    out = []
    for f, e in zip(p.f, p.e, strict=True):
        ids = tuple(sorted(c.comp[j][0] for j in (f, *(p.t.on[a] for a in np.repeat(np.arange(p.t.n), e.astype(int))))))
        out.append(no.setdefault(ids, len(no)))
    return np.array(out)


def follow(p, y, new, rho, steps=20, top=1.0):
    """From the coefficients p.val to NEW along a straight line in the logarithm: y or None."""
    old, s, h = p.val.copy(), 0.0, 1 / steps
    lg = np.log(new / old)
    lg = lg.real + 1j * np.angle(np.exp(1j * lg.imag))
    try:
        while s < 1 - 1e-12:
            p.val = old * np.exp(lg * min(1.0, s + h))
            z = p.newton(y)
            if z is None or np.abs(z - y).max() > 1.5:
                h /= 2
                if h < 1e-3:
                    return None, s
                continue
            y, s, h = z, min(1.0, s + h), min(0.2, 1.5 * h)
            if rho(y[: p.t.n])[0] > np.log(top):
                return None, s
        return y, 1.0
    finally:
        p.val = old


def box(p, y, size, draws, seed=1, phase=True, top=1.0, only=None):
    """[(kept, share of the way, largest factor of a vev, rho)] for DRAWS draws."""
    g, r, rng, out, n = groups(p), mz.Rho(p), np.random.default_rng(seed), [], p.t.n
    free = np.zeros(g.max() + 1, bool)
    free[g[~p.known]] = True
    if only is not None:
        free &= only
    for _ in range(draws):
        f = np.where(free, 10 ** rng.uniform(-size, size, len(free)) * np.exp(1j * (rng.uniform(-np.pi, np.pi, len(free)) if phase else 0)), 1)
        z, s = follow(p, y, p.val * f[g], r, top=top)
        out.append((z is not None, round(s, 3), None if z is None else float(np.exp(np.abs(z - y)[:n].max())), None if z is None else float(np.exp(r(z[:n])[0]))))
    return out


def krawczyk(p, y, eps, fixed=None):
    """(does a box exist, its half width in the coordinates u, largest move of a logarithm); EPS: number or one per term."""
    n = p.t.n
    f, j = p.every(y)
    _, s, _ = np.linalg.svd(j)
    k = int((s > 1e-9 * s[0]).sum())
    _, _, piv = sl.qr(j.T, pivoting=True, mode="economic")
    rows = np.sort(piv[:k])
    inv = np.linalg.pinv(j[rows])
    w = np.exp(p.e @ (y[:n] + 1j * y[n:])) * p.val * p.w
    a = np.abs(w)
    size = np.bincount(p.r, a, p.ne)
    eps = np.where(p.known, 0.0, eps) if fixed is None else np.where(fixed, 0.0, eps)
    # every column of J^+ in the exponents: |e . (dlog + i dphase)|
    ex = p.e @ inv[:n] + 1j * (p.e @ inv[n:])
    x2 = np.exp(2 * y[:n])
    g = [np.abs(m) for m in p.g]
    ng, nd = len(g), len(p.d0)
    good = None
    for r in np.geomspace(1e-6, 0.5, 60):
        dl = np.abs(inv[:n]).sum(1) * r                                   # largest move of the logarithms, then of the phases
        dp = np.abs(inv[n:]).sum(1) * r
        q = p.e @ (dl + dp)
        grow = a * ((1 + eps) * np.exp(q) - 1)
        F0 = np.bincount(p.r, a * eps, p.ne) / size
        lip = np.array([np.bincount(p.r, grow * np.abs(ex[:, c]), p.ne) for c in range(k)]).T / size[:, None]
        big, zero = np.zeros((2 * p.ne + nd + 2 * ng, k)), np.zeros(2 * p.ne + nd + 2 * ng)
        big[: p.ne], big[p.ne : 2 * p.ne] = lip, lip
        zero[: p.ne], zero[p.ne : 2 * p.ne] = F0, F0
        big[2 * p.ne : 2 * p.ne + nd] = 30 * (np.abs(p.q) * (x2 * (np.exp(2 * dl) - 1))) @ (2 * np.abs(inv[:n]))
        v = np.exp(y[:n])
        for i, m in enumerate(g):
            t = np.outer(v, v) * m
            tot = t.sum()
            mv = t * (np.exp(dl[:, None] + dl[None] + dp[:, None] + dp[None]) - 1)
            c = np.abs(inv[:n]) + np.abs(inv[n:])
            row = (mv.sum(1) @ c + mv.sum(0) @ c) / tot
            big[2 * p.ne + nd + i], big[2 * p.ne + nd + ng + i] = row, row
        b = big[rows]
        if (np.abs(f[rows]) + zero[rows] + b.sum(1) * r <= r).all():
            good = True, float(r), float(max(dl.max(), dp.max()))
            break
    return good or (False, 0.0, 0.0)


def widest(p, y, **k):
    """Largest eps (one for all the coefficients that are not calculated) with a certificate."""
    lo, hi = 0.0, 10.0
    if not krawczyk(p, y, 0.0, **k)[0]:
        return -1.0
    for _ in range(30):
        m = (lo + hi) / 2 if lo else hi / 4
        if krawczyk(p, y, m, **k)[0]:
            lo = m
        else:
            hi = m
        if lo and hi / lo < 1.05:
            break
    return lo


assert mx
