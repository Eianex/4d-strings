"""Smooth part of the one-loop masses of the scalars of a stored Z6-I model: integrals over z and
tau of the two-point functions of e6_z6i_twopoint and e6_z6i_even.

G(tau) = tau_2 int d^2z sum over pairs / 12. Near z = 0 the function is R/|z|^4 + (b/z^2 + c.c.) +
integer powers (the mean of the |z|^-2 term is zero); R and b are removed with the Weierstrass
function (int |wp|^2 = -pi^2/tau_2 by analytic continuation).
tau: half of the fundamental domain. Above tau_2 = 1 six points of the circle in tau_1 cancel the
levels that do not match. The tail beyond the last node uses G = A + B exp(-2 pi tau_2/3) (lightest
massive level alpha' m^2 = 2/3).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ROW GROUP   (kept after each node)
     ... FILE ROW report
GROUP: 1.0, 1.1 (theta h^k), 3.0, 3.1, 2.0, 0.0.
"""

import itertools
import pickle
import sys
import time
from pathlib import Path

import e6_scalar_masses_2532 as sm
import e6_scalar_masses_p2 as p2
import e6_vacuum_energy as ve
import e6_z6i_twopoint as tp
import numpy as np
from scipy.special import expn

PI = np.pi
TMP = Path("/tmp/z6i-su4")
RAD = np.array([.05, .08, .105, .13, .16, .2, .24])


def zint(func, tau, start=.13, rad=RAD, nc=8, check=None):
    """tau_2 int d^2z of func(z) = func(-z); func: points -> (points, fields)."""
    zs, ws = p2.points(tau, start)
    s = min(.5, tau.imag / 2)
    box = np.abs(zs.imag) < s
    ph = np.exp(2j * PI * (np.arange(nc) + .5) / nc)
    up = box & (zs.imag > 0)
    v = func(np.r_[zs[up], zs[~box], (rad[:, None] * ph[:nc // 2]).ravel()])
    f = np.empty((len(zs), v.shape[1]), complex)
    f[up], f[~box] = v[:up.sum()], v[up.sum():up.sum() + (~box).sum()]
    j = np.abs(zs[:, None] + zs[None, up]).argmin(0)
    assert np.abs(zs[j] + zs[up]).max() < 1e-9
    f[j] = f[up]
    d = v[up.sum() + (~box).sum():].reshape(len(rad), nc // 2, -1)
    c = np.concatenate([d, d], 1)

    def harm(k):
        return np.einsum("rkq,k->rq", c, ph**-k) / nc
    r = rad[:, None]
    co = np.linalg.lstsq(r**np.array([0, 2., 4, 6, 8]), harm(0) * r**4, rcond=None)[0]
    R = co[0]
    if check is not None:
        check.append((R, co[1]))
    g = np.linalg.pinv(r**np.array([0., 2, 4]))
    c0 = sm.wp(1e-2 * np.exp(1j * PI * np.arange(8) / 4), tau).mean()
    um = (g @ (harm(-2) * r**2))[0] - R * np.conj(c0)
    upc = (g @ (harm(2) * r**2))[0] - R * c0

    def singular(z):
        p = sm.wp(z, tau)[..., None]
        return abs(p)**2 * R + p * um + np.conj(p) * upc
    pe = np.array([0., 2, 4])
    k = np.linalg.lstsq(r**pe, (c - singular(r * ph)).mean(1), rcond=None)[0]
    return tau.imag * (ws @ (f - singular(zs)) - R * PI**2 / tau.imag
                       + 2 * PI * (start**(pe + 2) / (pe + 2)) @ k)


def nodes(top=2.6, ny=5):
    """[(tau_1, tau_2, weight of d^2tau/tau_2^2)], including tau_1 -> -tau_1, up to tau_2 = top."""
    out = []
    for x, wx in zip(*ve.gauss(4, 0., .5), strict=True):
        for y, wy in zip(*ve.gauss(2, np.sqrt(1 - x * x), 1.), strict=True):
            out.append((x, y, 2 * wx * wy / y**2))
    for u, wu in zip(*ve.gauss(ny, 1 / top, 1.), strict=True):
        out += [(x, 1 / u, wu / 3) for x in (1 / 12, 3 / 12, 5 / 12)]
    return out


def integrate(vals, where, top=2.6):
    """(int_F d^2tau/tau_2^2 G, tail, {tau_2: mean G})."""
    w = np.array([n[2] for n in where])
    body = (w[:, None] * vals.real).sum(0)
    rows = {}
    for (_, y, _), g in zip(where, vals.real, strict=True):
        if y > 1:
            rows.setdefault(round(y, 9), []).append(g)
    rows = {y: np.mean(g, 0) for y, g in sorted(rows.items())}
    y, g = np.array(list(rows)), np.array(list(rows.values()))
    k = 2 * PI / 3
    a = np.stack([np.ones(3), np.exp(-k * y[-3:]), np.exp(-2 * k * y[-3:])], 1)
    A = np.linalg.solve(a, g[-3:])
    tail = sum(A[i] * expn(2, k * i * top) / top for i in range(3))
    return body + tail, tail, rows


def spread(vals, where, top=2.6):
    """Largest change of the integral under two-row fits of the tail and a fit of every row."""
    tot, tail, rows = integrate(vals, where, top)
    y, g, k = np.array(list(rows)), np.array(list(rows.values())), 2 * PI / 3
    out = []
    for m in (1, 2):
        A = np.linalg.solve(np.exp(-np.outer(y[-2:], [0, m * k])), g[-2:])
        out.append(sum(A[i] * expn(2, i * m * k * top) / top for i in range(2)) - tail)
    A = np.linalg.solve(np.exp(-k * np.outer(y, np.arange(5))), g)
    w = np.array([n[2] * (n[1] < 1) for n in where])
    out.append((w[:, None] * vals.real).sum(0) + sum(A[i] * expn(2, k * i) for i in range(5)) - tot)
    return np.abs(out).max(0)


def group(S, name):
    """(fields of a sector: one weight per multiplet of the gauge group, function)."""
    import e6_z6i_even as ev
    a, k = (int(x) for x in name.split("."))
    roots = pickle.loads((TMP / f"q{S.row}.pkl").read_bytes())["roots"]
    rng = np.random.default_rng(8).normal(size=18)
    pos = roots[roots @ rng > 0]
    fields = []
    for q, r, c, n in tp.scalars(S, a, k):
        x = tp.sc.euclid(tp.sc.proj(q))[0]
        if a in (0, 3) and r[np.flatnonzero(np.abs(r) > 1e-9)[0]] < 0:
            continue                                          # one of each conjugate pair
        if (pos @ x > -1e-6).all():
            fields.append((q, r, c, n))
    return fields, ev.function(S, a, k, fields)


def main(row, name):
    S = tp.Setup(row)
    S.row = row
    fields, func = group(S, name)
    print(name, len(fields), "multiplets", [(x[2], x[3]) for x in fields], flush=True)
    kept = TMP / f"G{row}_{name}.pkl"
    done = pickle.loads(kept.read_bytes()) if kept.exists() else {}
    for i, (x, y, _) in enumerate(nodes()):
        if i in done:
            continue
        t, chk, tau = time.time(), [], complex(x, y)
        done[i] = zint(lambda z, tau=tau: func(z, tau), tau, check=chk)
        kept.write_bytes(pickle.dumps(done))
        print(i, round(x, 3), round(y, 3), done[i].real.round(1).tolist()[:12], "|z|^-2 term",
              abs(chk[0][1]).max().round(4), "of", abs(chk[0][0]).max().round(1),
              round(time.time() - t), "s", flush=True)
    kept.with_suffix(".fields").write_bytes(pickle.dumps(fields))


def report(row):
    D = pickle.loads((TMP / f"pole{row}.pkl").read_bytes())["D"][1:]
    out = []
    for name in itertools.product("0123", "01"):
        name = ".".join(name)
        f = TMP / f"G{row}_{name}.pkl"
        if not f.with_suffix(".fields").exists():
            continue
        done, fields = pickle.loads(f.read_bytes()), pickle.loads(f.with_suffix(".fields"
                                                                                ).read_bytes())
        v = np.array([done[i] for i in range(len(nodes()))])
        tot, tail, _ = integrate(v, nodes())
        for (q, r, _, n), t, u, e in zip(fields, tot, tail, spread(v, nodes()), strict=True):
            x = tp.sc.euclid(tp.sc.proj(q))[0]
            fac = -3 / (4 * PI**4)
            out.append({"sector": name, "x": x, "q": q, "r": r, "n": n, "pole": -r[1:] @ D @ x,
                        "smooth": fac * t, "tail": fac * u, "error": abs(fac) * e})
    return out


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
