# ruff: noqa: E501
"""An explicit zero of F and D on a set of protected-f, and the masses there (one free coefficient for each hidden invariant, one draw).

W is cut at degree N; coefficients: size LAM^(k - 3) at degree k, random phases.  Least squares in double precision, then Newton with 80 digits.
Run: python FILE CACHE.jsonl SETS.jsonl OUT.jsonl KEY N STARTS [SEED] [LINE] [UP: largest log of a vev]
"""

import json
import sys

import mpmath as mp
import numpy as np
import protected_f_rank as pr
import zero_scan as zs
from generic_count_point import FI, LAM, Zero, search


class Point(Zero):
    def __init__(self, c, on, top, seed=1):
        self.c0, self.on, self.hid = c, list(on), pr.Hidden(c)
        self.terms = pr.Terms(c, on, top - 1)
        t, nu = pr.table(self.hid, self.terms, [(i,) for i in c.vev])
        rng = np.random.default_rng(seed)
        self.z = (rng.normal(size=nu) + 1j * rng.normal(size=nu)) / np.sqrt(2)
        rows = [i for i in c.vev if t[i,]]
        self.rows, self.ne = rows, len(rows)
        r, e, co = [], [], []
        pos = {j: k for k, j in enumerate(self.on)}
        for a, i in enumerate(rows):
            for m, full, u in t[i,]:
                v = np.zeros(len(self.on))
                for j in m:
                    v[pos[j]] += 1
                r.append(a)
                e.append(v)
                co.append(full.count(i) * LAM ** (len(full) - 3) * sum(x * self.z[k] for k, x in u.items()))
        self.r, self.e, self.c = np.array(r), np.array(e), np.array(co)
        q = c.qi[self.on].astype(float)
        s = np.abs(q).max(0)
        s[s == 0] = 1
        self.q, self.d0 = (q / s).T, -c.ti / s * FI
        self.g = []
        gen, _ = pr.pf.generators(c)
        at = [c.vev.index(j) for j in self.on]
        self.g = [e[np.ix_(at, at)] for _, e in gen if np.abs(e[np.ix_(at, at)]).max(initial=0) > 1e-9]


def newton(p, y, digits=80, steps=12):
    """(V, log of the vevs) after Newton steps with the residual in DIGITS digits; the coefficients and charges count as exact numbers."""
    mp.mp.dps, n = digits, len(y) // 2
    z = [mp.mpc(a, b) for a, b in zip(y[:n], y[n:], strict=True)]
    c, terms = [mp.mpc(v) for v in p.c], [[(i, int(e)) for i, e in enumerate(r) if e] for r in p.e]
    value, best = None, None
    for _ in range(steps + 1):
        f, s = [mp.mpc(0)] * p.ne, [mp.mpf(0)] * p.ne
        for v, r, k in zip(c, p.r, terms, strict=True):
            w = v * mp.exp(sum(e * z[i] for i, e in k))
            f[r] += w
            s[r] += abs(w)
        x = [mp.exp(a) for a in z]
        d = [mp.fsum(mp.mpf(float(q)) * abs(a) ** 2 for q, a in zip(row, x, strict=True)) - mp.mpf(float(t)) for row, t in zip(p.q, p.d0, strict=True)]
        o = [mp.fsum(mp.mpf(float(e[i, j])) * mp.conj(x[i]) * x[j] for i, j in np.argwhere(e)) for e in p.g]
        value = mp.fsum(abs(a) ** 2 for a in [*f, *d, *o])
        if best is None or value < best[0]:
            best = value, list(z)
        res = [a / b for a, b in zip(f, s, strict=True)]
        res = [mp.re(a) for a in res] + [mp.im(a) for a in res] + [30 * a for a in d] + [30 * mp.re(a) for a in o] + [30 * mp.im(a) for a in o]
        big = max(abs(a) for a in res)
        if not big or value < mp.mpf(10) ** (-1.6 * digits):
            break
        yy = np.r_[[float(mp.re(a)) for a in z], [float(mp.im(a)) for a in z]]
        dy = np.linalg.lstsq(p.every(yy)[1], np.array([float(a / big) for a in res]), rcond=1e-11)[0]
        z = [a - big * mp.mpc(dy[i], dy[n + i]) for i, a in enumerate(z)]
    return best


def masses(p, h, hd, phi, top):
    """Singular values of every matrix at the point (string units; products with at most TOP vevs, coefficients of their own draw), light pairs and Yukawas not separated."""
    c = p.c0
    terms = p.terms
    ms = c.matrices(h, hd)
    legs = sorted({tuple(sorted(f)) for rows, cols, term, _ in ms.values() for a in rows for b in cols if (f := term(a, b)) is not None})
    t, nu = pr.table(p.hid, terms, legs)
    g = np.random.default_rng(77)
    z = (g.normal(size=nu) + 1j * g.normal(size=nu)) / np.sqrt(2)
    val = {k: sum(np.prod([phi[j] for j in m]) * LAM ** (len(full) - 3) * sum(x * z[a] for a, x in u.items()) for m, full, u in lst if len(m) <= top) if lst else 0 for k, lst in t.items()}
    out = {}
    for tag, (rows, cols, term, want) in ms.items():
        a = np.array([[0 if (f := term(x, y)) is None else val[tuple(sorted(f))] for y in cols] for x in rows], complex).reshape(len(rows), len(cols))
        out[tag] = want, [float(f"{v:.3g}") for v in np.linalg.svd(a, compute_uv=False)[: max(want, 0)]]
    return out


def main(cache, sets, out, key, top, starts, seed="1", line="-1", up="1.0"):
    s = [r for r in map(json.loads, open(sets, encoding="utf8")) if r["key"] == key and (r.get("full") or "names" in r)][int(line)]
    x = s.get("full") or s
    c = next(zs.cache(cache, {key}))
    at = {n: i for i, n in enumerate(c.name)}
    on, top = [at[n] for n in x["names"]], int(top)
    p = Point(c, on, top, int(seed))
    n = len(on)
    print(key, "vevs", n, "F", p.ne, "monomials", len(p.r), "degree of W", top, flush=True)
    best, hits = search(p.every, n, int(starts), 7, up=float(up), log=True)
    if best is None:
        print("no start stays away from zero vevs")
        return
    sv = np.linalg.svd(p.every(best[1])[1], compute_uv=False)
    v, z = newton(p, best[1])
    vev = np.array([abs(complex(mp.exp(a))) for a in z])
    phi = {i: complex(mp.exp(a)) for i, a in zip(on, z, strict=True)}
    o = {"key": key, "degree": top, "seed": int(seed), "names": x["names"], "H_u": s["H_u"], "H_d": x["H_d"], "zeros": [hits, int(starts)], "V": mp.nstr(v, 3), "rank": int((sv > 1e-9 * sv[0]).sum()), "real unknowns": 2 * n,
         "vevs": [float(vev.min()), float(np.median(vev)), float(vev.max())], "masses": masses(p, at[s["H_u"]], at[x["H_d"]], phi, top - 2), "point": [[mp.nstr(mp.re(a), 50), mp.nstr(mp.im(a), 50)] for a in z]}  # fmt: skip
    print({k: v for k, v in o.items() if k not in ("names", "point")}, flush=True)
    with open(out, "a", encoding="utf8") as f:
        f.write(json.dumps(o, default=lambda q: q.item()) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
