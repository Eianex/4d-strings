# ruff: noqa: E501
"""D = 0 and F = 0 points on sets 1 and 2 of su3_7_nine.py, W truncated at degree TOP, one fixed example of the unknown coefficients.

The point only illustrates the counting argument of the report: the claim is that such a point exists for generic coefficients.
Run: python FILE SET TOP SIZE [SEED]     (writes data/su3_7_nine_point_SET.json)
"""

import json
import sys

import mpmath as mp
import numpy as np
import su3_7_lattice as la
import su3_7_nine as nn
import su3_7_nine_w as nw
from scipy.optimize import least_squares

mp.mp.dps = 60


class Eqs:
    def __init__(self, n, top, seed=1):
        self.p = p = nw.Potential(n, seed)
        self.on = p.on
        s = la.Search()
        b, bad = s.violations(np.array(p.on))
        self.bad = [x for x in bad if x >= 0]
        po = p.poly([(x,) for x in self.bad], top)
        self.f = {}
        for x in self.bad:
            r = [([list(p.on).index(i) for i in m if i != x], v) for m, v in po.items() if x in m]
            if r:
                self.f[x] = r
        # D terms: the Cartan charges, and the generators that map the set into itself
        self.q = p.t.m[p.on][:, :7]
        self.off = []
        for f, i, j, r in nn.roots():
            if i < j and la.coords(b, r) is not None:
                self.off.append(self.pairs(f, i, j))

    def pairs(self, f, i, j):
        """Terms conj(z_a) z_b s of the generator E_ij of a factor on the set (one-component fields; A summed over colour is a unit vector)."""
        ax = {"Y2": 1, "X1": 3, "X2": 4}[f]
        out = []
        idx = {}
        for a, x in enumerate(self.on):
            idx[self.p.tag[x], self.p.comp[x][0][0]] = a
        for a, x in enumerate(self.on):
            nm, ix = self.p.tag[x], self.p.comp[x][0][0]
            for leg, (fac, s) in enumerate(nw.sw.axes(nm)):
                if fac != ax:
                    continue
                src, dst = (j, i) if s > 0 else (i, j)
                if ix[leg] == src:
                    y = tuple(dst if k == leg else v for k, v in enumerate(ix))
                    if (nm, y) in idx:
                        out.append((idx[nm, y], a, s))
        return out

    def __call__(self, z, num=complex):
        """F conditions, then D conditions (real), for a list of complex numbers."""
        fs = []
        for r in self.f.values():
            t = 0
            for m, v in r:
                x = v if num is complex else mp.mpf(v)
                for i in m:
                    x = x * z[i]
                t += x
            fs.append(t)
        n2 = [abs(x) ** 2 for x in z]
        d = [sum(int(q) * x for q, x in zip(c, n2, strict=True)) for c in self.q.T]
        cj = np.conj if num is complex else mp.conj
        d += [sum(s * cj(z[a]) * z[b] for a, b, s in t) for t in self.off]
        return fs, d


def solve(e, size, rng, tries=40, floor=1e-3):
    n = len(e.on)
    sc = {x: size ** min(len(m) for m, _ in r) for x, r in e.f.items()}

    def res(x):
        z = (x[:n] + 1j * x[n:]) * size
        f, d = e(z)
        f = np.array([a / sc[k] for a, k in zip(f, e.f, strict=True)])
        d = np.array(d) / size**2
        return np.concatenate([f.real, f.imag, d.real, d.imag, [np.vdot(z, z).real / size**2 - n / 2]])

    best = None
    for _ in range(tries):
        r = least_squares(res, rng.normal(size=2 * n) * 0.7, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
        z = (r.x[:n] + 1j * r.x[n:]) * size
        if np.linalg.norm(r.fun) < 1e-11:
            lo = float(np.sort(np.abs(z))[0] / size)
            if best is None or lo > best[0]:
                best = lo, z
    return best


def refine(e, z, steps=6):
    """Newton with the pseudo-inverse in 60 digits (numerical Jacobian from double precision is enough: quadratic loss is made up by more steps)."""
    n = len(z)
    x = [mp.mpf(v) for v in np.concatenate([z.real, z.imag])]

    def res(x, num):
        w = [num(a, b) for a, b in zip(x[:n], x[n:], strict=True)]
        f, d = e(w, num)
        g = [*f, *d]
        return [t.real if hasattr(t, "real") else t for t in g] + [t.imag if hasattr(t, "imag") else 0 for t in g]

    def jac(x):
        y = np.array([float(v) for v in x])
        cols = []
        for k in range(2 * n):
            h = np.zeros(2 * n)
            h[k] = 1e-6
            cols.append((np.array(res(y + h, complex), float) - np.array(res(y - h, complex), float)) / 2e-6)
        return np.array(cols).T

    for _ in range(steps * 4):
        r = res(x, mp.mpc)
        j = jac(x)
        scale = np.abs(j).max(1)
        scale[scale == 0] = 1
        inv = np.linalg.pinv(j / scale[:, None], rcond=1e-9)
        top = max(abs(v) for v in r)
        if top < mp.mpf(10) ** -52:
            break
        rs = [mp.mpf(v) / mp.mpf(s) for v, s in zip(r, scale, strict=True)]
        m = max(abs(v) for v in rs)
        step = inv @ np.array([float(v / m) for v in rs])
        x = [a - m * mp.mpf(b) for a, b in zip(x, step, strict=True)]
    f, d = e([mp.mpc(a, b) for a, b in zip(x[:n], x[n:], strict=True)], mp.mpc)
    v = sum(abs(t) ** 2 for t in f) + sum(abs(t) ** 2 for t in d)
    s = np.linalg.svd(jac(x) / scale[:, None], compute_uv=False)
    return [mp.mpc(a, b) for a, b in zip(x[:n], x[n:], strict=True)], v, s


def main(n, top, size, seed=1):
    e = Eqs(n, top, seed)
    print("set", n, "equations", {e.p.t.name(x): len(r) for x, r in e.f.items()}, "non-diagonal D terms", len(e.off))
    b = solve(e, size, np.random.default_rng(seed))
    if b is None:
        print("no point found")
        return
    z, v, s = refine(e, b[1])
    print("V =", mp.nstr(v, 3), "| rank of the conditions", int((s > 1e-9 * s[0]).sum()), "of", len(z) * 2, "real numbers")
    print({e.p.t.name(i): mp.nstr(abs(x), 5) for i, x in zip(e.on, z, strict=True)})
    out = {"what": "one example of the unknown coefficients (seed), W up to degree top", "set": n, "top": top, "seed": seed, "fields": [[int(i), e.p.t.name(i)] for i in e.on], "z": [[mp.nstr(x.real, 50), mp.nstr(x.imag, 50)] for x in z], "V": mp.nstr(v, 5)}
    (nn.ss.DATA / f"su3_7_nine_point_{n}.json").write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]) if len(sys.argv) > 4 else 1)
