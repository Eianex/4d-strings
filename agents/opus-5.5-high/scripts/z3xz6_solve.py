"""Vacua with numbers: F = D = 0 for one set of vevs with random coefficients, and what stays light.

The set comes from z3xz6_vacua.higgs. Every allowed term gets a coefficient of modulus 0.5 to 1.5 and
random phase (one for each monomial); vevs in units of M_s = 1/sqrt(alpha'),
sum |v|^2 q = - Tr q / (48 pi^2). Terms of W of degree <= KW, masses with <= KM vevs.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE KEY WHICH "[positions]" [KW KM DRAWS]
"""

import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_orders as zo
import z3xz6_vacua as vc
from scipy.optimize import least_squares


def coefficient(rng, n):
    return rng.uniform(0.5, 1.5, n) * np.exp(2j * np.pi * rng.random(n))


class Vacuum:
    """F = D = 0 on the set `on` (positions in e.ids), hidden SU(2) covariant W with random numbers."""

    def __init__(self, e, on, kw=10):
        self.e, self.m, self.on = e, e.m, list(on)
        ids, n = e.ids, len(e.ids)
        pos = {i: k for k, i in enumerate(ids)}
        up = {}
        for t in zo.lowering(self.m.f):
            up.update({pos[i]: pos[j] for i, j in t.items() if i in pos and j in pos})
        self.up = up                                      # one simple root acts on neutral fields
        self.mono, self.space = [], []
        for d in range(3, kw + 1):
            rows = [tuple(r) for r in e.mo.find((), d).tolist()]
            if not rows:
                continue
            idx, im, ent = {r: k for k, r in enumerate(rows)}, {}, []
            for r, k in idx.items():
                for i, c in Counter(r).items():
                    if i in up:
                        y = list(r)
                        y.remove(i)
                        y = tuple(sorted([*y, up[i]]))
                        ent.append((im.setdefault(y, len(im)), k, c))
            if im:
                a = np.zeros((len(im), len(rows)))
                for r, k, c in ent:
                    a[r, k] += c
                _, sv, vh = np.linalg.svd(a)
                null = vh[int((sv > 1e-9).sum()):]
            else:
                null = np.eye(len(rows))
            self.mono.append(np.array([np.bincount(r, minlength=n) for r in rows]))
            self.space.append(null)
        # only terms with at most one field outside `on` matter
        self.off = [i for i in range(n) if i not in set(self.on)]
        q = ct.embed([self.m.f.f[i].charge for i in ids])
        allq = ct.embed([x.charge for x in self.m.f.f])
        b = np.linalg.svd(q, full_matrices=False)
        k = int((b[1] > 1e-8).sum())
        self.q, self.t = q @ b[2][:k].T, allq.sum(0) @ b[2][:k].T / 48 / np.pi**2
        assert abs((self.t**2).sum() * (48 * np.pi**2) ** 2 - (allq.sum(0) ** 2).sum()) < 1e-6
        self.pairs = [(i, j) for i, j in up.items()]

    def draw(self, rng):
        """Coefficients of all monomials: one random number for each invariant, size ~ 1."""
        out = []
        for m, s in zip(self.mono, self.space, strict=True):
            c = coefficient(rng, len(s)) @ s
            big = np.abs(s).max(0)
            out.append(c / np.where(big > 0, np.sqrt((s**2).sum(0)) + 1e-300, 1))
        keep, x, c = [], np.vstack(self.mono), np.concatenate(out)
        del keep
        ok = (x[:, self.off].sum(1) <= 1) & (np.abs(c) > 1e-12)
        return x[ok], c[ok]

    def equations(self, x, c):
        """(number of the F equation, coefficient, exponents on `on`) of every term, and the list of
        fields with an equation."""
        eq, co, ex = [], [], []
        off = x[:, self.off].sum(1)
        for i in range(x.shape[1]):
            k = (x[:, i] > 0) & (off == (0 if i in set(self.on) else 1))
            y = x[k].copy()
            y[:, i] -= 1
            eq += [i] * int(k.sum())
            co.append(c[k] * x[k, i])
            ex.append(y[:, self.on])
        eq = np.array(eq, int)
        names, num = np.unique(eq, return_inverse=True)
        return names.tolist(), num, np.concatenate(co), np.vstack(ex)

    def solve(self, rng, tries=20, low=0.03, size0=0.17, drawn=None):
        """(vevs of all fields, largest relative residual, terms) of the best of `tries` starts."""
        n = len(self.on)
        x, c = drawn or self.draw(rng)
        names, num, co, ex = self.equations(x, c)
        m = len(names)
        deg = np.full(m, 99)
        np.minimum.at(deg, num, ex.sum(1))
        w = co / size0 ** deg[num]
        where = {i: k for k, i in enumerate(self.on)}
        pairs = [(where[i], where[j]) for i, j in self.pairs if i in where and j in where]
        q, best = self.q[self.on], None

        def parts(z):
            t = w * np.exp(ex @ (z[:n] + 1j * z[n:]))
            v = np.exp(z[:n] + 1j * z[n:])
            return t, v

        def res(z):
            t, v = parts(z)
            f = np.bincount(num, t.real, m) + 1j * np.bincount(num, t.imag, m)
            d = np.abs(v) ** 2 @ q + self.t
            o = sum(v[j].conjugate() * v[i] for i, j in pairs) + 0j
            return np.r_[f.real, f.imag, 20 * d, 20 * o.real, 20 * o.imag]

        def jac(z):
            t, v = parts(z)
            g = np.zeros((m, n), complex)
            np.add.at(g, num, t[:, None] * ex)
            d = 2 * (np.abs(v) ** 2)[:, None] * q
            o1, o2 = np.zeros(n, complex), np.zeros(n, complex)
            for i, j in pairs:
                a = v[j].conjugate() * v[i]
                o1[i] += a
                o1[j] += a
                o2[i] += 1j * a
                o2[j] -= 1j * a
            zero = np.zeros((q.shape[1], n))
            return np.vstack([np.c_[g.real, -g.imag], np.c_[g.imag, g.real], 20 * np.c_[d.T, zero],
                              20 * np.r_[o1.real, o2.real], 20 * np.r_[o1.imag, o2.imag]])

        for _ in range(tries):
            z = np.r_[np.log(rng.uniform(0.05, 0.3, n)), 2 * np.pi * rng.random(n)]
            r = least_squares(res, z, jac=jac, method="trf", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                              max_nfev=400, bounds=(np.r_[np.full(n, np.log(low)), np.full(n, -np.inf)],
                                                    np.r_[np.zeros(n), np.full(n, np.inf)]))
            size = np.abs(r.fun).max()
            if best is None or size < best[1]:
                v = np.zeros(len(self.q), complex)
                v[self.on] = np.exp(r.x[:n] + 1j * r.x[n:])
                best = v, float(size), (x, c), dict(zip(names, np.abs(
                    r.fun[:m] + 1j * r.fun[m: 2 * m]).round(6).tolist(), strict=True))
            if size < 1e-9:
                break
        return best


def tensor(tab, v, rng):
    shape, ent = tab
    a = np.zeros(shape, complex)
    for i, x in ent.items():
        a[i] = coefficient(rng, len(x)) @ np.prod(v**x, axis=1)
    return a


def lowest(tab):
    shape, ent = tab
    a = np.full(shape, -1)
    for i, x in ent.items():
        a[i] = int(x.sum(1).min())
    return a


def light(mat, n):
    """(light rows, light columns) as the n and n + excess smallest singular directions."""
    u, s, vh = np.linalg.svd(mat)
    r = len(s) - n
    return u[:, r:].conj().T, vh[r:].conj(), s


def analyse(e, on, kw=9, km=8, draws=8, seed=1):
    t0, m = time.time(), e.m
    g, v0 = m.sets(), Vacuum(e, on, kw, km)
    print("vevs", len(on), "terms of W, dW", len(v0.x), "F equations", v0.equations(), flush=True)
    fr = vc.fractional(m)
    tab = {"H L": v0.terms(g["Hu+"], g["L-"]), "D d": v0.terms(g["D"], g["d"]),
           "E e": v0.terms(g["E"], g["e"]), "T3": v0.terms(*fr["T3"]), "D0": v0.terms(*fr["D0"]),
           "S1": v0.terms(*fr["S1"]),
           "W3": v0.terms(m.t[0, 0, 2, 0], m.t[0, 0, -2, 0])}
    v0.km = min(km, 6)
    yuk = {"up": v0.terms(g["Q"], g["u"], g["Hu-"]), "down": v0.terms(g["Q"], g["d"], g["L-"]),
           "lep": v0.terms(g["L+"], g["L-"], g["e"])}
    print("lowest orders H_u L\n", lowest(tab["H L"]), "\nD d\n", lowest(tab["D d"]), "\nup by H_u\n",
          {i: lowest(yuk["up"])[:, :, i].tolist() for i in range(len(g["Hu-"]))},
          round(time.time() - t0), "s", flush=True)
    rng, recs = np.random.default_rng(seed), []
    for _ in range(draws):
        got = v0.solve(rng)
        if got is None:
            print("no solution")
            continue
        v, _, size = got
        rec = {"residual": float(size), "smallest, largest |v|": [float(np.abs(v).min()),
                                                                 float(np.abs(v).max())]}
        mats = {t: tensor(x, v, rng) for t, x in tab.items()}
        d0 = mats["D0"]
        for t in ("E e", "T3", "S1", "W3"):
            rec[t] = np.linalg.svd(mats[t], compute_uv=False)
        rec["D0"] = np.linalg.svd(d0, compute_uv=False)
        hu, ld, s = light(mats["H L"], 1)
        rec["H L"] = s
        hd_all = ld                                         # light L-type rows: 3 leptons + H_d
        odd = [j for j in range(ld.shape[1]) if j not in e.hd]
        # split by parity: H_d is the light direction inside e.hd
        w = hd_all[:, odd]
        uu, _, _ = np.linalg.svd(w)
        rot = uu.conj().T @ hd_all
        lep, hd = rot[:3], rot[3]
        _, d, s = light(mats["D d"], 0)
        rec["D d"] = s
        _, el, _ = light(mats["E e"], 0)
        rec["up"] = np.linalg.svd(np.einsum("ijk,k", tensor(yuk["up"], v, rng), hu[0]),
                                  compute_uv=False)
        yd = np.einsum("ijk,k,lj->il", tensor(yuk["down"], v, rng), hd, d)
        rec["down"] = np.linalg.svd(yd, compute_uv=False)
        yl = tensor(yuk["lep"], v, rng)
        yl = np.einsum("ijk,ai,j,bk->ab", yl, lep, hd, el) - np.einsum(
            "ijk,i,aj,bk->ab", yl, hd, lep, el)
        rec["lepton"] = np.linalg.svd(yl, compute_uv=False)
        rec["H_u in basis"] = np.abs(hu[0])
        rec["H_d in basis"] = np.abs(hd)
        rec["|v|"] = np.abs(v)
        rec = {k: np.round(x, 8).tolist() if isinstance(x, np.ndarray) else x for k, x in rec.items()}
        recs.append(rec)
        print(json.dumps(rec), round(time.time() - t0), "s", flush=True)
    return recs


def main(key, which, on, kw=9, km=8, draws=8):
    c, par = vc.parities(key)
    e = vc.Even(c, par[int(which)], int(kw), 1)
    analyse(e, json.loads(on), int(kw), int(km), int(draws))


if __name__ == "__main__":
    main(*sys.argv[1:])
