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
import z3xz6_vacua as vc
from scipy.optimize import least_squares


def coefficient(rng, n):
    return rng.uniform(0.5, 1.5, n) * np.exp(2j * np.pi * rng.random(n))


class Vacuum:
    def __init__(self, e, on, kw=9, km=8):
        self.e, self.on, self.m = e, list(on), e.m
        pos = {i: k for k, i in enumerate(self.on)}
        self.w = []                                       # exponent rows over A + one field outside
        rows, out = [], []
        s = set(self.on)
        for d in range(3, kw + 1):
            for r in e.mo.find((), d).tolist():
                off = [i for i in r if i not in s]
                if len(off) > 1:
                    continue
                if not vc.present(e.mo, (), r):
                    continue
                x = np.zeros(len(self.on), int)
                for i in r:
                    if i in s:
                        x[pos[i]] += 1
                rows.append(x)
                out.append(off[0] if off else -1)
        self.x, self.out = np.array(rows).reshape(-1, len(self.on)), np.array(out, int)
        q = ct.embed([self.m.f.f[int(e.mo.ids[i])].charge for i in self.on])
        allq = ct.embed([x.charge for x in self.m.f.f])
        b = np.linalg.svd(q, full_matrices=False)
        k = int((b[1] > 1e-8).sum())
        self.q, self.t = q @ b[2][:k].T, allq.sum(0) @ b[2][:k].T / 48 / np.pi**2
        assert abs((allq.sum(0) ** 2).sum() - (allq.sum(0) @ b[2][:k].T @ b[2][:k]) @ allq.sum(0)) < 1e-6
        self.km = km

    def equations(self):
        """{field: number of terms} of the F equations that are not identically zero."""
        c = Counter()
        for x, o in zip(self.x, self.out, strict=True):
            if o >= 0:
                c[f"off {o}"] += 1
            else:
                for i in np.flatnonzero(x):
                    c[f"on {self.on[i]}"] += 1
        return dict(c)

    def forces(self, v, c):
        mono = c * np.prod(v ** self.x, axis=1)
        f = [mono[self.out == o].sum() for o in sorted(set(self.out[self.out >= 0].tolist()))]
        ins = self.out < 0
        f += (((mono[ins, None] * self.x[ins]).sum(0)) / v).tolist()
        return np.array(f), mono[ins].sum()

    def solve(self, rng, tries=30):
        n, c = len(self.on), coefficient(rng, len(self.x))
        best = None
        for _ in range(tries):
            z = np.r_[np.log(rng.uniform(0.05, 0.3, n)), 2 * np.pi * rng.random(n)]

            def res(z):
                v = np.exp(z[:n] + 1j * z[n:])
                f, _ = self.forces(v, c)
                d = np.abs(v) ** 2 @ self.q + self.t
                return np.r_[f.real, f.imag, d] * 30

            r = least_squares(res, z, method="trf", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                              max_nfev=400, bounds=(np.r_[np.full(n, -7.0), np.full(n, -np.inf)],
                                                    np.r_[np.full(n, 0.3), np.full(n, np.inf)]))
            size = np.abs(res(r.x)).max() / 30
            v = np.exp(r.x[:n] + 1j * r.x[n:])
            if size < 1e-9 and (best is None or np.abs(v).min() > np.abs(best[0]).min()):
                best = v, c, size
                if np.abs(v).min() > 0.02:
                    break
        return best

    def terms(self, *lists):
        """{index tuple: [exponent rows]} of the allowed terms fields x A^k."""
        if not hasattr(self, "small"):
            self.small = vc.Monomials(self.m, (self.km + 1) // 2,
                                      [int(self.e.mo.ids[i]) for i in self.on])
        out = {}
        for x in itertools.product(*(enumerate(a) for a in lists)):
            f = tuple(i for _, i in x)
            got = []
            for k in range(max(0, 3 - len(f)), self.km + 1):
                if k == 0:
                    if self.m.f.allowed(f):
                        got.append([0] * len(self.on))
                    continue
                for r in self.small.find(f, k).tolist():
                    if vc.present(self.small, f, r):
                        got.append(np.bincount(r, minlength=len(self.on)).tolist())
            if got:
                out[tuple(i for i, _ in x)] = np.array(got)
        return tuple(len(a) for a in lists), out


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
