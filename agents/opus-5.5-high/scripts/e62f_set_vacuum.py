# ruff: noqa: E501
"""F = D = 0 on one set of vevs with generic coefficients (task e62f-set).

W: every allowed term up to the degree of the term list; the coefficient of a component monomial is a random combination (normal numbers) of the hidden invariants of its
multiplets, so the relations of broken gauge invariance hold. Unknowns: x_j = exp(u_j + i a_j) (string units). D = 0: sum |x|^2 q = -XI Tr q.
XI = g^2 / (192 pi^2) is 2.6e-4 for g^2 = 1/2. Every F equation is divided by its largest term in the search; V = sum |F|^2 + sum D^2 is not.
Run: python FILE LABELS.pkl TERMS.pkl CHAR DEGREE SETS.jsonl XI STARTS OUT.jsonl
"""

import json
import sys
import time

import numpy as np
from e62f_set_rules import guard, memory
from e62f_set_search import ONE, Problem


class Vacuum:
    def __init__(self, p, names, xi, seed=0):
        self.p, c = p, p.c
        self.names, self.xi = names, xi
        self.on = [c.of[p.pos(n)] for n in names]
        s = np.uint64(sum(1 << j for j in self.on))
        b = p.bits(s)
        k = np.flatnonzero(((p.bm & ~s) == 0) & ~b[p.bz])
        rng, r = np.random.default_rng(seed), {}
        self.eq = []
        for z in np.unique(p.bz[k]):
            e, co = [], []
            for t in p.bt[k[p.bz[k] == z]]:
                f = [c.v[i] for i in np.repeat(np.arange(p.n), p.ex[t].astype(int))]
                ids = tuple(sorted(c.comp[j][0] for j in f))
                mono, base = c.tensor(f)
                big = tuple(sorted(c.comp[j] for j in f if len(c.d["mult"][c.comp[j][0]]["high"]) > 1))
                if ids not in r:
                    r[ids] = rng.normal(size=len(base)) * len(mono) ** 0.5
                x = p.ex[t].copy()
                x[z] = 0
                e.append(x[self.on])
                co.append(r[ids] @ base[:, mono.index(big)])
            self.eq.append((c.name[c.v[z]], np.array(e), np.array(co)))
        assert not ((p.wm & ~s) == 0).any(), "a term of W is on"
        self.a = p.a[:, self.on]
        self.t = p.b * xi

    def values(self, y):
        """F (each with its largest term) and D."""
        n = len(self.on)
        z = y[:n] + 1j * y[n:]
        f, big = [], []
        for _, e, co in self.eq:
            w = co * np.exp(e @ z)
            f.append(w.sum())
            big.append(np.abs(w).max())
        return np.array(f), np.array(big), self.a @ np.exp(2 * y[:n]) - self.t

    def jac(self, z):
        """dF/dz, each F divided by its largest term (complex logs z)."""
        out, f = [], []
        for _, e, co in self.eq:
            w = co * np.exp(e @ z)
            m = np.abs(w).max()
            f.append(w.sum() / m)
            out.append((w / m) @ e)
        return np.array(f), np.array(out)

    def flat(self, z):
        """The point of the complexified gauge orbit of exp(z) with D = 0 (convex minimum, Newton)."""
        a, t = self.a, self.t
        q, s, _ = np.linalg.svd(a, full_matrices=False)
        lam, u = np.zeros(len(t)), z.real
        val = lambda m: np.exp(2 * np.minimum(u + m @ a, 200)).sum() / 2 - t @ m  # noqa: E731
        for _ in range(400):
            w = np.exp(2 * (u + lam @ a))
            g = a @ w - t
            if np.abs(g).max() < 1e-15 * max(1, np.abs(t).max()):
                break
            h = 2 * (a * w) @ a.T
            d = -np.linalg.lstsq(h + 1e-300 * np.eye(len(t)), g, rcond=1e-15)[0]
            k, v0 = 1.0, val(lam)
            while val(lam + k * d) > v0 + 1e-4 * k * (g @ d) and k > 1e-12:
                k /= 2
            lam = lam + k * d
        return u + lam @ a + 1j * z.imag

    def newton(self, z, steps=200):
        for _ in range(steps):
            f, j = self.jac(z)
            r = np.abs(f).max()
            if r < 1e-14:
                break
            d = -np.linalg.lstsq(j, f, rcond=1e-12)[0]
            k = min(1.0, 1.0 / np.abs(d).max())
            while k > 1e-6 and np.linalg.norm(self.jac(z + k * d)[0]) > (1 - 0.1 * k) * np.linalg.norm(f):
                k /= 2
            if k <= 1e-6:
                break
            z = z + k * d
        return z, float(np.abs(self.jac(z)[0]).max())

    def solve(self, starts, seed=0, log=print):
        """Smallest largest |x| found over F = D = 0: Newton for F, D = 0 along the gauge orbit, then downhill along the solutions."""
        n, rng, best = len(self.on), np.random.default_rng(seed), None
        good = 0
        for k in range(starts):
            z = rng.normal(0, rng.uniform(0.2, 2), n) + 1j * rng.uniform(-np.pi, np.pi, n)
            z, r = self.newton(z)
            if r > 1e-11:
                continue
            good += 1
            z = self.flat(z)
            size = lambda y: np.log(np.sum(np.exp(8 * y.real))) / 8  # noqa: E731  soft maximum of log |x|
            step, now = 0.3, size(z)
            for _ in range(150):
                _, j = self.jac(z)
                full = np.vstack([j, self.a])
                _, sv, vh = np.linalg.svd(full, full_matrices=True)
                null = vh[int((sv > 1e-9 * sv[0]).sum()) :].conj()
                if not len(null) or step < 1e-4:
                    break
                w = null.T @ rng.normal(size=(len(null), 2)) @ (1, 1j)
                y, r = self.newton(z + step * w / np.abs(w).max(), 30)
                if r < 1e-11 and size(y := self.flat(y)) < now:
                    z, now, step = y, size(y), step * 1.5
                else:
                    step *= 0.85
            z, r = self.newton(z)
            z = self.flat(z)
            f, _, d = self.values(np.r_[z.real, z.imag])
            v = float((np.abs(f) ** 2).sum() + (d**2).sum())
            top = float(np.exp(z.real.max()))
            if best is None or top < best[0]:
                best = top, v, z, r
                log(k, f"max |x| {top:.3g} min {np.exp(z.real.min()):.2g} V {v:.1e} relative F {r:.0e} free directions {len(null)}", flush=True)
        log("starts", starts, "solutions of F = 0", good, flush=True)
        return best

def main(labels, terms, char, deg, sets, xi, starts, out):
    guard()
    p = Problem(labels, terms, int(char), int(deg))
    for line in open(sets, encoding="utf8"):
        r = json.loads(line)
        if r["char"] != int(char) or not r.get("set") or r["deg"] != int(deg):
            continue
        t0 = time.time()
        v = Vacuum(p, r["set"], float(xi))
        print("vevs", len(v.on), "equations", len(v.eq), "terms", sum(len(c) for _, _, c in v.eq), flush=True)
        b = v.solve(int(starts))
        if b is None:
            continue
        top, pot, y, rel = b
        z = {"char": int(char), "deg": int(deg), "xi": float(xi), "largest |x|": top, "relative F": rel, "V": pot, "seconds": round(time.time() - t0), "names": r["set"], "log |x|": y.real.tolist(), "phase": y.imag.tolist()}
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps(z) + "\n")
        print({a: float(f"{np.exp(b):.2g}") for a, b in zip(r["set"], y.real, strict=True)}, f"{memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])