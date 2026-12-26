# ruff: noqa: E501
"""D = 0 and F = 0 of the SU(3)^7 model (reading CNcNNW) with W cut at a degree (task su3-7-vacuum).

W3 exact (coefficient 1 for B1 B2 B3 and for every B3 P_i C component; det E_i and P_i E_i F_i are zero), higher terms drawn
(su3_7_poly.draw).  Unknowns: the 64 neutral scalars.  Double precision here; certificates in su3_7_cert.py.
Run: python FILE TOP SEEDS(a-b) STARTS OUT.jsonl [LAW] [SIZE]
"""

import json
import pickle
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import su3_7_flat as sf
import su3_7_poly as po
import su3_7_read as sr
import su3_7_vacuum as sv
import su3_7_w as sw

TMP = Path("/tmp/su3-7-vacuum")
SECT = "QudeL8W"


class Poly:
    """Sum of monomials: value, gradient, second derivatives.  Index n stands for 1."""

    def __init__(self, terms, n):
        self.n = n
        d = max((len(m) for m in terms), default=1)
        self.i = np.array([[*m, *[n] * (d - len(m))] for m in terms]).reshape(-1, d)
        self.c = np.array(list(terms.values()))
        self.d = d
        self.deg = (self.i < n).sum(1)

    def _x(self, z):
        return np.append(z, 1.0)[self.i]

    def grad(self, z):
        x = self._x(z)
        g = np.zeros(self.n + 1, complex)
        left = np.cumprod(np.hstack([np.ones((len(x), 1)), x[:, :-1]]), 1)
        right = np.cumprod(np.hstack([np.ones((len(x), 1)), x[:, :0:-1]]), 1)[:, ::-1]
        np.add.at(g, self.i, self.c[:, None] * left * right)
        return g[: self.n]

    def hess(self, z):
        x = self._x(z)
        h = np.zeros((self.n + 1) ** 2, complex)
        for p in range(self.d):
            for q in range(p + 1, self.d):
                rest = np.prod(np.delete(x, (p, q), 1), axis=1) * self.c
                h += np.bincount(self.i[:, p] * (self.n + 1) + self.i[:, q], rest.real, (self.n + 1) ** 2) + 1j * np.bincount(self.i[:, p] * (self.n + 1) + self.i[:, q], rest.imag, (self.n + 1) ** 2)
        h = h.reshape(self.n + 1, -1)[: self.n, : self.n]
        return h + h.T


class Model:
    def __init__(self, top):
        self.top = top
        self.tab = pickle.loads((TMP / f"poly_{top}.pkl").read_bytes())
        self.md = sf.Model()
        self.emb, self.ys = sr.pick(2)
        com = sv.commutant(self.md, self.emb, self.ys)
        gen = self.md.gen.reshape(-1, self.md.dim, self.md.dim)
        g = np.tensordot(com, gen, 1)
        self.vars = {"N": po.Vars(), **{s: po.Vars(s) for s in (*SECT, *po.TRIPLES)}}
        self.emb_n = po.embedding(self.vars["N"], self.md)
        self.g = np.array([self.emb_n.conj().T @ x @ self.emb_n for x in g])
        self.gen = gen
        rng = np.random.default_rng(1)
        self.cubic = {}
        for s, v in self.vars.items():
            t = Counter()
            for c, f, p in sw.cubic_terms():
                m, co = v.expand(f, [p], rng)
                for a, b in zip(m, co[:, 0], strict=True):
                    t[a] += c * b
            self.cubic[s] = dict(t)

    def w(self, seed, law="A", top=None):
        """Poly of W on the neutral scalars."""
        co = po.draw(self.tab["N"], seed, law, top or self.top)
        t = Counter(self.cubic["N"])
        for k, _n, m, a in self.tab["N"]:
            if k in co and m:
                for x, y in zip(m, a @ co[k], strict=True):
                    t[x] += y
        return Poly(dict(t), 64)

    def moment(self, z):
        return np.real((self.g @ z) @ z.conj())

    def group(self, z, tol=1e-6):
        ub, s = sf.unbroken(self.md, self.emb_n @ z, tol)
        return sf.structure(ub), s

    def mass(self, s, z, seed, law="A", top=None):
        """Mass matrix [x copies, y copies] of a sector, terms of W of total degree <= top."""
        names, part, rows = self.tab[s]
        co = po.draw(rows, seed, law, top or self.top)
        nx = sum(p == 1 for p in part)
        out = np.zeros((nx, len(part) - nx), complex)
        zz = np.append(z, np.ones(len(part)))
        items = [(m, c) for m, c in self.cubic[s].items()]
        for k, _n, m, a in rows:
            if k in co:
                items += list(zip(m, a @ co[k], strict=True))
        for m, c in items:
            x, y = [i - 64 for i in m if i >= 64]
            out[x, y - nx] += c * np.prod(zz[list(m)])
        return out

    def goldstone(self, s, z):
        """Directions eaten by the broken generators in the x and y copies of a sector (columns)."""
        v = self.vars[s]
        e = po.embedding(v, self.md)[:, 64:]
        t = self.gen @ (self.emb_n @ z)
        # complexified gauge orbit: T phi for all generators, projected on the x and on the y copies
        p = np.array(v.part[64:])
        out = []
        for k in (1, 2):
            a = (e[:, p == k].conj().T @ t.T)
            u, sv_, _ = np.linalg.svd(a)
            out.append(u[:, : int((sv_ > 1e-8 * max(1, np.linalg.norm(z))).sum())])
        return out

    def spectrum(self, z, seed, law="A", top=None):
        """{sector: (rows, columns, eaten x, eaten y, singular values of the mass matrix)}."""
        out = {}
        for s in SECT:
            m = self.mass(s, z, seed, law, top)
            gx, gy = self.goldstone(s, z)
            out[s] = (*m.shape, gx.shape[1], gy.shape[1], np.linalg.svd(m, compute_uv=False))
        return out


def lm(fun, x, steps=300, tol=1e-15):
    """Levenberg-Marquardt with a least-squares step; fun returns (residual, jacobian)."""
    lam = 1e-3
    r, j = fun(x)
    c = r @ r
    for _ in range(steps):
        if c < tol**2:
            break
        a = j.T @ j
        g = j.T @ r
        for _ in range(12):
            dx = np.linalg.solve(a + lam * np.eye(len(x)) * max(1e-12, np.trace(a) / len(x)), -g)
            r2, j2 = fun(x + dx)
            c2 = r2 @ r2
            if c2 < c:
                break
            lam *= 5
        else:
            break
        done = c2 > c * (1 - 1e-10) and c < 1e-24
        x, r, j, c = x + dx, r2, j2, c2
        lam = max(lam / 5, 1e-14)
        if done:
            break
    return x, float(c) ** 0.5


def equations(m, w, on=None, size=None):
    """fun(x) for lm: F for all 64 scalars, D for the commutant, |z|^2 = size if given; x = real and imaginary parts of z[on]."""
    on = np.arange(64) if on is None else np.asarray(on)

    def full(x):
        z = np.zeros(64, complex)
        z[on] = x[: len(on)] + 1j * x[len(on) :]
        return z

    def fun(x):
        z = full(x)
        f, h = w.grad(z), w.hess(z)[:, on]
        gz = m.g @ z
        d = np.real(gz @ z.conj())
        dm = 2 * gz[:, on]
        r = [f.real, f.imag, d]
        j = [np.hstack([h.real, -h.imag]), np.hstack([h.imag, h.real]), np.hstack([dm.real, dm.imag])]
        if size is not None:
            r.append([np.vdot(z, z).real - size])
            j.append(2 * np.concatenate([z.real[on], z.imag[on]])[None])
        return np.concatenate(r), np.vstack(j)

    return fun, full


def main(top, seeds, starts, out, law="A", size=1.0):
    m = Model(top)
    a, b = map(int, seeds.split("-"))
    fh = open(out, "a")  # noqa: SIM115
    for seed in range(a, b + 1):
        w = m.w(seed, law)
        rng = np.random.default_rng([seed, 77])
        for k in range(starts):
            t0 = time.time()
            z = rng.normal(size=64) + 1j * rng.normal(size=64)
            z *= (size / np.vdot(z, z).real) ** 0.5
            fun, full = equations(m, w, size=size)
            x, r = lm(fun, np.concatenate([z.real, z.imag]))
            z = full(x)
            n = np.vdot(z, z).real
            st, _ = m.group(z / max(n, 1e-30) ** 0.5)
            blocks = {b: round(float(np.linalg.norm(z[[i for i, y in enumerate(m.vars["N"].names) if y == b]])), 2) for b in dict.fromkeys(m.vars["N"].names)}
            left = ""
            if r < 1e-11:
                sp_ = m.spectrum(z, seed, law)
                left = {s: min(a, b) - int((v > 1e-8).sum()) - min(gx, gy) for s, (a, b, gx, gy, v) in sp_.items()}
            print(seed, k, blocks, left, f"residual {r:.1e} |z|^2 {n:.3g} max {np.abs(z).max():.2g} group {st} [{time.time() - t0:.0f} s]", flush=True)
            if r < 1e-11 and n > 1e-3:
                fh.write(json.dumps({"seed": seed, "law": law, "top": top, "z": [[x.real, x.imag] for x in z], "group": st, "residual": r}) + "\n")
                fh.flush()


if __name__ == "__main__":
    a = sys.argv
    main(int(a[1]), a[2], int(a[3]), a[4], a[5] if len(a) > 5 else "A", float(a[6]) if len(a) > 6 else 1.0)
