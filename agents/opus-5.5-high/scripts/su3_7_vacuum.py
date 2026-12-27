# ruff: noqa: E501
"""D = 0 and F = 0 (all allowed cubic terms) for the embeddings of su3_7_embed.py, and what stays massless
(task su3-7-breaking).

W3 = l1 B1 B2 B3 + sum_i c_i B3 P_i C + sum_i e_i det E_i + sum_i g_i P_i E_i F_i: every cubic term allowed by
SU(3)^7, by the sector rule (sum = 0 mod 6) and by H-momentum; A^3 and D_i^3 vanish because each is a single
(3,3,3) (its epsilon^3 is antisymmetric).  Coefficients are drawn, order one: only their being nonzero is used.
Run: python FILE dflat            D only: principal isotropy of every embedding (su3_7_dflat.json)
     python FILE flat [STARTS]    D and F, all embeddings (su3_7_flat.json)
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import su3_7_embed as se
import su3_7_flat as sf
from scipy.optimize import least_squares

DATA = Path(__file__).parent.parent / "data"
EPS = np.zeros((3, 3, 3))
for _p, _s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
    EPS[_p] = _s


def cubic(md, seed=1):
    """Symmetric tensor of third derivatives of W3 as {(i, j, k) sorted: value}, and the coefficients."""
    rng = np.random.default_rng(seed)
    at = {k: v[0] for k, v in md.blocks.items()}
    co = {"BBB": 1.0, **{f"BCP{i}": 1.0 for i in (1, 2, 3)}, **{f"EEE{i}": 1.0 for i in (1, 2, 3)}, **{f"PEF{i}": 1.0 for i in (1, 2, 3)}}
    co = {k: float(rng.uniform(0.6, 1.6)) for k in co}
    w = Counter()

    def put(i, j, k, v):
        if v:
            w[tuple(sorted((i, j, k)))] += v

    ep = [(p, EPS[p]) for p in np.ndindex(3, 3, 3) if EPS[p]]
    for a, x in ep:
        for b, y in ep:
            for c, z in ep:
                ix = [at[f"B{n + 1}"] + 9 * a[n] + 3 * b[n] + c[n] for n in range(3)]
                put(*ix, co["BBB"] * x * y * z)
    for i in range(3):
        e, f, p, cc, b = at[f"E{i + 1}"], at[f"F{i + 1}"], at[f"P{i + 1}"], at["C"], at["B3"]
        for a, x in ep:
            if a != (0, 1, 2):
                continue
            for q, y in ep:
                put(*[e + 3 * a[n] + q[n] for n in range(3)], co[f"EEE{i + 1}"] * x * y)
        for t in range(8):
            for x1, x2 in np.ndindex(3, 3):
                g = sf.GM[t][x1, x2]
                if not g:
                    continue
                for y in range(3):
                    put(p + t, f + 3 * y + x1, e + 3 * y + x2, co[f"PEF{i + 1}"] * g)
                for r in np.ndindex(3, 3):
                    u, v = list(r), list(r)
                    u.insert(i, x1)
                    v.insert(i, x2)
                    put(p + t, cc + 9 * u[0] + 3 * u[1] + u[2], b + 9 * v[0] + 3 * v[1] + v[2], co[f"BCP{i + 1}"] * g)
    return dict(w), co


class Super:
    """W3 on all scalars; every entry (i, j, k) has distinct indices."""

    def __init__(self, md, seed=1):
        self.md = md
        w, self.co = cubic(md, seed)
        self.i = np.array(list(w))
        self.v = np.array(list(w.values()), complex)
        assert (self.i[:, 0] < self.i[:, 1]).all() and (self.i[:, 1] < self.i[:, 2]).all()

    def grad(self, x):
        i, j, k = self.i.T
        g = np.zeros(self.md.dim, complex)
        np.add.at(g, i, self.v * x[j] * x[k])
        np.add.at(g, j, self.v * x[i] * x[k])
        np.add.at(g, k, self.v * x[i] * x[j])
        return g

    def mass(self, x):
        i, j, k = self.i.T
        m = np.zeros((self.md.dim,) * 2, complex)
        for a, b, c in ((i, j, k), (i, k, j), (j, k, i)):
            np.add.at(m, (a, b), self.v * x[c])
            np.add.at(m, (b, a), self.v * x[c])
        return m

    def invariance(self, rng):
        """Largest change of W3 under a random generator at a random point (relative)."""
        x = rng.normal(size=self.md.dim) + 1j * rng.normal(size=self.md.dim)
        g = self.grad(x)
        gen = self.md.gen.reshape(-1, self.md.dim, self.md.dim)
        return float(np.abs((gen @ x) @ g).max() / np.linalg.norm(x) ** 3)

    def restrict(self, basis):
        """Dense third-derivative tensor on the span of the columns of basis."""
        t = np.zeros((basis.shape[1],) * 3, complex)
        for (i, j, k), v in zip(self.i, self.v, strict=True):
            a, b, c = basis[i], basis[j], basis[k]
            if a.any() and b.any() and c.any():
                for p, q, r in ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)):
                    t += v * np.einsum("i,j,k->ijk", p, q, r)
        return t


def commutant(md, emb, ys):
    """Real coefficient rows (48) of the generators commuting with SU(3) x SU(2) x U(1)_Y."""
    els = sf.standard(emb, ys)
    rows = []
    for el in els:
        blk = np.zeros((48, 48))
        for i, m in el.items():
            for a in range(8):
                z = m @ sf.GM[a] - sf.GM[a] @ m
                blk[8 * i : 8 * i + 8, 8 * i + a] = [np.real(-2j * np.trace(g @ z)) for g in sf.GM]
        rows.append(blk)
    return sf.null(np.vstack(rows)).conj().T.real


class Problem:
    def __init__(self, md, sup, emb, ys):
        self.md, self.sup = md, sup
        self.basis, self.tags = sf.neutral(md, emb, ys)
        b = self.basis
        gen = md.gen.reshape(-1, md.dim, md.dim)
        self.com = commutant(md, emb, ys)
        g = np.tensordot(self.com, gen, 1) if len(self.com) else np.zeros((0, md.dim, md.dim))
        self.g = np.array([b.conj().T @ (x @ b) for x in g]).reshape(-1, b.shape[1], b.shape[1])
        self.w = sup.restrict(b) if sup else None

    def moment(self, z):
        return np.real((self.g @ z) @ z.conj())

    def flow(self, z, steps=3000):
        z = z / np.linalg.norm(z)
        for s in range(steps):
            tp = self.g @ z
            mu = np.real(tp @ z.conj())
            if np.linalg.norm(mu) < 1e-15 * np.linalg.norm(z) ** 2:
                break
            x = np.linalg.lstsq(2 * np.real(tp @ tp.conj().T), mu, rcond=1e-11)[0]
            x *= min(1, 1.5 / np.linalg.norm(x))
            w, u = np.linalg.eigh(np.tensordot(x, self.g, 1))
            z = u @ (np.exp(-w) * (u.conj().T @ z))
            if np.linalg.norm(z) < 1e-7:
                return None, s
        return z / np.linalg.norm(z), s

    def solve(self, z0, mask=None, scale=1.0):
        """Levenberg-Marquardt on D, F and |z| = scale (analytic Jacobian)."""
        n = len(z0)
        on = np.arange(n) if mask is None else np.flatnonzero(mask)
        w, g = self.w, self.g

        def full(r):
            z = np.zeros(n, complex)
            z[on] = r[: len(on)] + 1j * r[len(on) :]
            return z

        def res(r):
            z = full(r)
            f = 0.5 * np.einsum("ijk,j,k->i", w, z, z)
            return np.concatenate([self.moment(z), f.real, f.imag, [np.vdot(z, z).real - scale]])

        def jac(r):
            z = full(r)
            dm = 2 * (g @ z)
            df = np.einsum("ijk,k->ij", w, z)[:, on]
            return np.vstack([np.hstack([dm.real[:, on], dm.imag[:, on]]), np.hstack([df.real, -df.imag]), np.hstack([df.imag, df.real]), 2 * np.concatenate([z.real[on], z.imag[on]])[None]])

        r = least_squares(res, np.concatenate([z0.real[on], z0.imag[on]]), jac, method="trf", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
        return full(r.x), float(np.linalg.norm(r.fun))


def light(md, sup, emb, ys, phi, tol=1e-6):
    """Massless chiral fields by (colour Casimir, weak Casimir, Y): fermion masses from W3 and gauginos."""
    gen = md.gen.reshape(-1, md.dim, md.dim)
    m = np.vstack([sup.mass(phi), (gen @ phi).conj()])
    _, s, v = np.linalg.svd(m)
    s = np.concatenate([s, np.zeros(md.dim - len(s))])
    nul = v[s < tol].conj().T
    el = [md.matrix(x) for x in sf.standard(emb, ys)]
    c3 = sum(x @ x for x in el[:8])
    c2 = sum(x @ x for x in el[8:11])
    c3b = cubic_casimir(el[:8])
    mix = nul.conj().T @ (c3 + 7.3 * c2 + 0.913 * el[11] + 0.177 * c3b) @ nul
    _, u = np.linalg.eigh((mix + mix.conj().T) / 2)
    out = Counter()
    vec = nul @ u
    for k in range(vec.shape[1]):
        x = vec[:, k]
        q = tuple(round(float(np.real(np.vdot(x, o @ x))), 4) for o in (c3, c2, c3b, el[11]))
        out[q] += 1
    return out, s, vec


def cubic_casimir(t):
    """d_abc T_a T_b T_c, sign tells 3 from 3bar."""
    out = np.zeros_like(t[0])
    for a in range(8):
        for b in range(8):
            ac = sf.GM[a] @ sf.GM[b] + sf.GM[b] @ sf.GM[a]
            for c in range(8):
                d = 2 * np.real(np.trace(ac @ sf.GM[c]))
                if abs(d) > 1e-12:
                    out += d * (t[a] @ (t[b] @ t[c]))
    return out


def name(q):
    c = {0.0: "1", 1.3333: "3", 3.0: "8", 3.3333: "6", 6.0: "10", 5.3333: "15"}[q[0]]
    if c in ("3", "6") and q[2] < 0:
        c += "b"
    d = {0.0: 1, 0.75: 2, 2.0: 3, 3.75: 4}[q[1]]
    y6 = round(6 * q[3])
    assert abs(6 * q[3] - y6) < 1e-2, q
    return c, d, y6


def multiplets(cnt):
    out = Counter()
    for q, n in cnt.items():
        c, d, y6 = name(q)
        size = d * {"1": 1, "3": 3, "8": 8, "6": 6, "10": 10, "15": 15}[c.rstrip("b")]
        out[c, d, y6] += n
        assert True or size
    res = {}
    for (c, d, y6), n in out.items():
        size = d * {"1": 1, "3": 3, "8": 8, "6": 6, "10": 10, "15": 15}[c.rstrip("b")]
        assert n % size == 0, (c, d, y6, n)
        res[c, d, y6] = n // size
    return res


def pretty(m):
    return ", ".join(f"{n} ({c},{d})_{y}/6" for (c, d, y), n in sorted(m.items()))


def dflat():
    md = sf.Model()
    rng = np.random.default_rng(7)
    rows = []
    for emb, ys, par in sf.solutions():
        pr = Problem(md, None, emb, ys)
        lv = se.levels(emb, ys)
        row = {"embedding": "".join(emb), "Y": [[str(v) for v in y] for y in ys], "from a one-parameter family": par, "levels": [str(x) for x in lv], "neutral scalars": dict(Counter(pr.tags)), "commutant dimension": len(pr.com)}
        got = []
        for _ in range(4):
            if not pr.tags:
                break
            z = rng.normal(size=len(pr.tags)) + 1j * rng.normal(size=len(pr.tags))
            z, _ = pr.flow(z)
            if z is None:
                continue
            phi = pr.basis @ z
            gen = md.gen.reshape(-1, md.dim, md.dim)
            d = float(np.linalg.norm(np.real((gen @ phi) @ phi.conj())))
            ub, s = sf.unbroken(md, phi, 1e-3)
            got.append((sf.structure(ub), d, sorted(round(float(x), 9) for x in s if x < 0.05)[-1]))
        row["(unbroken dim, centre), |D|, largest small singular value"] = got
        rows.append(row)
        print(row["embedding"], row["levels"], "/".join(",".join(y) for y in row["Y"]), "neutral", len(pr.tags), "commutant", len(pr.com), got, flush=True)
    (DATA / "su3_7_dflat.json").write_text(json.dumps({"target": "(12, 1) is exactly SU(3) x SU(2) x U(1)_Y; the hidden SU(3)_Z is not counted", "rows": rows}, indent=0, default=str))


def flat(starts):
    md = sf.Model()
    sup = Super(md)
    rng = np.random.default_rng(11)
    print("invariance of W3:", sup.invariance(rng), "terms", len(sup.v), sup.co)
    t0, rows = time.time(), []
    for emb, ys, _ in sf.solutions():
        pr = Problem(md, sup, emb, ys)
        got = Counter()
        keep = {}
        for _ in range(starts):
            z, r = pr.solve(rng.normal(size=len(pr.tags)) + 1j * rng.normal(size=len(pr.tags)))
            if r > 1e-9:
                got["not a zero"] += 1
                continue
            phi = pr.basis @ z
            st = sf.structure(sf.unbroken(md, phi, 1e-3)[0])
            li, s, _ = light(md, sup, emb, ys, phi)
            key = (st, pretty(multiplets(li)))
            got[key] += 1
            keep.setdefault(key, [r, float(np.min(s[s > 1e-6])), {nm: round(float(np.linalg.norm(phi[a : a + int(np.prod(d))])), 3) for nm, (a, _, d) in md.blocks.items()}])
        row = {"embedding": "".join(emb), "Y": [[str(v) for v in y] for y in ys], "levels": [str(x) for x in se.levels(emb, ys)],
               "ends": [{"unbroken (dim, centre)": k if isinstance(k, str) else k[0], "massless chiral multiplets": None if isinstance(k, str) else k[1], "times": n, "example": keep.get(k)} for k, n in got.most_common()]}
        rows.append(row)
        print("==", row["embedding"], row["levels"], "/".join(",".join(y) for y in row["Y"]), f"[{time.time() - t0:.0f} s]")
        for e in row["ends"][:4]:
            print("   ", e["times"], e["unbroken (dim, centre)"], e["massless chiral multiplets"], e["example"], flush=True)
        (DATA / "su3_7_flat.json").write_text(json.dumps({"cubic coefficients": sup.co, "rows": rows}, indent=0, default=str))


if __name__ == "__main__":
    if sys.argv[1] == "dflat":
        dflat()
    else:
        flat(int(sys.argv[2]) if len(sys.argv) > 2 else 20)
