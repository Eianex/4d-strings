r"""Exact check and D-flat breaking of the diagonal hits of rank12_high.py (task rank12-order2).

Fields: left-handed fermions of the exact engine minus the gauginos, by sector and charge. Only
hits whose gauge roots all have level 1 (norm 2, vectors of I): E_a |p> = exp(i pi B(a, p)) |p + a>
if p.a = -1, B the lower triangle of the Gram matrix of I; copies and the rest of the momentum are
spectators. Standard Model: E_a + E_a' over the halves, 6 Y = 6 F - 4 A - 2 B - 3 W.
  1. engine = count by sector and charge; N, tachyons, Green-Schwarz;
  2. true singlets; D = 0 for every generator with the Fayet-Iliopoulos term,
     sum |v|^2 p + kappa T = 0, T = sum of p over the left-handed fermions, kappa > 0;
  3. dimension of the unbroken algebra there (12: only the Standard Model);
  4. fields left after the breaking: net and vector-like content, minus the eaten ones.
F = 0 is not looked at.
Run: python FILE HITS.jsonl OUT.jsonl SHIFTS FRAMES
"""

import gc
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import quotient_three_rank12 as q3
import rank12_high as rh
import rank12_order2 as r2

from strings4d.front_b25 import green_schwarz

EPS = 1e-6
NAMES = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 1, -3): "L",
         (0, 0, 0, 6): "e"}


class Model:
    def __init__(self, lat, h6):
        self.lat, self.h6 = lat, h6
        orb = lat.orbifold(h6)
        spec = q3.fa.spectrum(orb)
        eng, cnt = lat.engine(orb, spec), lat.count(h6)
        diff = []
        for k in range(4):
            a, b = q3.net(eng[k]), q3.net(cnt[k])
            diff.append(float(sum(abs(a[q] - b[q]) for q in {*a, *b} if any(q))))
        self.rt, n = q3.roots_at(lat, h6)
        self.level1 = bool((n == 2).all())
        gb = q3.fa.gauge_bosons(spec)
        self.info = {"engine minus count, by sector": diff, "gauge roots": len(self.rt),
                     "level 1 only": self.level1, "N": str(q3.fa.supersymmetries(orb, spec)),
                     "tachyons": q3.fa.tachyons(orb), "neutral vectors": sum(
                         m for (c, _), m in gb[0].items() if not any(c)),
                     "twisted vectors": sum(sum(v.values()) for k, v in gb.items() if k),
                     "Green-Schwarz": [str(x) for x in green_schwarz(orb, spec)]}
        self.info["sectors with left-handed fermions"] = [k for k, st in spec.items() if any(
            r[0] == -q3.nc.HALF for (_, r, _) in st)]
        rows = np.round(72 * self.rt @ lat.gi).astype(int)
        eng[0].subtract(Counter(tuple(r) for r in rows.tolist()))
        eng[0].subtract({(0,) * len(lat.gi): len(lat.gi)})
        assert min(eng[0].values()) >= 0
        del orb, spec, cnt, gb
        gc.collect()
        from scipy.sparse import coo_matrix  # late: 40 MB
        self.chol = np.linalg.cholesky(lat.gi.astype(float))
        self.keys, self.sec, self.copy = [], [], []
        for k in range(4):
            for q, m in eng[k].items():
                for c in range(m):
                    self.keys.append(q)
                    self.sec.append(k)
                    self.copy.append(c)
        self.c = np.array(self.keys) / 72 @ lat.gin              # coordinates in I
        self.p = self.c @ self.chol                              # orthonormal
        self.r = self.rt @ self.chol
        at = {(s, q, c): i for i, (s, q, c) in enumerate(zip(self.sec, self.keys, self.copy,
                                                            strict=True))}
        low, self.e = np.tril(np.round(lat.gi), -1), []
        for x, y, kr in zip(self.rt, self.r, rows, strict=True):
            to = np.flatnonzero(np.abs(self.p @ y + 1) < 1e-4)
            ph = np.exp(1j * np.pi * (self.c @ low.T @ np.round(x)))
            j = [at[self.sec[i], tuple((np.array(self.keys[i]) + kr).tolist()), self.copy[i]]
                 for i in to]
            self.e.append(coo_matrix((ph[to], (j, to)), shape=(len(self.p),) * 2).tocsr())
        self.trace = self.p.sum(0)

    def defect(self, count=80):
        rng, worst, r = np.random.default_rng(1), 0., self.r
        for i, j in rng.integers(0, len(r), (count, 2)):
            m = self.e[i] @ self.e[j] - self.e[j] @ self.e[i]
            k = np.flatnonzero(np.abs(r - r[i] - r[j]).max(1) < 1e-5)
            if len(k):
                t = self.e[k[0]]
                z = (t.conj().multiply(m)).sum() / max(1, t.nnz)
                worst = max(worst, abs(m - z * t).max(), abs(abs(z) - 1) if t.nnz else 0)
            elif np.abs(r[i] + r[j]).max() > 1e-5 and m.nnz:
                worst = max(worst, abs(m).max())
        return float(worst)

    def standard(self, hit):
        t, f = hit["roots"], np.array(hit["F"]) @ self.chol
        a, b, w = (self.r[[t[i] for i in s]].sum(0) for s in ((0, 2), (1, 3), (4, 5)))
        y = 6 * f - 4 * a - 2 * b - 3 * w
        assert np.abs(self.r[t] @ y).max() < 1e-4
        self.sm = np.array([a, b, w, y])
        z = np.flatnonzero(np.abs(self.p @ self.sm.T).max(1) < 1e-4)
        ups = [self.e[t[i]] + self.e[t[j]] for i, j in ((0, 2), (1, 3), (4, 5))]
        ups += [u.conj().T.tocsr() for u in ups]
        m = sum((u[:, z].conj().T @ u[:, z]).toarray() for u in ups)
        s, v = np.linalg.eigh(m)
        out = np.zeros((len(self.p), int((s < 1e-9).sum())), complex)
        out[z] = v[:, s < 1e-9]
        return out, len(z)

    def top(self):
        """Weights with p_Q + p_u + p_H = 0 (every Cartan charge) and the H-momentum rule for Q,
        u^c, H_u. Bosons have r = (1,1,4)/6 in T1, (1,1,1)/3 in T2, (1,1,0)/2 in T3 and one unit
        in one plane in U: planes 1, 2 if 3 p.h = 1/2, plane 3 if 3 p.h = 0. The sum has to be
        (1,1,1): T1 T2 T3, T2 T2 T2, U3 T3 T3, or U U U with one field in each plane."""
        x = self.p @ self.sm.T
        ph = np.round(6 * (self.c @ self.lat.gi @ np.array(self.h6) / 6)).astype(int) % 2
        plane = np.where(ph == 1, 1, 3)
        name = [f"U{plane[i]}" if s == 0 else f"T{s}" for i, s in enumerate(self.sec)]
        good = {("T1", "T2", "T3"), ("T2",) * 3, ("T3", "T3", "U3"), ("U1", "U1", "U3")}

        def pick(a, b, w, y):
            i = np.flatnonzero((np.abs(x - [a, b, w, y]) < 1e-2).all(1))
            return {(name[j], self.keys[j]) for j in i}
        h = {}
        for s, k in pick(0, 0, -1, 3):
            h.setdefault(k, set()).add(s)
        out = Counter()
        for s1, a in pick(-1, 0, 1, 1):
            for s2, b in pick(1, 0, 0, -4):
                for s3 in h.get(tuple(-i - j for i, j in zip(a, b, strict=True)), ()):
                    if tuple(sorted((s1, s2, s3))) in good:
                        out[" ".join((s1, s2, s3))] += 1
        return dict(out)

    def unbroken(self, v):
        m = [self.p[:, i] * v for i in range(self.p.shape[1])] + [e @ v for e in self.e]
        s = np.linalg.svd(np.array(m).T, compute_uv=False, full_matrices=False)
        s = np.concatenate([s, np.zeros(max(0, len(m) - len(s)))])
        k = int((s < 1e-5 * s[0]).sum())
        return k, float(s[-k - 1] / s[0]) if k < len(s) else 0.

    def flat(self, b, tries=8):
        from scipy.optimize import minimize
        rng, best = np.random.default_rng(0), (9., None)
        size = np.linalg.norm(self.trace)
        t = -self.trace / size if size > EPS else self.trace * 0
        gen = np.random.default_rng(1).normal(size=self.p.shape[1])
        n, up = b.shape[1], [e for e, r in zip(self.e, self.r, strict=True) if r @ gen > 0]

        def f(c):
            v = b @ (c[:n] + 1j * c[n:])
            d = self.p.T @ np.abs(v)**2 - t
            val, g = d @ d, 4 * (self.p @ d) * v
            for e in up:
                ev = e @ v
                z = np.vdot(v, ev)
                val += 2 * abs(z)**2
                g = g + 4 * (np.conj(z) * ev + z * (e.conj().T @ v))
            if size < EPS:
                k = np.vdot(v, v).real - 1
                val, g = val + k**2, g + 4 * k * v
            g = b.conj().T @ g
            return val, np.concatenate([g.real, g.imag])
        for _ in range(tries):
            r = minimize(f, rng.normal(size=2 * n) * .1, jac=True, method="L-BFGS-B", options={
                "maxiter": 6000, "maxfun": 9000, "ftol": 1e-30, "gtol": 1e-13})
            if r.fun < best[0]:
                best = float(r.fun), b @ (r.x[:n] + 1j * r.x[n:])
            if best[0] < 1e-18:
                break
        return best

    def content(self, weights):
        """{multiplet: number} of Standard Model weights (one row per left-handed state)."""
        x = np.round(weights @ self.sm.T, 3) + 0.
        w = Counter(map(tuple, x.tolist()))
        out, low = {}, {(0, 0): [], (1, 0): [(-1, 1), (0, -1)], (0, 1): [(1, -1), (-1, 0)]}
        low[1, 1] = [(2, -1), (-1, 2), (0, 0), (0, 0), (-2, 1), (1, -2), (-1, -1)]
        low[2, 0] = [(0, 1), (-2, 2), (1, -1), (-1, 0), (0, -2)]
        low[0, 2] = [(1, 0), (2, -2), (-1, 1), (0, -1), (-2, 0)]
        for y in {k[3] for k in w}:
            for c in ((1, 1), (2, 0), (0, 2), (1, 0), (0, 1), (0, 0)):
                for t in (3, 2, 1, 0):
                    k = w.get((*c, t, y), 0)
                    if k:
                        out[(*c, t, round(y, 3))] = k
                        for cc in [c, *low[c]]:
                            for tt in range(t, -t - 1, -2):
                                w[(*map(float, cc), float(tt), y)] -= k
        assert not any(w.values()), w
        return out


def table(d):
    """Net families, vector-like pairs by name, and the rest."""
    out, rest = {}, {}
    for k, n in d.items():
        b = (k[1], k[0], k[2], -k[3] + 0.)
        if k == (0, 0, 0, 0.):
            out["singlets"] = n
        elif k in NAMES:
            m = d.get(b, 0)
            out[NAMES[k]] = [n, m]
        elif k == b:
            rest[str(k)] = n
        elif b not in NAMES:
            rest[str(k)] = n
    return {**out, "other": rest}


def study(m, hit):
    out = dict(m.info)
    if not m.level1:
        return out
    b, zero = m.standard(hit)
    before = m.content(m.p)
    out |= {"algebra defect": round(m.defect(), 9), "zero weights": zero, "singlets": b.shape[1],
            "anomalous U(1)": round(float(np.linalg.norm(m.trace)), 4), "content": table(before)}
    # orientation of the reading: three net Q or three net conjugates
    if before.get((0, 1, 1, 1.), 0) < before.get((1, 0, 1, -1.), 0):
        m.sm = -m.sm
    out["cubic Q u H by charges and H-momentum"] = m.top()
    if not b.shape[1]:
        return out
    rng = np.random.default_rng(5)
    out["unbroken, all singlets"] = m.unbroken(b @ (rng.normal(size=(b.shape[1], 2)) @ [1, 1j]))
    if out["unbroken, all singlets"][0] > 12:
        return out
    val, v = m.flat(b)
    out["least sum D^2"] = val
    if val < 1e-12:
        out["unbroken at D = 0"] = m.unbroken(v)
        if out["unbroken at D = 0"][0] == 12:
            # broken generators eat one chiral multiplet each: adjoint minus the 12
            adj = m.content(np.vstack([m.r, np.zeros((m.p.shape[1], m.p.shape[1]))]))
            sm = {(1, 1, 0, 0.): 1, (0, 0, 2, 0.): 1, (0, 0, 0, 0.): 1}
            eat = {k: n - sm.get(k, 0) for k, n in adj.items()}
            after = {k: before.get(k, 0) - eat.get(k, 0) for k in {*before, *eat}}
            assert min(after.values()) >= 0, after
            out["after the breaking"] = table({k: n for k, n in after.items() if n})
    return out


def main(src, path, shifts, frames):
    """Per lattice: the first `shifts` h with a hit and `frames` of their hits, evenly spaced."""
    done = {json.dumps([r["lattice"], r["hit"]]) for r in map(json.loads, Path(
        path).read_text().splitlines())} if Path(path).exists() else set()
    for row in map(json.loads, Path(src).read_text().splitlines()):
        by = {}
        for j, hit in enumerate(row["hits"]):
            by.setdefault(tuple(hit["6 h"]), []).append(j)
        kind, lat = tuple(row["id"][:4]), None
        for h6, js in list(by.items())[:int(shifts)]:
            js = [js[len(js) * i // int(frames)] for i in range(int(frames))]
            js = [j for j in dict.fromkeys(js) if json.dumps([row["id"], j]) not in done]
            if not js:
                continue
            lat = lat or rh.High(q3.Lattice(kind[0], q3.TYPES[kind]), row["c"], False)
            m = Model(lat, h6)
            for j in js:
                t0, hit = time.time(), row["hits"][j]
                out = {"lattice": row["id"], "c": row["c"], "hit": j, **hit, **study(m, hit),
                       "seconds": round(time.time() - t0)}
                with Path(path).open("a", encoding="utf8", newline="\n") as fh:
                    fh.write(json.dumps(out) + "\n")
                print(row["id"], j, out["engine minus count, by sector"], out["gauge roots"],
                      out.get("unbroken at D = 0"), out.get("least sum D^2"),
                      out.get("after the breaking"), flush=True)


if __name__ == "__main__":
    r2.q3.fa.LatVec.S = r2.light_s
    main(*sys.argv[1:])
