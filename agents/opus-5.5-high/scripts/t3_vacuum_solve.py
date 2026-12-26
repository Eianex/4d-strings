# ruff: noqa: E501, E741, E731, B007, UP031
"""F = D = 0 on a protected set S of T3 with couplings that respect the whole hidden gauge group (task t3-vacuum).

1. Every monomial of W in the neutral fields up to a degree (exact integer rules), and the invariant polynomials: null space of all hidden root generators,
   block by block (blocks = monomials joined by a generator).  One free number per invariant, never one per component.
2. W itself vanishes on S (R character), so only the terms linear in the fields outside S matter: F_x(S).
3. One fixed choice of the free numbers (modulus 1, golden-ratio phases; no search).  Newton in the vevs of S on all D and all F.  At the solution: rank of the
   derivative of F along the D-flat directions (is it transverse?), largest vev, unbroken generators.
Run: python FILE TABLE S.json DEGREE OUT.json [SEED]
"""

import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from t2_vacuum import Model
from t2_vacuum_hessian import monomials
from t2_vacuum_point import algebra


def invariants(m, mono):
    """List of (monomial indices, orthonormal rows) spanning the polynomials killed by every hidden root generator."""
    idx = list(m.ne)
    pos = {i: a for a, i in enumerate(idx)}
    _, mat, neg = algebra(m, idx)
    num = {u: k for k, u in enumerate(mono)}
    img = []
    for g, e in [*mat.items(), *neg.items()]:
        act = {i: [(idx[j], e[pos[i], j]) for j in np.flatnonzero(e[pos[i]])] for i in idx if e[pos[i]].any()}
        d = defaultdict(lambda: defaultdict(float))
        for u, k in num.items():
            for i, c in Counter(u).items():
                for j, x in act.get(i, ()):
                    v = list(u)
                    v.remove(i)
                    d[tuple(sorted((*v, j)))][k] += c * x
        img += [dict(r) for r in d.values()]
    par = list(range(len(mono)))

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    for r in img:
        ks = list(r)
        for k in ks[1:]:
            par[find(k)] = find(ks[0])
    comp, rows = defaultdict(list), defaultdict(list)
    for k in range(len(mono)):
        comp[find(k)].append(k)
    for r in img:
        rows[find(next(iter(r)))].append(r)
    out = []
    for c, ks in comp.items():
        p = {k: a for a, k in enumerate(ks)}
        a = np.zeros((len(rows[c]), len(ks)))
        for n, r in enumerate(rows[c]):
            for k, x in r.items():
                a[n, p[k]] = x
        if len(a):
            a = np.unique(a, axis=0)
            if a.shape[0] > a.shape[1]:
                a = np.linalg.qr(a, mode="r")
            _, s, vt = np.linalg.svd(a)
            nl = vt[int((s > 1e-9).sum()) :]
        else:
            nl = np.eye(len(ks))
        if len(nl):
            out.append((ks, nl))
    return out


class System:
    def __init__(self, m, S, mono, inv, seed=0):
        """F_x(S) for every x outside S, with one number of modulus 1 per invariant."""
        self.m, self.S = m, sorted(S)
        pos, s = {i: a for a, i in enumerate(self.S)}, set(S)
        co = np.zeros(len(mono), complex)
        n = 0
        for ks, v in inv:
            for r in v:
                n += 1
                big = r / np.abs(r).max()
                co[ks] += np.exp(2j * np.pi * ((n * 0.6180339887498949 + seed * 0.41421356) % 1)) * big
        self.n_inv = n
        f = defaultdict(list)
        for u, c in zip(mono, co, strict=True):
            out = [i for i in u if i not in s]
            if abs(c) > 1e-12 and len(out) <= 1:
                assert out, "a term of W on S"
                f[out[0]].append((np.array([pos[i] for i in u if i in s]), c))
        self.f = dict(f)
        idx = list(m.ne)
        p = [idx.index(i) for i in self.S]
        _, mat, _ = algebra(m, idx)
        car = m.q[self.S] @ np.linalg.cholesky(m.gi)
        _, sv, vv = np.linalg.svd(car, full_matrices=False)
        self.gen = [np.diag(car @ v).astype(complex) for v in vv[: int((sv > 1e-8).sum())]]
        self.full = [np.diag(m.q[idx] @ np.linalg.cholesky(m.gi) @ v)[:, p] for v in vv[: int((sv > 1e-8).sum())]]
        for e in mat.values():
            if e[:, p].any() or e.T[:, p].any():
                g = e[np.ix_(p, p)]
                self.gen += [(g + g.T) / 2**0.5, (g - g.T) * 1j / 2**0.5]
                self.full += [e[:, p], e.T[:, p]]
        self.gen = np.array(self.gen)

    def F(self, z):
        val, jac = np.zeros(len(self.f), complex), np.zeros((len(self.f), len(z)), complex)
        for a, l in enumerate(self.f.values()):
            for u, c in l:
                val[a] += c * np.prod(z[u])
                for b in range(len(u)):
                    jac[a, u[b]] += c * np.prod(np.delete(z[u], b))
        return val, jac

    def residual(self, z):
        gz = self.gen @ z
        v, jf = self.F(z)
        r = np.r_[(z.conj() @ gz.T).real, v.real, v.imag]
        return r, np.r_[np.c_[2 * gz.real, 2 * gz.imag], np.c_[jf.real, -jf.imag], np.c_[jf.imag, jf.real]]

    def newton(self, z, it=300, tol=1e-14):
        n, r = len(z), None
        for k in range(it):
            r, j = self.residual(z)
            e = np.linalg.norm(r)
            if np.abs(r).max() < tol:
                break
            dx = np.linalg.lstsq(j, -r, rcond=1e-10)[0]
            dz, t = dx[:n] + 1j * dx[n:], 1.0
            t = min(1.0, 0.3 * np.abs(z).max() / max(np.abs(dz).max(), 1e-300))
            while t > 1e-5 and np.linalg.norm(self.residual(z + t * dz)[0]) > e:
                t /= 2
            z = z + t * dz
        return z, float(np.abs(r).max()), k

    def report(self, z):
        _, jf = self.F(z)
        tan = np.array([e @ z for e in self.full])  # broken directions on all neutral fields
        st = np.linalg.svd(tan, compute_uv=False)
        g = np.array([x @ z for x in self.gen])
        sg = np.linalg.svd(np.c_[g.real, g.imag], compute_uv=False)
        inside = [e for e in self.full]
        p = [list(self.m.ne).index(i) for i in self.S]
        ts = np.array([e @ z for e in inside])
        on_s = np.linalg.matrix_rank(ts[(np.abs(np.delete(ts, p, axis=1)).max(1) < 1e-12)][:, p], tol=1e-7)
        sf = np.linalg.svd(jf, compute_uv=False)
        return {"fields on": int((np.abs(z) > 1e-6).sum()), "largest vev": float(np.abs(z).max()), "smallest": float(np.abs(z).min()), "gauge generators": len(self.full), "broken": int((st > 1e-7 * st[0]).sum()),
                "broken inside S": int(on_s), "smallest D singular value": float(sg[sg > 1e-9][-1]), "rank dF": int((sf > 1e-8 * sf[0]).sum()), "smallest dF": float(sf[sf > 1e-8 * sf[0]][-1]),
                "flat directions left": len(z) - int(on_s) - int((sf > 1e-8 * sf[0]).sum())}


if __name__ == "__main__":
    mo = Model(sys.argv[1])
    S = json.loads(Path(sys.argv[2]).read_text())
    t0 = time.time()
    mono = monomials(mo, int(sys.argv[3]))
    inv = invariants(mo, mono)
    print("monomials", dict(Counter(map(len, mono))), "invariants by degree", dict(Counter(len(mono[k[0]]) for k, v in inv for _ in v)), round(time.time() - t0), "s", flush=True)
    s = System(mo, S, mono, inv, int(sys.argv[5]) if len(sys.argv) > 5 else 0)
    print("S", len(S), "sources with terms", len(s.f), {x: dict(Counter(len(u) + 1 for u, _ in l)) for x, l in s.f.items()})
    best = None
    for k in range(12):  # twelve fixed starting points on the same system
        a = np.arange(len(S))
        z = (0.5 + 0.4 * np.cos(1.7 * a * (k + 1) + k)) * np.exp(2j * np.pi * ((a * a * 0.6180339887 * (k + 1)) % 1))
        z, e, it = s.newton(z)
        r = s.report(z)
        print(k, "residual %.0e" % e, it, {a: (round(b, 4) if isinstance(b, float) else b) for a, b in r.items()}, round(time.time() - t0), "s", flush=True)
        if e < 1e-12 and (best is None or r["smallest"] > best[1]["smallest"]):
            best = z, r
            Path(sys.argv[4]).write_text(json.dumps({str(i): [repr(float(x.real)), repr(float(x.imag))] for i, x in zip(s.S, z, strict=True)}))
