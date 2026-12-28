# ruff: noqa: E501, E741
r"""F = 0 with every term of three and four fields, D = 0 with every generator, and the exact local dimension of the set of solutions, string by string  (task relations-15)

W3 = sum c_ABC eps_ijk A_i B_j C_k (one sector), W4 = K sum c_abcd C(i, j, k, l) (four sectors); the invariance under the hidden roots leaves one number for each set of terms, of size 1 (three fields) and 1 or 1/2 (four).
K = 1 with sum |v|^2 p = - A / 48 pi^2 (units of 1/sqrt(alpha'), relations-15): only K |v| matters and the dimension does not see it.
Local dimension: complex null space of the second derivatives of W minus the broken generators; it is the dimension of the solution set if the rank stays constant along it (tested by walking and solving again).
Run: python relations15_vacuum.py SCAN2.json FORCES.json OUT.json [first case number] [last]
"""
import itertools
import json
import pathlib
import sys

import numpy as np
from asym_planes2_tensors import EPS, C
from relations15_flat import RAY, Gauge, unique
from relations15_masses import PAIRS, Couplings, Fields, size
from relations15_strings import Neutral, chosen, key
from scipy.linalg import svd


class W:
    """The neutral superpotential of three and four fields."""

    def __init__(self, N, g, K=1., seed=0):
        self.N, self.K = N, K
        n = len(N.p)
        at = {(int(s), key(p)): i for i, (s, p) in enumerate(zip(N.sec, N.p, strict=True))}
        S = {s: np.flatnonzero(N.sec == s).tolist() for s in (-1, 0, 1, 2)}
        m3 = []
        for s in S:
            for a, b in itertools.combinations(S[s], 2):
                c = at.get((s, key(-N.p[a] - N.p[b])))
                if c is not None and c > b:
                    m3.append((a, b, c))
        m4 = [(a, b, c, d) for a in S[-1] for b in S[0] for c in S[1] if (d := at.get((2, key(-N.p[a] - N.p[b] - N.p[c])))) is not None]
        self.m3, self.m4 = np.array(m3, int).reshape(-1, 3), np.array(m4, int).reshape(-1, 4)
        self.E = [{i: (int(np.flatnonzero(E[:, i])[0]), float(E[np.flatnonzero(E[:, i])[0], i])) for i in range(n) if E[:, i].any()} for E in g.E]
        rng = np.random.default_rng(seed)
        self.c3, self.k3, a = self.invariant(m3, [1.] * len(m3), True, rng)
        self.c4, self.k4, b = self.invariant(m4, [size([N.p[m[0]], *N.p[list(m[1:])]]) for m in m4], False, rng)
        self.error = max(a, b)
        self.n = n

    def invariant(self, mon, want, anti, rng):
        ix = {m: k for k, m in enumerate(mon)}
        par = list(range(len(mon)))

        def find(i):
            while par[i] != i:
                i = par[i]
            return i

        def order(m):
            if not anti:
                return m, 1
            s = 1
            for i, j in itertools.combinations(range(3), 2):
                s *= -1 if m[i] > m[j] else 1
            return tuple(sorted(m)), s
        eqs = {}
        for m, k in ix.items():
            for r, E in enumerate(self.E):
                for src, (dst, e) in E.items():
                    if dst in m:
                        q = tuple(src if z == dst else z for z in m)
                        if anti and len(set(q)) < 3:
                            continue
                        q, s = order(q)
                        eqs.setdefault((r, q), []).append((k, e * s))
        for v in eqs.values():
            for k, _ in v[1:]:
                par[find(k)] = find(v[0][0])
        comp, rows = {}, {}
        for k in range(len(mon)):
            comp.setdefault(find(k), []).append(k)
        for v in eqs.values():
            rows.setdefault(find(v[0][0]), []).append(v)
        c, err = np.zeros(len(mon)), 0.
        for h, K in comp.items():
            pos = {k: z for z, k in enumerate(K)}
            M = np.zeros((max(1, len(rows.get(h, []))), len(K)))
            for z, v in enumerate(rows.get(h, [])):
                for k, e in v:
                    M[z, pos[k]] += e
            sv, vt = np.linalg.svd(M)[1:]
            null = vt[(sv > 1e-9).sum():]
            assert len(null) == 1, "one invariant for each set"
            w = np.array([want[k] for k in K])
            z = null[0] / np.abs(null[0]).max() * w.max()
            err = max(err, float(np.abs(np.abs(z) - w).max()))
            c[K] = z * rng.choice([-1, 1])
        return c, len(comp), err

    def F(self, v):
        """dW / dv, n x 3."""
        out = np.zeros((self.n, 3), complex)
        if len(self.m3):
            f = [v[self.m3[:, i]] for i in range(3)]
            for i in range(3):
                np.add.at(out, self.m3[:, i], self.c3[:, None] * np.cross(f[(i + 1) % 3], f[(i + 2) % 3]))
        if len(self.m4):
            f = [v[self.m4[:, i]] for i in range(4)]
            for i in range(4):
                T = np.moveaxis(C, i, 0)
                o = [f[j] for j in range(4) if j != i]
                np.add.at(out, self.m4[:, i], self.K * self.c4[:, None] * np.einsum("oabc,ma,mb,mc->mo", T, *o))
        return out

    def H(self, v):
        """Second derivatives, 3n x 3n."""
        out = np.zeros((self.n, 3, self.n, 3), complex)
        for a, b, d in itertools.permutations(range(3)):
            if len(self.m3) and a < b:
                s = np.einsum("ijk,mk->mij", np.moveaxis(EPS, (a, b, d), (0, 1, 2)), v[self.m3[:, d]]) * self.c3[:, None, None]
                for m, z in zip(self.m3, s, strict=True):
                    out[m[a], :, m[b]] += z
                    out[m[b], :, m[a]] += z.T
        if len(self.m4):
            for a, b in itertools.combinations(range(4), 2):
                d, e = [i for i in range(4) if i not in (a, b)]
                s = self.K * np.einsum("ijkl,mk,ml->mij", np.moveaxis(C, (a, b, d, e), (0, 1, 2, 3)), v[self.m4[:, d]], v[self.m4[:, e]]) * self.c4[:, None, None]
                for m, z in zip(self.m4, s, strict=True):
                    out[m[a], :, m[b]] += z
                    out[m[b], :, m[a]] += z.T
        return out.reshape(3 * self.n, 3 * self.n)


UNIT = 1 / (48 * np.pi**2)**.5
TRIES = 20


class System:
    """F and D together as real equations of 6 n real unknowns."""

    def __init__(self, w, g):
        self.w, self.g, self.n = w, g, w.n
        self.T = [np.diag(h) for h in g.H.T] + [z for a, E in zip(g.roots, g.E, strict=True) if a @ RAY[:len(a)] > 0 for z in (E + E.T, 1j * (E - E.T))]
        self.xi = np.r_[g.xi, np.zeros(len(self.T) - g.H.shape[1])] * UNIT**2

    def __call__(self, v):
        f = self.w.F(v).ravel()
        return np.r_[f.real, f.imag, [np.real(np.vdot(v, t @ v)) for t in self.T] + self.xi]

    def slope(self, v):
        H = self.w.H(v)
        t = 2 * np.array([np.ravel(t @ v) for t in self.T])
        return np.vstack([np.hstack([H.real, -H.imag]), np.hstack([H.imag, H.real]), np.hstack([t.real, t.imag])])

    def add(self, v, d):
        m = 3 * self.n
        return v + (d[:m] + 1j * d[m:]).reshape(v.shape)


def solve(S, v, steps=300, tol=1e-13, on=None):
    """Levenberg-Marquardt, then least-norm Newton steps, moving only the fields `on`.  Returns (point, largest residue)."""
    mask = np.ones(6 * S.n)
    if on is not None:
        mask[:] = 0
        for i in on:
            mask[3 * i:3 * i + 3] = mask[3 * (S.n + i):3 * (S.n + i) + 3] = 1
    f, lam = S(v), 1e-2
    for _ in range(steps):
        J = S.slope(v) * mask
        A, b = J.T @ J, J.T @ f
        while lam < 1e8:
            u = S.add(v, -np.linalg.solve(A + lam * np.eye(len(A)), b))
            q = S(u)
            if q @ q < f @ f:
                v, f, lam = u, q, max(lam / 5, 1e-10)
                break
            lam *= 4
        if np.abs(f).max() < 1e-6 or lam >= 1e8:
            break
    for _ in range(6):
        if np.abs(f).max() > 1e-4 or np.abs(f).max() < tol:
            break
        try:
            u = S.add(v, -np.linalg.lstsq(S.slope(v) * mask, f, rcond=1e-9)[0])
        except np.linalg.LinAlgError:
            break
        q = S(u)
        if np.abs(q).max() > np.abs(f).max():
            break
        v, f = u, q
    return v, float(np.abs(f).max())


def settle(S, v, on, res, cuts=(3e-3, 1e-2, 3e-2, .1)):
    """When the steps slow down because some fields go to zero: put those fields to zero and solve with the others (all F equations kept)."""
    best = (v, res, on)
    for c in cuts:
        m = np.abs(v).max(1)
        keep = [i for i in on if m[i] > c * m.max()]
        u = np.where(np.isin(np.arange(S.n), keep)[:, None], v, 0)
        u, r = solve(S, u, 200, on=keep)
        if r < best[1]:
            best = (u, r, keep)
        if r < 1e-11:
            break
    return best


def start(N, on, seed):
    """Fixed seeds: the three copies of every field independent, size of the Fayet-Iliopoulos scale."""
    rng = np.random.default_rng(seed)
    v = np.zeros((len(N.p), 3), complex)
    v[on] = (rng.normal(size=(len(on), 3)) + 1j * rng.normal(size=(len(on), 3))) * (.6 / len(on))**.5
    return v


def spectrum(w, g, v):
    """(null directions of F, broken generators, two singular values around the gap)."""
    s = np.linalg.svd(w.H(v), compute_uv=False)
    if s[0] < 1e-12:
        return len(s), g.broken(v), 0., 0.
    n = int((s < 1e-7 * s[0]).sum())
    return n, g.broken(v), float(s[-n - 1] / s[0]) if n < len(s) else 0., float(s[-n] / s[0]) if n else 0.


def inside(S, w, g, v, steps=3, size=.05, seed=1):
    """The same walk inside the set where only the fields already on may move (all F equations kept).  Equal ranks: that part of the solutions is smooth, and null - broken is a LOWER bound of the local dimension."""
    on = np.flatnonzero(np.abs(v).max(1) > 1e-8)
    c = np.ravel([[3 * i, 3 * i + 1, 3 * i + 2] for i in on])
    rng, out = np.random.default_rng(seed), []

    def null(v):
        _, s, Vh = svd(w.H(v)[:, c], lapack_driver="gesvd")
        k = int((s > max(1e-7 * s[0], 1e-12)).sum())
        return Vh[k:].conj()
    B = null(v)
    out.append([len(B), g.broken(v)])
    for _ in range(steps):
        d = np.zeros(3 * S.n, complex)
        d[c] = (rng.normal(size=len(B)) + 1j * rng.normal(size=len(B))) @ B
        u, res = solve(S, v + size * d.reshape(v.shape) / np.linalg.norm(d), 60, on=on)
        if res > 1e-11:
            out.append(None)
            continue
        v, B = u, null(u)
        out.append([len(B), g.broken(v)])
    return out


def walk(S, w, g, v, on, steps=3, size=.05, seed=0):
    """Random steps along the null directions of F, solved again with every field free: the null spaces found.  If they stay equal the set of solutions is smooth there and its dimension is null - broken."""
    rng, out = np.random.default_rng(seed), []
    for _ in range(steps):
        _, s, Vh = np.linalg.svd(w.H(v))
        B = Vh[s <= max(1e-7 * s[0], 1e-12)].conj()
        d = ((rng.normal(size=len(B)) + 1j * rng.normal(size=len(B))) @ B).reshape(v.shape)
        u, res = solve(S, v + size * d / np.linalg.norm(d), 60)
        if res > 1e-11:
            out.append(None)
            continue
        out.append([*spectrum(w, g, u)[:2], float(np.linalg.norm(u - v))])
        v = u
    return out


if __name__ == "__main__":
    scan, out = json.loads(open(sys.argv[1]).read()), []
    rows = unique(chosen(sys.argv[2]), scan)
    lo, hi = (int(a) for a in sys.argv[4:6]) if len(sys.argv) > 4 else (0, len(rows))
    for r in rows[lo:hi]:
        N = Neutral(r["case"], scan[r["case"]][r["kind"]]["x"], r["w"], r["case"].endswith("c") and r["kind"] == 36)
        ok, on = N.dflat()
        if not ok:
            continue
        g = Gauge(N)
        w = W(N, g)
        fl = Fields(N, g)
        K = {a: Couplings(fl, a, b) for a, b in PAIRS if a in N.s.st and b in N.s.st}
        print(r["case"], r["kind"], r["kY"], r["confining"], "terms of W", len(w.m3), len(w.m4), "invariants", w.k3, w.k4, "error", round(w.error, 9), flush=True)
        line = {"case": r["case"], "kind": r["kind"], "kY": r["kY"], "w": r["w"], "confining": r["confining"], "terms": [len(w.m3), len(w.m4)], "invariants": [w.k3, w.k4], "points": []}
        S = System(w, g)
        best = None
        for seed in range(TRIES):
            v, res = solve(S, start(N, on, seed), on=on)
            keep = on
            if res > 1e-11:
                v, res, keep = settle(S, v, on, res)
            if res > 1e-11:
                line["points"].append({"seed": seed, "residue": res})
                continue
            nul, b, up, dn = spectrum(w, g, v)
            m = {a: 3 * len(k.Y) - int(np.linalg.matrix_rank(k.matrix(v), tol=1e-7)) for a, k in K.items()}
            p = {"seed": seed, "residue": res, "null": nul, "broken": b, "dimension": nul - b, "gap": [up, dn], "fields on": int((np.abs(v).max(1) > 1e-8).sum()), "of": len(N.p), "light pairs with 1 or 2 vevs": m, "size": float((np.abs(v)**2).sum()**.5)}
            p["walk (null, broken, length)"] = walk(S, w, g, v, on)
            p["inside (null, broken)"] = inside(S, w, g, v)
            line["points"].append(p)
            print("   ", {k: (round(z, 13) if isinstance(z, float) else z) for k, z in p.items()}, flush=True)
            k = (sum(m[a] for a in m if a != "e"), -b)
            if best is None or k < best[0]:
                best = (k, seed)
                np.save(f"{pathlib.Path(sys.argv[3]).parent}/v_{r['case'].replace(' ', '_').replace('^', '')}_{r['kind']}_{r['confining']}.npy", v)
        line["best seed"] = best and best[1]
        print("    converged", sum("null" in p for p in line["points"]), "of", TRIES, flush=True)
        out.append(line)
    json.dump(out, open(sys.argv[3], "w"))
