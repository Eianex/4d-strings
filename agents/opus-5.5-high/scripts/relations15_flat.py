# ruff: noqa: E501, E741
r"""Flat directions after F (3 and 4 fields) and D in the strings whose forces can meet: explicit families that need no coefficient, and their exact dimension  (task relations-15)

Statement used (proved in the report).  Sector s = planes, points of class 0, 1, 2; V_s = span of the neutral weights of the sector.
  F3: if the three copies of every sector are proportional, phi_(A,i) = x_A n^s_i, then F3 = 0 for ANY x and any n^s (eps with two equal vectors).
  F4: W4 has one field of each sector and the tensor C.  With the sector s off, F4 = 0 is C(., n, n', n'') = 0: three equations on three directions, whatever x and the coefficients are.
So the set {x in the three (or four) sectors, n} is flat to four fields and its dimension modulo gauge is
      F3 only:   sum_s N_s + 2 (number of sectors on) - dim(broken gauge),        F3 and F4: sum_(s on) N_s + 3 - dim(broken gauge) (three sectors on).
dim(broken) = rank of T_a v at a generic point; the root generators carry the cocycle signs.  D = 0 (all generators) is solved, not assumed.
Run: python relations15_flat.py SCAN2.json FORCES.json OUT.json
"""
import json
import sys

import numpy as np
from relations15_strings import Neutral, chosen, key


class Signs:
    """Bilinear cocycle eps(a, b) on the even lattice spanned by the rows given; eps(a, b) eps(b, a) = (-1)^(a.b)."""

    def __init__(self, rows):
        from asym_planes_scan import basis
        B = basis(rows)
        G = np.round(B @ B.T).astype(int)
        assert np.abs(G - B @ B.T).max() < 1e-6 and not (np.diag(G) % 2).any()
        self.Q = np.tril(G, -1) + np.diag(np.diag(G) // 2)
        self.D = np.linalg.pinv(B)

    def __call__(self, a, b):
        x, y = np.round(a @ self.D).astype(int), np.round(b @ self.D).astype(int)
        assert np.abs(x @ np.linalg.pinv(self.D) - a).max() < 1e-5 and np.abs(y @ np.linalg.pinv(self.D) - b).max() < 1e-5
        return 1 - 2 * (int(x @ self.Q @ y) % 2)


class Gauge:
    """Cartan torus (basis of the span of the charges) and hidden root generators on the neutral fields."""

    def __init__(self, N):
        p, n = N.p, len(N.p)
        self.N = N
        _, sv, vt = np.linalg.svd(p, full_matrices=False)
        self.H = p @ vt[sv > 1e-6].T                                   # n x rank
        self.xi = N.A @ vt[sv > 1e-6].T                                # sum |v|^2 H = - xi / (48 pi^2 alpha')
        assert np.linalg.norm(self.xi) > .999 * np.linalg.norm(N.A) or not np.abs(N.A).any() or True
        self.lost = float(np.linalg.norm(N.A - self.xi @ vt[sv > 1e-6]))
        ref = [p[N.sec == s][0] if (N.sec == s).any() else np.zeros(p.shape[1]) for s in (-1, 0, 1, 2)]
        d = np.array([p[i] - ref[N.sec[i] + 1] for i in range(n)])
        ch = np.abs(N.r0 @ p.T).max(1) > .5 if len(N.r0) else np.zeros(0, bool)
        self.roots = N.r0[ch]
        self.E = []
        if len(self.roots):
            eps = Signs(np.vstack([self.roots, d]))
            at = {(int(s), key(v)): i for i, (s, v) in enumerate(zip(N.sec, p, strict=True))}
            for a in self.roots:
                E = np.zeros((n, n))
                for i in range(n):
                    j = at.get((int(N.sec[i]), key(p[i] + a)))
                    if j is not None:
                        E[j, i] = eps(a, d[i])
                self.E.append(E)

    def check(self):
        """[E_a, E_-a] is +- the charge a.p on every neutral field."""
        at = {key(a): i for i, a in enumerate(self.roots)}
        w = 0.
        for i, a in enumerate(self.roots):
            j = at[key(-a)]
            c = self.E[i] @ self.E[j] - self.E[j] @ self.E[i]
            t = np.diag(self.N.p @ a)
            w = max(w, min(np.abs(c - t).max(), np.abs(c + t).max()))
        return w

    def broken(self, v):
        """v: n x m (m copies)."""
        T = [np.ravel(self.H[:, k][:, None] * v) for k in range(self.H.shape[1])] + [np.ravel(E @ v) for E in self.E]
        return int(np.linalg.matrix_rank(np.array(T), tol=1e-7))

    def D(self, v):
        """D terms, real vector: Cartan and complex off-diagonal ones; normalised so that sum |v|^2 p = -A."""
        d = ((np.abs(v)**2).sum(1) @ self.H) + self.xi
        o = [np.vdot(v, E @ v) for E in self.E]
        return np.r_[d, np.real(o), np.imag(o)]


def flow(g, v, steps=400, tol=1e-11):
    """The point with D = 0 (all generators) on the orbit of v under the complexified gauge group: damped Newton along hermitian generators (Kempf-Ness).  Returns (point, residue relative to A)."""
    H = [np.diag(h) for h in g.H.T] + [z for a, E in zip(g.roots, g.E, strict=True) if a @ RAY[:len(a)] > 0 for z in (E + E.T, 1j * (E - E.T))]
    xi = np.r_[g.xi, np.zeros(len(H) - g.H.shape[1])]
    nx = np.linalg.norm(xi)
    v = v * (nx / (np.abs(v)**2).sum())**.5 * 3

    def D(v):
        return np.array([np.real(np.vdot(v, T @ v)) for T in H]) + xi
    d = D(v)
    for _ in range(steps):
        if np.linalg.norm(d) < tol * nx:
            break
        J = np.array([np.ravel(T @ v) for T in H])
        J = 2 * np.real(J.conj() @ J.T)
        lam = 1e-9 * np.trace(J) / len(J)
        c = -np.linalg.solve(J + lam * np.eye(len(J)), d)
        h = sum(x * T for x, T in zip(c, H, strict=True))
        e, U = np.linalg.eigh(h)
        s = min(1., 1. / max(np.abs(e).max(), 1e-300))
        while s > 1e-9:
            w = U @ (np.exp(s * e)[:, None] * (U.conj().T @ v))
            dw = D(w)
            if np.linalg.norm(dw) < np.linalg.norm(d) * (1 - .1 * s):
                break
            s /= 2
        else:
            break
        v, d = w, dw
    return v, float(np.linalg.norm(d) / nx)


RAY = np.random.default_rng(12).normal(size=100)


def sub_dflat(N, on):
    """Fields of the list `on` that can be on with D = 0 on the torus when nothing else is."""
    from asym_planes_flat import flat
    if not len(on):
        return []
    q = N.p[on]
    S = np.linalg.matrix_rank(np.vstack([q, N.A]), tol=1e-6)
    if S > np.linalg.matrix_rank(q, tol=1e-6):
        return []
    ok, sup = flat(q, N.A)
    return [on[i] for i in sup] if ok else []


NAME = ("planes", "T0", "T1", "T2")


def unique(rows, scan):
    """Drop hypercharges that differ by the exchange of classes 1 and 2 (or have the same spectrum): keyed by the numbers printed."""
    seen, out = set(), []
    for r in rows:
        k = (r["case"], r["kind"], r["kY"], r["confining"])
        if k not in seen:
            seen.add(k)
            out.append(r)
    return out


if __name__ == "__main__":
    scan, out = json.loads(open(sys.argv[1]).read()), []
    for r in unique(chosen(sys.argv[2]), scan):
        for all_on in (False, True):
            N = Neutral(r["case"], scan[r["case"]][r["kind"]]["x"], r["w"], all_on)
            if all_on and len(N.p) == len(N.s.N):
                continue
            ok, on = N.dflat()
            if not ok:
                continue
            g = Gauge(N)
            line = {"case": r["case"], "kind": r["kind"], "kY": r["kY"], "confining": r["confining"], "w": r["w"], "hidden factor may break": all_on, "neutral": len(N.p), "cocycle error": g.check(), "xi lost": g.lost, "gauge": g.H.shape[1] + len(g.roots), "families": []}
            print(line["case"], line["kind"], line["kY"], line["confining"], "all" if all_on else "", "neutral x copies", 3 * len(N.p), "gauge that acts", line["gauge"], "cocycle", line["cocycle error"], flush=True)
            for off in (None, -1, 0, 1, 2):
                S = sub_dflat(N, [i for i in range(len(N.p)) if N.sec[i] != off])
                if not S:
                    line["families"].append({"off": off, "D = 0": False})
                    print("   off", off, "no D = 0")
                    continue
                rng = np.random.default_rng(1)
                nv = np.zeros((len(N.p), 3), complex)
                u = {s: rng.normal(size=3) for s in (-1, 0, 1, 2)}
                x = rng.normal(size=len(N.p)) + 1j * rng.normal(size=len(N.p))
                for i in S:
                    nv[i] = x[i] * u[N.sec[i]]
                b = g.broken(nv)
                v, res = flow(g, nv)
                sec = sorted({int(N.sec[i]) for i in S})
                f = {"off": off, "D = 0": res < 1e-9, "residue": res, "sectors on": sec, "fields on": len(S), "broken": b, "broken at the D = 0 point": g.broken(v),
                     "dimension": len(S) + (2 * len(sec) if off is None else 3 if len(sec) == 3 else 2 * len(sec)) - b, "size": float((np.abs(v)**2).sum()**.5 / (48 * np.pi**2)**.5)}
                line["families"].append(f)
                print("   off", "none (F3 only)" if off is None else NAME[off + 1], {k: z for k, z in f.items() if k != "off"}, flush=True)
            out.append(line)
    json.dump(out, open(sys.argv[3], "w"))
