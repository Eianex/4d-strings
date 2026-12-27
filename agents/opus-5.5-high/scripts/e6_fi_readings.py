"""All the Standard Models inside one valley, and which of them the condensate leaves alone.

`condense`: minimum over all the brane scalars of V = D-terms (Cartan and roots) + Fayet-Iliopoulos
term + one-loop soft masses, in units g^2 (M_s^2/48 pi^2)^2, w = |phi|^2. For the roots (norm 1,
triplets and doublets only) V contains 1/2 |sum phi_j^* phi_i|^2 per positive root.
`readings`: every (F, colour, weak) with colour an SU(3) factor of the gauge group at the valley
and weak one of its roots orthogonal to it, F in I, F^2 = 4, F.h and F.delta integer, three net
families; modulo Weyl reflections and conjugation only by the printed summary.
For each one: which fields that condense carry colour, isospin or hypercharge, and the lowest mass^2
of the charged scalars in the condensate.
    python e6_fi_readings.py DIR TAG [m]        TAG = folder made by e6_fi_search.py
"""

import json
import pickle
import sys
from collections import Counter
from pathlib import Path

import e6_fi_search as fs
import e6_parent_first as pf
import numpy as np
import sympy as sp
from scipy.optimize import minimize

EPS = 1e-6


def load(folder, tag):
    sub = Path(folder) / tag
    c = pickle.loads((sub / "child.pkl").read_bytes())[0]
    r = json.loads((sub / "result.json").read_text())
    w = sp.Matrix([[sp.Rational(x) for x in z] for z in r["plane"]]) * c.nb
    f = sub / "soft.pkl"
    if not f.exists():
        x = fs.soft(c, w, sub)
        f.write_bytes(pickle.dumps((x.s, x.trace, x.terms, x.src)))
    x = fs.vm.Soft.__new__(fs.vm.Soft)
    x.s, x.trace, x.terms, x.src = pickle.loads(f.read_bytes())
    return c, c.model(w), x


def gauge_roots(c, m):
    q = [np.array(q) / 6 for (q, r), _ in m.states(0, 0).items() if abs(r[0]) == 6 and any(q)]
    return np.unique(np.round([s * x for x in q for s in (1, -1)], 6), axis=0)


def factors(roots, gi):
    g, left, out = np.abs(roots @ gi @ roots.T) > EPS, set(range(len(roots))), []
    while left:
        a = [left.pop()]
        for x in a:
            for y in [y for y in left if g[x, y]]:
                a.append(y)
                left.discard(y)
        out.append(roots[a])
    return out


class Condensate:
    def __init__(self, x, roots, m):
        self.s, mass = x.s, x.masses(m)
        self.id = list(mass)
        s, gi = self.s, x.s.gi
        self.soft = np.array([sum(mass[i][:2]) for i in self.id])
        self.q = np.array([s.S[i]["q"] for i in self.id])
        self.gi, self.t = gi, s.trace
        self.end = np.array([s.S[i]["k"] for i in self.id])
        pos = [r for r in roots if tuple(r) > tuple(-r)]
        at = {(*k, *np.round(6 * q).astype(int)): n for n, (k, q) in enumerate(
            zip(self.end.tolist(), self.q, strict=True))}
        self.pairs = []
        for r in pos:
            p = []
            for n, (k, q) in enumerate(zip(self.end.tolist(), self.q, strict=True)):
                j = at.get((*k, *np.round(6 * (q + r)).astype(int)))
                if j is not None:
                    p.append((n, j, self.sign(q, r, roots)))
            if p:
                self.pairs.append(np.array(p))

    def sign(self, q, r, roots):
        """-1 for an antitriplet: its generators are minus the transposed ones."""
        a2 = next(f for f in factors(roots, self.gi) if any(np.allclose(r, x) for x in f))
        if len(a2) == 2:
            return 1
        return 1 if self.quality(q, a2) else -1

    def quality(self, q, a2):
        """Triplet or antitriplet of the A2 factor: sign of the cubic invariant of the weight."""
        simple = a2[0], next(x for x in a2 if abs(a2[0] @ self.gi @ x + .5) < EPS)
        la, lb = (2 * q @ self.gi @ x for x in simple)
        return round(la + 2 * lb) % 3 == 1

    def V(self, f):
        w = f * f
        d = w @ self.q + self.t
        gd = self.gi @ d
        v, g = d @ gd / 2 + self.soft @ w, 2 * f * (self.q @ gd + self.soft)
        for p in self.pairs:
            i, j, s = p.T
            z = (s * f[i] * f[j]).sum()
            v += z * z / 2
            np.add.at(g, i, z * s * f[j])
            np.add.at(g, j, z * s * f[i])
        return v, g

    def solve(self, starts=40, seed=0):
        rng, best = np.random.default_rng(seed), None
        for _ in range(starts):
            f = rng.normal(size=len(self.id)) * rng.choice([.3, 1, 2])
            r = minimize(self.V, f, jac=True, method="L-BFGS-B",
                         options={"maxiter": 5000, "ftol": 1e-15, "gtol": 1e-9})
            if best is None or r.fun < best.fun - 1e-9:
                best = r
        f = np.where(np.abs(best.x) < 1e-4, 0, best.x)
        off = [abs((p[:, 2] * f[p[:, 0]] * f[p[:, 1]]).sum()) for p in self.pairs]
        d = self.gi @ (f * f @ self.q + self.t)
        return best.fun, f, max(off, default=0.), self.q @ d + self.soft

    def generators(self):
        """Hermitian matrices of the unbroken group on the scalars: 14 Cartan, two per root."""
        n, half = len(self.id), np.linalg.cholesky(self.gi)
        out = [(np.diag(x).astype(complex), t) for x, t in zip((self.q @ half).T, self.t @ half,
                                                                strict=True)]
        for p in self.pairs:
            e = np.zeros((n, n))
            e[p[:, 0], p[:, 1]] = p[:, 2]
            out += [((e + e.T) / 2 + 0j, 0.), ((e - e.T) / 2j, 0.)]
        return out

    def full(self, starts=30, seed=1):
        """The same minimum with complex vevs and every D-term, and all the mass^2 from the exact
        Hessian: V, phi, eigenvalues, eigenvectors (real, twice as many as fields), group rank."""
        gen, n, rng, best = self.generators(), len(self.id), np.random.default_rng(seed), None
        mats = np.array([np.block([[g.real, -g.imag], [g.imag, g.real]]) for g, _ in gen])
        t, soft = np.array([t for _, t in gen]), np.r_[self.soft, self.soft]

        def fun(x):
            mx = mats @ x
            d = mx @ x + t
            return d @ d / 2 + soft @ x**2, 2 * (d @ mx + soft * x)
        for _ in range(starts):
            r = minimize(fun, rng.normal(size=2 * n) * rng.choice([.3, 1]), jac=True,
                         method="L-BFGS-B", options={"maxiter": 9000, "maxfun": 20000,
                                                     "ftol": 1e-16, "gtol": 1e-9})
            if best is None or r.fun < best.fun - 1e-9:
                best = r
        x = best.x
        mx = mats @ x
        d = mx @ x + t
        hess = np.tensordot(d, mats, 1) + np.diag(soft) + 2 * mx.T @ mx
        ev, vec = np.linalg.eigh(hess)
        return best.fun, x[:n] + 1j * x[n:], ev, vec, np.linalg.matrix_rank(mx, 1e-4)


def readings(c, m, st, roots):
    gram = np.round(pf.num(c.i * c.par.form * c.i.T)).astype(int)
    h, d = (pf.num(x * c.par.form * c.i.T)[0] for x in (c.h, c.delta))
    f = pf.of_norm(gram.astype(float), 4)
    ok = (np.abs(f @ h - np.round(f @ h)) < EPS) & (np.abs(f @ d - np.round(f @ d)) < EPS)
    f = f[ok]
    assert np.allclose(np.linalg.inv(gram), c.gi)
    net = Counter()
    for x in st.F:
        q = tuple(np.round(6 * x["q"]).astype(int).tolist())
        net[q] += x["n"]
        net[tuple(-y for y in q)] -= x["n"]
    net = {q: n for q, n in net.items() if n}
    fac, out = factors(roots, c.gi), []
    for n, col in enumerate(fac):
        if len(col) != 6:
            continue
        a = col[0]
        b = next(x for x in col if abs(a @ c.gi @ x + .5) < EPS)
        for k, other in enumerate(fac):
            for weak in other if k != n else ():
                if tuple(weak) < tuple(-weak):
                    continue
                e = [2 * c.gi @ x for x in (a, b, weak)]
                pick = f[(np.abs(f @ a) < EPS) & (np.abs(f @ b - 1) < EPS)
                         & (np.abs(f @ weak - 1) < EPS)]
                for y in pick:
                    emb = (y, *e)
                    try:
                        num = pf.families(Counter(pf.content(net, emb)))
                    except AssertionError:
                        continue
                    if num in (3, -3):
                        out.append((n, k, len(other), num, emb))
    return out, len(f)


def main():
    folder, tag, *m = sys.argv[1:]
    m = float(m[0]) if m else .3162
    c, mod, x = load(folder, tag)
    roots = gauge_roots(c, mod)
    con = Condensate(x, roots, m)
    v, f, off, mass = con.solve()
    on = np.flatnonzero(f)
    print(tag, "m", m, "factors", [len(z) for z in factors(roots, c.gi)], "V", round(v, 4),
          "of", round(float(x.s.trace @ c.gi @ x.s.trace) / 2, 2), "root D-terms", f"{off:.0e}")
    for i in on:
        print("   on", con.end[i].tolist(), "q.T", round(float(con.q[i] @ c.gi @ con.t), 2),
              "|phi|^2", round(float(f[i]**2), 3), "charged under factors",
              [k for k, z in enumerate(factors(roots, c.gi))
               if np.abs(z @ c.gi @ con.q[i]).max() > EPS])
    live = [r for r in roots if np.abs(con.q[on] @ c.gi @ r).max(initial=0) < EPS]
    print("   unbroken roots", len(live), "rank broken",
          np.linalg.matrix_rank(con.q[on], EPS) if len(on) else 0, "of 14; lowest mass^2 of the",
          "fields that are off", np.round(np.sort(mass[f == 0])[:8], 3).tolist())
    found, total = readings(c, mod, x.s, roots)
    print("   vectors F", total, "readings", len(found))
    st = fs.light_states(c, mod)
    ferm = Counter()
    for z in st.F:
        ferm[tuple(np.round(6 * z["q"]).astype(int).tolist())] += z["n"]
    rows = Counter()
    for n, k, size, num, e in found:
        q = con.q
        y = 6 * (q @ e[0]) - 2 * (q @ e[1] + 2 * (q @ e[2])) - 3 * (q @ e[3])
        charged = np.abs(np.stack([q @ e[1], q @ e[2], q @ e[3], y])).max(0) > EPS
        bad = [i for i in on if charged[i]]
        what = tuple(sorted(Counter(
            f"col {round(abs(q[i] @ e[1]) + abs(q[i] @ e[2]))} iso {round(q[i] @ e[3])} "
            f"6Y {round(y[i])}" for i in bad).items()))
        low = float(mass[charged & (f == 0)].min())
        rows[n, k, size, num, pf.show(pf.content(ferm, e)), what, round(low, 3)] += 1
    for r, n in sorted(rows.items(), key=lambda z: len(z[0][5])):
        print("  ", n, "colour = factor", r[0], "weak in factor", r[1], "with", r[2], "roots;",
              "sign", r[3], r[4], "| charged vevs", dict(r[5]), "| lowest charged mass^2", r[6],
              flush=True)


if __name__ == "__main__":
    main()
