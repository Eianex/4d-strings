"""Model P: one-loop masses of the 130 massless brane scalars (theta and theta^3), leading order in
the gravitino mass, and the vacuum of D-terms + soft masses + Fayet-Iliopoulos term.

The null vector n (light direction) is a segment with two ends; every brane scalar sits at one of
them (its label al). At leading order only 5D fields run in the loops, bosons with p.n even and
fermions shifted by the Scherk-Schwarz phase. In units g^2 M_s^2/(48 pi^2), m = m_3/2/M_s:

  m_A^2 = 4u sum_b |c_b|^2 I(M_b, phi_b) + u I(0, 0) q_A.S_e + q_A.Tr q ,  u = 48 pi^2,
  I(M, phi) = sum_{w odd} cos(pi w phi) m^2/(2 pi^4 w^3) (1 + b M) exp(-b M),  b = pi w/m.

  b: 5D bosons that couple A to a massless field of the same end; |c|^2 = 4^(-p_N^2) for vectors,
  K 4^(-x^2) for theta^2 fields, K = 1 or 4^(1/3)/2 for the class of fixed points.
  S_e: D-term tadpole, charges of the 5D scalars minus those of the 5D fermions (sign by the end).
  q_A.Tr q: the supersymmetric Fayet-Iliopoulos term, not suppressed by m.
With a massless vector only, m_A^2 = 7 zeta(3) g^2 C/(16 pi^4) (1/R)^2, the known 5D result
(hep-ph/9810410; there 1/R = 2 m_3/2). Neglected: corrections exp(-pi/m) of 4D massive strings,
F-terms, two loops.

    python e6_valley_p_masses.py DIR [m ...]            (writes nothing; about 2 min per point)
"""

import itertools
import sys
from collections import Counter, defaultdict

import e6_parent_first as pf
import e6_valley_p_quartic as vq
import numpy as np
import sympy as sp
import verify_610_hamiltonian as vh
from scipy.optimize import minimize

UNIT = 48 * np.pi**2
K13 = 4**(1 / 3) / 2


def ends(s):
    """Scalars (first components of chiral multiplets of the supersymmetry kept there) by end."""
    out = [[], []]
    for i, x in enumerate(s.S):
        r = x["L"][20]
        if x["k"] == (1, 0) or x["k"] == (3, 0) and r < 0:
            out[0].append(i)
        if x["k"] == (5, 1) or x["k"] == (3, 1) and r > 0:
            out[1].append(i)
    return out


def key(q):
    return tuple(np.round(6 * np.asarray(q)).astype(int).tolist())


def loop(mass, phase, m):
    w = np.arange(1, 30, 2)
    b = np.pi * w / m
    return (np.cos(np.pi * w * phase) * m**2 / (2 * np.pi**4 * w**3)
            * np.exp(-b * mass) * (1 + b * mass)).sum()


class Soft:
    def __init__(self, folder, point):
        self.x = x = vq.Exchange(folder, point, al=0)
        self.s, self.m, self.c, self.memo = x.states, x.m, x.c, {}
        inv = self.c.basis.inv()
        self.n = pf.num(sp.Matrix([list(map(int, self.c.null))]) * self.c.nb * inv)[0]
        self.w1, self.w2 = (pf.num(x.plane.row(k) * inv)[0] for k in (0, 1))
        act = self.m.act
        self.pm = np.eye(28) - x.minus - sum(np.linalg.matrix_power(act, k) for k in range(6)) / 6
        self.end = ends(self.s)
        self.u = self.table(np.eye(28), np.zeros(28), False)
        off = 2 * self.m.h + self.c.odd * self.m.delta
        self.t = self.table(np.linalg.inv(self.m.basis[2] @ self.m.g @ self.m.basis[2].T)
                            @ self.m.basis[2], off, True)
        self.src = self.sources()
        self.terms = [self.couplings(e) for e in (0, 1)]

    def table(self, dual, off, twisted, top=1.):
        """{charge: [(M_5, phase, x^2, neutral momentum, phase of theta)]}: 5D bosons (p^2 = 2,
        p.n = 0) modulo 2n. The frame with y_n -> 0 is used to list them."""
        m, g = self.m, self.m.g
        w1 = self.w1 - (400 + self.w1 @ g @ self.w1) / 2 * self.n
        n1, n2 = -(w1 @ g @ w1), -(self.w2 @ g @ self.w2)
        right = (np.outer(g @ w1, g @ w1) / n1 + np.outer(g @ self.w2, g @ self.w2) / n2
                 - self.pm @ g @ self.pm.T)
        maj = g + 2 * right
        basis = np.array(vh._lll(dual @ maj @ dual.T).tolist(), float) @ dual
        c = np.linalg.lstsq(basis.T, off, rcond=None)[0]
        assert abs(c @ basis - off).max() < 1e-7
        p = vh.short(basis @ maj @ basis.T, c - np.round(c), 2 + 2 * top**2 + .3) @ basis
        p = p[(abs(p @ g @ self.n) < 1e-6) & (abs(p @ self.pm).max(1) < 1e-6)
              & (abs(np.einsum("ni,ij,nj->n", p, g, p) - 2) < 1e-6)]
        assert abs((p @ g @ m.delta + .5) % 1 - .5).max() < 1e-6
        found = {}
        for v in p:
            nn = v @ self.x.minus
            pn = nn - round(v @ g @ self.w1 / 2) * 2 * self.n
            phase = (pn @ g @ self.w1 + 1 - 1e-7) % 2 - 1 + 1e-7
            y = (nn @ g @ self.w2)**2 / n2
            neutral = abs(nn - round(nn @ g @ self.w1) * self.n).max() < 1e-6
            q, om = key(v @ g @ m.ib.T), 0 if twisted else round((2 * v @ g @ m.h) % 1, 3)
            k = (q, abs(round(phase, 5)), om) if neutral else (q, round(phase, 5), tuple(
                np.round((pn - phase * self.n) @ g, 4) + 0.))
            found[k] = q, ((2 * y)**.5, phase, nn @ g @ nn + y, neutral, om)
        out = defaultdict(list)
        for q, z in found.values():
            out[q].append(z)
        return out

    def sources(self):
        s, z, f = self.s, 0, 0
        for x in s.S:                           # chiral at the first end: r_2 + r_3 < 0, r_4 = 0
            r = x["L"][20:] / 36
            if x["a"] % 2 == 0 and abs(r[2]) < 1e-9 and r.sum() < 0:
                z = z + x["q"]
        for x in s.F:
            if x["a"] % 2 == 0:
                f = f + x["q"] * x["n"]
        self.trace = [sum(s.S[i]["q"] for i in self.end[e]) + (z * (1, -1)[e] + f) / 2
                      for e in (0, 1)]
        assert abs(sum(self.trace) - s.trace).max() < 1e-6
        return z - f, -z - f

    def zero_class(self, q):
        """Is the exchanged class the one with K = 1?"""
        if q not in self.memo:
            x = self.x
            _, hs = x.short(x.ker, (x.coset(q) + x.off) @ x.minus, 9.)
            q2 = np.array(q) @ self.s.gi @ np.array(q) / 36
            kind = np.round((hs[:, 0] - hs[:, 1] + q2) * 3).astype(int) % 6
            self.memo[q] = (kind == 0).mean() < .5
        return self.memo[q]

    def couplings(self, e):
        """{scalar: [(|c|^2, M_5, phase)]}"""
        s, out, sign, om = self.s, {}, 1 if e else -1, 1 / 3 if e else 2 / 3
        by = {(s.S[i]["a"] == 3, key(s.S[i]["q"])): i for i in self.end[e]}
        assert len(by) == len(self.end[e])
        for i in self.end[e]:
            q, t3, c = s.S[i]["q"], s.S[i]["a"] == 3, [(1., 0., 0.)]
            for k, zs in self.u.items():
                p = np.array(k) / 6
                for mass, phase, x2, neutral, w in zs:
                    c2 = 1. if neutral else 4.**-x2
                    if w in (0, 1) and (t3, key(q + p)) in by:
                        c.append((c2, mass, phase))
                    if t3 and abs(w - om) < .01 and by.get((True, key(-q - p)), i) != i:
                        c.append((c2, mass, phase))
            for (o3, _), j in by.items():
                k = key((sign if t3 or o3 else -sign) * (q + s.S[j]["q"]))
                if t3 and o3 or k not in self.t:
                    continue
                f0 = self.zero_class(k)
                if f0 and not t3 and not o3:
                    continue
                for mass, phase, x2, neutral, _ in self.t[k]:
                    assert not neutral
                    c.append(((1. if f0 else K13) * 4.**-x2, mass, phase))
            out[i] = c
        return out

    def masses(self, m):
        """{scalar: (gauge and Yukawa part, D-term tadpole, FI)} at the origin."""
        out, s, zero = {}, self.s, loop(0, 0, m)
        for e in (0, 1):
            for i, c in self.terms[e].items():
                q = s.S[i]["q"] @ s.gi
                out[i] = (4 * UNIT * sum(w * loop(a, b, m) for w, a, b in c),
                          float(UNIT * zero * (q @ self.src[e])), float(q @ s.trace))
        return out

    def vacuum(self, mass, only=None):
        """min 1/2 |sum w q + Tr q|^2 + sum soft w over w = 48 pi^2 |phi|^2/M_s^2 >= 0 (convex; only
        Cartan D-terms). Returns {scalar: w}, V and the masses of all the scalars there."""
        s = self.s
        on = [i for i in mass if only is None or only(s.S[i])]
        ch = np.linalg.cholesky(s.gi)
        q, t = np.array([s.S[i]["q"] for i in on]) @ ch, s.trace @ ch
        soft = np.array([sum(mass[i][:2]) for i in on])

        def f(w):
            d = w @ q + t
            return .5 * (d**2).sum() + soft @ w, q @ d + soft
        r = minimize(f, np.full(len(on), .1), jac=True, method="L-BFGS-B",
                     bounds=[(0, None)] * len(on),
                     options={"maxiter": 50000, "maxfun": 100000, "ftol": 1e-16, "gtol": 1e-10})
        d = ch @ (r.x @ q + t)
        after = {i: float(s.S[i]["q"] @ d) + sum(mass[i][:2]) for i in mass}
        return {i: float(w) for i, w in zip(on, r.x, strict=True) if w > 1e-3}, float(r.fun), after


def neutral(x):
    return x["col"] == (0, 0) and x["t3"] == 0 and x["Y"] == 0


def table(s, mass, cut):
    out = defaultdict(Counter)
    for i, v in mass.items():
        x = s.S[i]
        out[vq.name(x), x["k"], round(float(x["q"] @ s.gi @ s.trace))][round(float(v), 2)] += 1
    return {k: dict(v) for k, v in sorted(out.items()) if min(v) < cut}


def cubics(s, i, on):
    """Mass terms F_i F_j <phi> with one vev of `on` for the fermion partner of the scalar i."""
    both = {k for j in on for k in (j, s.bar[j])}
    rows = [k for k, f in enumerate(s.F) if key(f["q"]) == key(s.S[i]["q"])]
    assert len(rows) == 1
    return s.cubic(rows, range(len(s.F)), both)


def main():
    folder, *ms = sys.argv[1:]
    for point in ("valley", "generic"):
        x = Soft(folder, point)
        s = x.s
        print(point, "traces T_e.T", [round(float(t @ s.gi @ s.trace), 3) for t in x.trace])
        for m in map(float, ms or (.02, .1, .2, .25, .3162, .4)):
            mass = x.masses(m)
            print(f"{point} m = {m}: negative at the origin",
                  table(s, {i: sum(v) for i, v in mass.items()}, 0))
            for tag, only in (("neutral vevs", neutral), ("any vev", None)):
                on, v, after = x.vacuum(mass, only)
                low = {i: z for i, z in after.items() if z < -1e-3}
                print(f"   {tag}: V = {v:.3f} of 24; vevs", dict(Counter(
                    (vq.name(s.S[i]), s.S[i]["k"]) for i in on)), "negative", table(s, low, 0))
                if only:
                    print("      one-vev mass terms of the negative ones:",
                          sum(len(cubics(s, i, on)) for i in low), flush=True)


if __name__ == "__main__":
    assert len(list(itertools.islice(sys.argv, 2))) == 2, __doc__
    main()
