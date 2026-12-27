"""Model P: quartic lambda of g^2 |A|^2 |B|^2 for brane scalars A of theta^-1 and B of theta^3 at
opposite ends of the light circle, as a function of the gravitino mass at the valley.

V_4 = g^2/2 (|A|^4 + |B|^4) + g^2 lambda |A|^2 |B|^2 is unbounded below if lambda < -1. The two
fields keep different supersymmetries; the exchanged fields are the winding scalars of theta^2 h.

    python e6_valley_p_quartic.py DIR scan [y2 ...]     (DIR contains orb0.pkl; writes nothing)
    python e6_valley_p_quartic.py DIR flat [y2 ...]     sums over D-flat directions
    python e6_valley_p_quartic.py DIR heavy [y2 ...]    lightest exchanged scalars of theta^2 h
"""

import sys
from collections import defaultdict

import e6_mixed_quartic as mq
import e6_model_p as mp
import numpy as np
import sympy as sp
import verify_610_hamiltonian as vh
from scipy.optimize import linprog

from strings4d import front_a3 as fa


def shifted(c, plane, y2):
    """Same 15 coordinates of the plane, another y_n^2 (m_3/2^2 = 2 y_n^2 M_s^2)."""
    g, y2, w1, w2 = c.par.form, sp.Rational(y2), plane.row(0), plane.row(1)
    null = sp.Matrix([list(map(int, c.null))]) * c.nb
    x = w1 + (-1 / y2 - (w1 * g * w1.T)[0]) / 2 / (w1 * g * null.T)[0] * null
    return sp.Matrix.vstack(x, w2)


def reduce(x):
    h, u, r = fa._int_row_reduce(np.asarray(x).tolist())
    return *(np.array([[int(t) for t in row] for row in z]) for z in (h, u)), r


class Exchange:
    """Momenta exchanged between a scalar of theta^-1 (or theta) and one of theta^3."""

    def __init__(self, folder, point="valley", y2=None, al=1):
        self.c, self.w = mp.get(folder)
        self.states = mp.model(point)
        self.plane = self.w[point]
        self.at(y2)
        m = self.m
        self.minus = sum((-1) ** k * np.linalg.matrix_power(m.act, k) for k in range(6)) / 6
        b = m.basis[2]
        self.dual = np.linalg.inv(b @ m.g @ b.T) @ b
        self.h, self.u, r = reduce(np.round(6 * self.dual @ m.g @ m.ib.T).astype(int))
        self.ker = self.u[r:] @ self.dual
        act = np.round(m.act).astype(int)
        _, u, r = reduce(np.linalg.matrix_power(act, 3) + np.eye(28, dtype=int))
        p = 3 * u[r:] @ self.minus
        assert abs(p - np.round(p)).max() < 1e-6
        h, _, r = reduce(np.round(p).astype(int))
        self.proj, self.off = h[:r] / 3, 2 * m.h + (al + self.c.odd) * m.delta

    def at(self, y2=None):
        self.m = self.c.model(self.plane if y2 is None else shifted(self.c, self.plane, y2))

    def short(self, basis, p0, bound):
        maj = self.m.gl + self.m.gr
        k = np.array(vh._lll(basis @ maj @ basis.T).tolist(), float) @ basis
        gram = k @ maj @ k.T
        c = p0 @ maj @ k.T @ np.linalg.inv(gram)
        assert abs(c @ k - p0).max() < 1e-8
        y = vh.short(gram, c - np.round(c), bound) @ k
        return y, np.array([np.einsum("ni,ij,nj->n", y, g, y) for g in (self.m.gl, self.m.gr)]).T

    def coset(self, q6):
        """A momentum of theta^2 with six times the charges q6, or None."""
        m = self.m
        t = np.array(q6) - 6 * self.off @ m.g @ m.ib.T
        t, v = np.round(t).astype(int), np.zeros(28)
        for row, c in zip(self.h, self.u, strict=False):
            if not row.any():
                break
            j = np.flatnonzero(row)[0]
            if t[j] % row[j]:
                return None
            k = t[j] // row[j]
            t, v = t - k * row, v + k * (c @ self.dual)
        return None if t.any() else v

    def exchange(self, q6, zero, bound, s_bound):
        v = self.coset(q6)
        if v is None:
            return None
        y, hs = self.short(self.ker, (v + self.off) @ self.minus, bound)
        two_a = 2 - np.array(q6) @ self.states.gi @ np.array(q6) / 36
        kind = np.round((hs[:, 0] - hs[:, 1] - two_a) * 3).astype(int) % 6
        first = y[np.flatnonzero(kind == zero)[0]]
        n, nn = self.short(self.proj, np.zeros(28), s_bound)
        glue = abs((nn[:, 0] - nn[:, 1] + .5) % 1 - .5) > 1e-4
        return hs, np.c_[nn, glue, np.cos(np.pi * (n @ self.m.g @ first))]

    def quartic(self, i, j, eps=.2, n=16, bound=16., s_bound=8., al=1 / 6):
        """(lambda, q_A.q_B)."""
        a, b = self.states.S[i], self.states.S[j]
        qa, qb = (np.round(6 * s["q"]).astype(int) for s in (a, b))
        dot = float(a["q"] @ self.states.gi @ b["q"])
        half = round((2 * dot) % 1, 3) == .5
        kinds = ((1, 3, 1), (-1, 3, -1)) if half else ((1, 5, -1), (-1, 1, 1))
        blocks = [mq.Mixed(s * dot, hs, s, al, ns, eta) for s, zero, eta in kinds
                  for hs, ns in (self.exchange(qa - s * qb, zero, bound, s_bound),)]
        return float(mq.quartic(*blocks, eps, n)), dot

    def winding(self, top=1.6):
        """{six times the charge: [(alpha' m^2, x^2, y^2)]} of the scalars of theta^2 h."""
        m, out = self.m, defaultdict(list)
        p, l2, r2 = m.momenta(2, 1, 2 + top, 1 / 3 + top / 2 + .02)
        p = p[abs(l2 - r2 - 5 / 3) < 1e-6]
        n, q = p @ self.minus, np.round(6 * p @ m.g @ m.ib.T).astype(int)
        x2, y2 = (np.einsum("ni,ij,nj->n", n, g, n) for g in (m.gl, m.gr))
        for c, x, y in zip(q.tolist(), x2, y2, strict=True):
            out[tuple(c)].append((2 * y - 2 / 3, x, y))
        return out

    def flat(self, ka, kb, neutral):
        """[(smallest sum_B lambda_AB |B|^2, A, [(B, |B|^2)])] over the D-flat |B|^2 with sum 1 of
        the sector kb, for each A of ka; lambda estimated as in `dangerous`, with both channels.
        On such a direction the B have no quartic of their own and m_A^2 = g^2 sum lambda |B|^2."""
        s, w, out = self.states, self.winding(), []
        a, b = ([i for i, x in enumerate(s.S) if x["k"] == k and x["L"][20] > 0] for k in (ka, kb))
        b = [j for j in b if not neutral or j in s.neutral]
        q = np.array([s.S[j]["q"] for j in b])
        for i in a:
            lam = []
            for j in b:
                qa, qb = s.S[i]["q"], s.S[j]["q"]
                dot = float(qa @ s.gi @ qb)
                k = 4**(1 / 3) / 2 if round((2 * dot) % 1, 3) == .5 else 1.
                lam.append(-dot - 4 * k * sum(
                    y * 4**(-x - y) / m2 for z in (1, -1)
                    for m2, x, y in w.get(tuple(np.round(6 * (qa - z * qb)).astype(int)), ())
                    if abs((x - y - 2 * z * dot + 4 / 3) % 2 - 1) < 1e-3))
            r = linprog(lam, A_eq=np.vstack([q.T, np.ones(len(b))]), bounds=(0, None),
                        b_eq=[0] * q.shape[1] + [1], method="highs")
            if r.status == 0:
                out.append((r.fun, i, [(j, x) for j, x in zip(b, r.x, strict=True) if x > 1e-6]))
        return sorted(out, key=lambda z: z[0])

    def dangerous(self, keep):
        """The pairs with the most negative estimate -q_A.q_B - 8 sum lambda_3^2/(alpha' m^2)."""
        s, w, rows, seen, out = self.states, self.winding(), [], set(), []

        def fields(k):
            return [i for i, x in enumerate(s.S) if x["k"] == k and x["L"][20] > 0]
        for e in (0, 1):
            for i in fields((5, e)):
                for j in fields((3, 1 - e)):
                    a, b = s.S[i], s.S[j]
                    dot = float(a["q"] @ s.gi @ b["q"])
                    k = 4**(1 / 3) / 2 if round((2 * dot) % 1, 3) == .5 else 1.
                    hit = [z for z in w.get(tuple(np.round(6 * (a["q"] - b["q"])).astype(int)), ())
                           if abs((z[1] - z[2] - 2 * dot + 4 / 3) % 2 - 1) < 1e-3]
                    pole = -4 * k * sum(y * 4**(-x - y) / m2 for m2, x, y in hit)
                    rows.append((round(pole - dot, 6), i, j, dot, pole))
        for est, i, j, dot, pole in sorted(rows):
            key = round(est, 3), s.S[i]["k"], i in s.neutral and j in s.neutral
            if key not in seen and len(out) < keep:
                seen.add(key)
                out.append((i, j, dot, pole))
        return out


def name(x):
    """Field with the charges of a scalar of the labels."""
    if x["col"] != (0, 0):
        return {(-4, 0): "uc", (2, 0): "dc", (-2, 0): "dbar", (1, 1): "Q"}[x["Y"], abs(x["t3"])]
    return {(0, 0): "N", (0, 6): "ec", (0, -6): "ebar", (1, -3): "L/Hd", (1, 3): "Hu/Lbar"}[
        abs(x["t3"]), x["Y"]]


def main():
    folder, what, *y2 = sys.argv[1:]
    e = Exchange(folder)
    s = e.states
    for y in y2 or ("1/80", "1/40", "9/200", "1/20", "11/200", "3/50", "1/16", "7/100", "2/25"):
        e.at(y)
        print("y_n^2 =", y, "m_3/2/M_s =", round(float(2 * sp.Rational(y)) ** .5, 4), flush=True)
        if what == "heavy":
            low = sorted((m2, q) for q, z in e.winding().items() for m2, _, _ in z)[:8]
            for m2, q in low:
                q = np.array(q) / 6
                print("  ", round(m2, 4), "q.T", round(float(q @ s.gi @ s.trace), 2),
                      "B-L", round(float(q @ mp.BL), 2), np.round(6 * q).astype(int).tolist())
            continue
        if what == "flat":
            for ka, kb, neutral in (((5, 1), (3, 0), True), ((5, 1), (3, 0), False),
                                    ((5, 0), (3, 1), False)):
                est, i, on = e.flat(ka, kb, neutral)[0]
                lam = [e.quartic(i, j)[0] for j, _ in on]
                print("  ", ka, kb, "B neutral" if neutral else "all B", i, on, "estimate",
                      round(est, 4), "lambda", np.round(lam, 4), "sum",
                      round(sum(z * x for z, (_, x) in zip(lam, on, strict=True)), 4), flush=True)
            continue
        for i, j, dot, pole in e.dangerous(3):
            lam, _ = e.quartic(i, j)
            a, b = s.S[i], s.S[j]
            print("  ", i, a["k"], name(a), j, b["k"], name(b), "q_A.q_B", round(dot, 3),
                  "pole", round(pole, 3), "lambda", round(lam, 4), flush=True)


if __name__ == "__main__":
    main()
