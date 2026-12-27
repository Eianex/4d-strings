# ruff: noqa: E501, E741
"""Cubic couplings of T3 that decide the proton at S1 to S4: exact rules, exact zeros, and the massless combinations (task t3-proton, R8270-R8279).

Exact rule of a cubic term: the 32 integers of t2_vacuum.Model (22 charges, 3 H-momenta, 7 right momenta, all times 6) of the three states add up to W, with no picture change.  In the frame where the
twist is a shift every state is one exponential, one vertex per charge (stored in the table), so an allowed term has modulus one times g and a forbidden one is zero: there is no third case.
Oscillators: none among the massless states (every left momentum has q G q = 2, checked).
Signs: components of one invariant of the hidden group are tied by its roots (t2_vacuum_point.algebra on all 466 states); the phase between different invariants is free.
Mass matrix at a vacuum: cubic part exactly known up to those phases.  Then its null space, the couplings of the null space, and the F conditions of the neutral fields that are off.
Run: python FILE OUT.json
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model, hnf
from t2_vacuum_couplings import Couplings
from t2_vacuum_point import algebra

KINDS = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "H": (0, 0, 1, 3), "e": (0, 0, 0, 6), "D": (1, 0, 0, -2), "ub": (1, 0, 0, 4), "eb": (0, 0, 0, -6), "f": (0, 0, 0, 3), "fb": (0, 0, 0, -3), "n": (0, 0, 0, 0)}


class Cubic:
    def __init__(self, m):
        self.m = m
        self.key = {tuple(x): i for i, x in enumerate(m.v)}
        assert len(self.key) == len(m.v) and set(m.d["vertices per charge"]) == {"1"} and m.d["charges with a vertex that is no field"] == 0
        self.six = [(int(l[0]), int(l[1]), int(l[2]), int(6 * l[3])) for l in m.lab]
        w = Couplings(m, [], cap=3).w
        self.head = {i: i for i in m.ne} | {j: i for i, l in enumerate(self.six) if any(l) and l in KINDS.values() for j in w[i].values()}  # state -> highest weight of its multiplet
        self.kind = {i: k for k, x in KINDS.items() for i, l in enumerate(self.six) if l == x}
        _, mat, neg = algebra(m, list(range(len(m.v))))
        self.roots = [{int(a): (int(np.argmax(np.abs(e[:, a]))), float(e[np.argmax(np.abs(e[:, a])), a])) for a in np.flatnonzero(e.any(0))} for e in [*mat.values(), *neg.values()]]
        n = len(m.v)
        self.terms, self.of = [], defaultdict(list)
        for a in range(n):
            for b in range(a, n):
                c = self.key.get(tuple(z - x - y for z, x, y in zip(m.W, m.v[a], m.v[b], strict=True)))
                if c is not None and c >= b:
                    self.terms.append((a, b, c))
        for t in self.terms:
            for i in set(t):
                self.of[i].append(t)

    def orbit(self, t):
        """{product of states: coefficient} of the invariant of the hidden group that contains t, coefficient of t = 1; None if invariance makes t zero."""
        seen, st, rows = {t: 0}, [t], defaultdict(lambda: defaultdict(float))
        while st:
            u = st.pop()
            for n, e in enumerate(self.roots):
                for k in range(3):
                    if u[k] in e:
                        w = tuple(sorted((*u[:k], e[u[k]][0], *u[k + 1 :])))
                        if (n, w) not in rows:  # every product that this root sends to w
                            back = {b: (a, c) for a, (b, c) in e.items()}
                            for p in range(3):
                                if w[p] in back:
                                    x = tuple(sorted((*w[:p], back[w[p]][0], *w[p + 1 :])))
                                    rows[n, w][x] += back[w[p]][1]
                                    if x not in seen:
                                        seen[x] = len(seen)
                                        st.append(x)
        a = np.zeros((max(len(rows), 1), len(seen)))
        for r, l in enumerate(rows.values()):
            for x, c in l.items():
                a[r, seen[x]] = c
        _, s, vt = np.linalg.svd(a)
        nul = vt[int((s > 1e-9).sum()) :]
        if not len(nul) or np.abs(nul[:, 0]).max() < 1e-9:
            return None
        assert len(nul) == 1, "two invariants in one orbit"
        return {x: float(np.round(nul[0][i] / nul[0][0], 9)) for x, i in seen.items()}

    def coefficients(self):
        """{term: coefficient} with one invariant scaled so that its largest entry is 1, and the number of invariants; every allowed term must have modulus one."""
        out, n = {}, 0
        for t in self.terms:
            if t not in out:
                o = self.orbit(t)
                n += 1
                if o is None:
                    out[t] = (0.0, n)
                else:
                    out |= {x: (c, n) for x, c in o.items()}
        return out, n


    def states(self, w):
        """States with Standard Model weights w = (2 of SU(3), SU(2), 6 Y); one state of every multiplet."""
        return [i for i, x in enumerate(self.six) if x == tuple(w)]

    def tensor(self, sign, *weights):
        """Exact coefficients, in units of g, of the products of states with these Standard Model weights."""
        x = np.zeros([len(self.states(w)) for w in weights])
        at = [{i: n for n, i in enumerate(self.states(w))} for w in weights]
        for t in self.terms:
            for p in set(itertools.permutations(t)):
                if all(i in a for i, a in zip(p, at, strict=True)):
                    x[tuple(a[i] for i, a in zip(p, at, strict=True))] = sign[t]
        return x

    def mass(self, sign, z, a):
        """(mass matrix with one vev, K pairs) of the states of weight a against those of weight -a."""
        b = tuple(-x for x in a)
        w = self.tensor(sign, a, b, (0, 0, 0, 0))
        w = w @ np.array([z.get(i, 0) for i in self.states((0, 0, 0, 0))])
        q = {tuple(self.m.v[j][:22]): n for n, j in enumerate(self.states(b))}
        k = np.zeros(w.shape)
        for n, i in enumerate(self.states(a)):
            j = q.get(tuple(-x for x in self.m.v[i][:22]))
            if j is not None:
                k[n, j] = 1
        return w, k

    def signs(self):
        """{term: +1 or -1}: the exact cubic W in units of g, in the basis where the simple roots of the hidden group act with +1.

        Each massless field is one boson vertex exp(i P.X) with P = (22 charges; 3 H-momenta, 7 right momenta; ghost -1).  Coefficient = c(x, y) c(x, z) c(y, z) with a bilinear cocycle
        c(P, Q) = exp(i pi P.A.Q), A + A^T = Gram matrix of the lattice of all P, so that c(P, Q) / c(Q, P) = (-1)^(P.Q).  Checked: P.Q whole for all pairs, P.P even, right norm 1, the coefficient does
        not depend on the order, and the 992 signs agree with the hidden gauge invariance after a change of sign of the fields (linear system modulo 2; one flipped sign breaks it)."""
        m = self.m
        g = np.array([[float(Fr(x)) for x in r] for r in m.d["gi"]])
        h = hnf([list(map(int, x)) + [-1] for x in m.v])
        f = np.array(h, float)
        gram = (f[:, :22] / 6) @ g @ (f[:, :22] / 6).T - (f[:, 22:32] / 6) @ (f[:, 22:32] / 6).T + np.outer(f[:, 32], f[:, 32])
        gi = np.round(gram).astype(int)
        v = np.array(m.v)
        assert np.abs(gram - gi).max() < 1e-6 and not (np.diag(gi) % 2).any() and {int(x) for x in (v[:, 22:] ** 2).sum(1)} == {36}
        x = []
        for p in m.v:
            p, o = [*map(int, p), -1], []
            for r in h:
                i = next(j for j, y in enumerate(r) if y)
                assert p[i] % r[i] == 0
                k = p[i] // r[i]
                p = [a - k * b for a, b in zip(p, r, strict=True)]
                o.append(k)
            assert not any(p)
            x.append(o)
        x = np.array(x) % 4
        a = np.tril(gi, -1) + np.diag(np.diag(gi) // 2)
        c = (x @ a @ x.T) % 2
        raw = {}
        for t in self.terms:
            y = {int(c[p[0], p[1]] + c[p[0], p[2]] + c[p[1], p[2]]) % 2 for p in itertools.permutations(t)}
            assert len(y) == 1
            raw[t] = y.pop()
        co, _ = self.coefficients()
        eq = [({*()} ^ {t[0]} ^ {t[1]} ^ {t[2]} ^ {1000 + co[t][1]}, (raw[t] + (co[t][0] < 0)) % 2) for t in self.terms]
        sol, self.control = gf2(eq), 0
        for k in range(0, len(eq), 25):  # control: one wrong sign must make the system unsolvable
            bad = list(eq)
            bad[k] = (bad[k][0], 1 - bad[k][1])
            self.control += gf2(bad) is None
        assert sol is not None, "the signs do not agree with gauge invariance"
        return {t: float(co[t][0] * (-1) ** sol.get(1000 + co[t][1], 0)) for t in self.terms}


def gf2(eqs):
    """Solution {unknown: bit} of equations (set of unknowns, bit) modulo 2, or None."""
    piv = {}
    for x, b in eqs:
        x = set(x)
        while x:
            l = max(x)
            if l not in piv:
                piv[l] = (x, b)
                break
            x, b = x ^ piv[l][0], b ^ piv[l][1]
        else:
            if b:
                return None
    out = {}
    for l in sorted(piv):
        x, b = piv[l]
        out[l] = (b + sum(out.get(i, 0) for i in x if i != l)) % 2
    return out


def physical(e, sign):
    """Puts the exact cubic coefficients in t3_point_exact.Equations; returns how many invariants were set."""
    n, new = 0, []
    for a, r, k in e.list:
        if not len(r) and e.b.t.I[a][1] == 3:
            _, _, u, cf = e.b.t.I[a]
            v = [sign[tuple(sorted(int(e.b.ne[i]) for i in x))] / y for x, y in zip(u, cf, strict=True)]
            assert np.ptp(v) < 1e-6
            k, n = v[0], n + 1
        new.append((a, r, k))
    e.list = new
    return n


if __name__ == "__main__":
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    c = Cubic(m)
    print("q G q of the states", {round(float(q @ m.gi @ q), 6) for q in m.q}, "| cubic terms", len(c.terms), flush=True)
    co, n = c.coefficients()
    s = c.signs()
    print("invariants", n, "| moduli inside them", Counter(round(abs(x), 3) for x, _ in co.values()), "| terms outside the list", len(set(co) - set(c.terms)), "| wrong signs detected", c.control, "of", len(range(0, len(c.terms), 25)))
    kinds = defaultdict(set)
    for t in c.terms:
        if all(i in c.head for i in t):
            h = tuple(sorted(c.head[i] for i in t))
            kinds["".join(sorted(c.kind[i] for i in h))].add(h)
    out = {"about": "cubic superpotential of T3 in units of g: fields = indices of t3_vacuum_table (highest weight of each multiplet); signs: neutral terms, physical signs in the gauge basis", "matter": {k: sorted(l) for k, l in sorted(kinds.items()) if k != "nnn"}, "neutral": [[*map(int, t), int(s[t])] for t in c.terms if all(i in m.ne for i in t)]}
    for k, l in out["matter"].items():
        print(k, len(l), l[:12])
    Path(sys.argv[1]).write_text(json.dumps(out, separators=(",", ":")))
