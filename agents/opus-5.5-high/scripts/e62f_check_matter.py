# ruff: noqa: E501
"""Mass matrices, Yukawa matrices and light states at a point v of the class (task e62f-check). Own code.

Same draw as the Potential: the coefficients of one product of multiplets are shared between neutral, weak and coloured components, so the pair
eaten by the two broken roots with hypercharge must come out massless by itself (a check of the invariants).
"""

import numpy as np

KINDS = {  # colour, 2T, 6Y of the highest weight, convention Q = 1
    "Q": (-1, 1, 1),
    "Qb": (1, 1, -1),
    "u": (1, 0, -4),
    "d": (1, 0, 2),
    "db": (-1, 0, -2),
    "L": (0, 1, -3),
    "H": (0, 1, 3),
    "e": (0, 0, 6),
    "eb": (0, 0, -6),
}


class Matter:
    def __init__(self, pot, z3="/tmp/e62f-check/z3.npy"):
        self.p, m = pot, pot.m
        self.m = m
        self.kind = {k: [] for k in KINDS}
        roots = [r for r in (*m.simple["c3"], m.simple["w3"][0])]
        shifts = [np.zeros(22, dtype=int)]
        for x in shifts:
            for r in roots:
                for s in (r, -r):
                    y = x + s
                    if int(y @ m.gl @ y) <= 5 * 432**2 and not any((y == z).all() for z in shifts):
                        shifts.append(y)
        at = {(int(m.mult[i]), tuple(m.q[i])): i for i in range(m.n)}
        self.comp = {}
        for i, nm in m.name.items():
            lab = (int(m.col[i]), int(m.t3[i]), int(m.y6[i]))
            for k, v in KINDS.items():
                if lab == v:
                    self.kind[k].append(nm)
            c = {}
            for x in shifts:
                j = at.get((int(m.mult[i]), tuple(m.q[i] + x)))
                if j is not None:
                    c[int(m.idx["c3"][j][1]) if m.idx["c3"][j][0] else 0, int(m.t3[j])] = j
            self.comp[nm] = c
        z = np.load(z3)[0]
        self.z3 = {nm: int(z[i]) for i, nm in m.name.items()}

    def value(self, pairs, v, top):
        """{tuple of component indices: [sum over the terms with k vevs, k = 0..top]}."""
        m, p = self.m, self.p
        cl = np.array(p.cl)
        on = cl[np.abs(v) > 0]
        val = np.zeros(m.n, complex)
        val[cl] = v
        e = len(pairs[0])
        out = {x: np.zeros(top + 1, complex) for x in pairs}
        self.count = {x: np.zeros(top + 1, int) for x in pairs}
        for k in range(max(0, 3 - e), top + 1):
            n = k + e
            for x, y in m.terms(on, n, pairs).items():
                full = [tuple(x) + tuple(int(a) for a in z) for z in y]
                c = m.symmetric(full, p.rng, p.cache.setdefault(n, {}))
                f = 2 if len(x) == 2 and x[0] == x[1] else 1
                out[x][k] = f * (c * np.prod(val[y], 1)).sum()
                self.count[x][k] = int((np.abs(c) > 1e-12).sum())
        return out

    def neutral(self, q):
        m = self.m
        return all(int(q @ m.gl @ r) == 0 for r in (*m.simple["c3"], m.simple["w3"][0]))

    def pick(self, x):
        """One component: first colour index, isospin up when there is one."""
        c = self.comp[x]
        return c[min(c, key=lambda t: (t[0], -t[1]))]

    def mass(self, a, b, v, top, keep=None):
        """Matrices of the bilinear a b by number of vevs."""
        pairs, where = [], {}
        for i, x in enumerate(self.kind[a]):
            for j, y in enumerate(self.kind[b]):
                if (self.z3[x] + self.z3[y]) % 3:
                    continue
                p = self.pick(x)
                k = next(z for z in self.comp[y].values() if self.neutral(self.m.q[p] + self.m.q[z]))
                pairs.append((p, k))
                where[p, k] = (i, j)
        out = np.zeros((top + 1, len(self.kind[a]), len(self.kind[b])), complex)
        for x, z in self.value(pairs, v, top).items():
            out[(slice(None), *where[x])] = z
        return out

    def trilinear(self, a, b, c, v, top):
        """a_i b_j c_k by number of vevs, on one neutral choice of components. Q u H: (Q^1_up, u_1, H_down) and so on."""
        trip, where, m = [], {}, self.m
        for i, x in enumerate(self.kind[a]):
            for j, y in enumerate(self.kind[b]):
                for k, z in enumerate(self.kind[c]):
                    if (self.z3[x] + self.z3[y] + self.z3[z]) % 3:
                        continue
                    p = self.pick(x)
                    s = next(((p, q, r) for q in self.comp[y].values() for r in self.comp[z].values() if self.neutral(m.q[p] + m.q[q] + m.q[r])), None)
                    assert s is not None, (x, y, z)
                    trip.append(s)
                    where[s] = (i, j, k)
        out = np.zeros((top + 1, len(self.kind[a]), len(self.kind[b]), len(self.kind[c])), complex)
        for x, z in self.value(trip, v, top).items():
            out[(slice(None), *where[x])] = z
        return out

    def goldstone(self, v):
        """Directions T v of the two broken roots with hypercharge in the doublets of type L and H."""
        m, p = self.m, self.p
        out = {"L": np.zeros(len(self.kind["L"]), complex), "H": np.zeros(len(self.kind["H"]), complex)}
        at = {(int(m.mult[i]), tuple(m.q[i])): i for i in range(m.n)}
        a = m.simple["w3"][1]
        w = m.simple["w3"][0]
        for i, f in enumerate(p.cl):
            for s in (a, -a, a + w, -a - w):
                j = at.get((int(m.mult[f]), tuple(m.q[f] + s)))
                if j is None:
                    continue
                kind = int(m.idx["w3"][f][0])
                for k in ("L", "H"):
                    for n, nm in enumerate(self.kind[k]):
                        if j == self.pick(nm):
                            out[k][n] += v[i] * (1 if kind == 1 else -1)
        return out


def light(mat, tol):
    """Left and right null vectors of a mass matrix, and its singular values."""
    u, s, vh = np.linalg.svd(mat)
    r = int((s > tol * max(s.max(initial=0), 1e-300)).sum())
    return u[:, r:].conj(), vh[r:].conj().T, s
