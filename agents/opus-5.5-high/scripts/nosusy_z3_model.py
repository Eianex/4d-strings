# ruff: noqa: E501, E741
r"""Heterotic strings in D = 4 with a RIGHT turn of order 3 and h = (-1)^F e(p.delta): lattice, spectrum, torus sums  (task nosusy-z3).

Lambda_0: left E8 + E8 + torus, right torus + so(8) weights (V bosons, S fermions).  Torus = SU(3)^3 with 27 classes: `A` left class = right class (point SU(3)^3),
`E` (point E6): right classes with sum 0, left - right in <(1, 1, 1)>.  All planes are written in R^3 with coordinates that add up to zero.
Right side with nine letters: plane i has (r_i (1,1,1) + c)/sqrt3, c in the lattice of (2,-1,-1), (-1,2,-1); the turn is the shift (phi_i; s_i), and
T_F = sum over the letters of exp(+-i sqrt3 e_a.H) / sqrt3.
V1 = (v; phi, s) order 3, V2 = (delta; (1,0,0,0), 0) order 2.  Sector a: lambda in Lambda_0 + a.V;  kept if lambda.V_i - sum_j a_j V_j.V_i / 2 is an integer.
Conditions: 3 V1^2 even, 2 V2^2 even, V1.V2 even (then no phase is free: discrete torsion of Z3 x Z2 is trivial).
"""
import itertools

import numpy as np

S3 = np.sqrt(3)
AL = np.array([[1., -1, 0], [0, 1, -1]])                               # left A2
WL = (2 * AL[0] + AL[1]) / 3
AR = np.array([[2., -1, -1], [-1, 2, -1]]) / S3                        # right A2, turned by 30 degrees
WR = (2 * AR[0] + AR[1]) / 3
PHI = np.array([1, 1, -2]) / 3
SR = -(AR[0] + AR[1]) / 3                                              # the same in the three planes
F3 = list(itertools.product(range(3), repeat=3))
GLUE = {"A": [(c, c) for c in F3],
        "E": [(tuple((x + k) % 3 for x in c), c) for c in F3 if sum(c) % 3 == 0 for k in range(3)]}


def e8(cap=8):
    out = []
    n = int(np.sqrt(cap))
    for half in (0, .5):
        r = np.arange(-n - 1, n + 1) + half
        r = r[r * r <= cap]
        x = np.zeros((1, 0))
        for _ in range(8):
            x = np.concatenate([np.hstack([x, np.full((len(x), 1), t)]) for t in r])
            x = x[(x * x).sum(1) <= cap + 1e-9]
        out.append(x[np.round((x - half).sum(1)).astype(int) % 2 == 0])
    return np.vstack(out)


E8 = e8(6)


def short(s):
    """Shortest vector of s + E8 (norm <= 1, the covering radius); then E8 up to norm 6 reaches every vector of norm 2 of the coset."""
    while True:
        x = E8 + s
        y = x[(x * x).sum(1).argmin()]
        if y @ y > s @ s - 1e-9:
            assert s @ s < 1 + 1e-6
            return s
        s = y


def plane(b, w, c, cap):
    n = np.stack(np.meshgrid(*[np.arange(-6, 7)] * 2, indexing="ij"), -1).reshape(-1, 2)
    x = n @ b + c * w
    return x[(x * x).sum(1) <= cap + 1e-9]


def wrap(s):
    """s modulo the left A2 root lattice, short enough for the box of `plane`."""
    return s - np.round(np.linalg.lstsq(AL.T, s, rcond=None)[0]) @ AL


def shell(blocks, cap):
    """All sums of one vector of each block (list of arrays) with norm <= cap."""
    out = np.zeros((1, 0))
    for x in blocks:
        n = (out * out).sum(1)[:, None] + (x * x).sum(1)[None]
        i, j = np.nonzero(n <= cap + 1e-7)
        out = np.hstack([out[i], x[j]])
    return out


RIGHT = {}


class Model:
    def __init__(self, torus, v, delta, susy=False):
        """v, delta: 25 numbers (8 + 8 + 3 x 3)."""
        self.glue = GLUE[torus]
        assert max(np.abs(np.array(x) * 72 - np.round(np.array(x) * 72)).max() for x in (v, delta)) < 1e-4
        self.v, self.d = (np.round(np.array(x, float) * 72) / 72 for x in (v, delta))   # stored values are rounded
        self.V = np.stack([self.v, self.d])
        self.r = np.array([[0, *PHI], [1, 0, 0, 0]])
        self.s = np.array([np.tile(SR, 3), np.zeros(9)])
        self.g = self.V @ self.V.T - self.r @ self.r.T - self.s @ self.s.T
        self.susy, self.memo = susy, {}
        ok = [3 * self.g[0, 0] / 2, self.g[1, 1], self.g[0, 1] / 2]
        if susy:
            ok = ok[:1]
        if max(abs(x - round(x)) for x in ok) > 1e-6:
            raise ValueError(f"level matching {ok}")
        self.sec = [(a, b) for a in range(3) for b in range(1 if susy else 2)]

    def left(self, a, c, cap=2.):
        s = a @ self.V
        if tuple(a) not in self.memo:                                  # the E8 + E8 part does not depend on the class
            self.memo[tuple(a)] = shell([y[(y * y).sum(1) <= 2 + 1e-9] for y in (E8 + short(s[8 * i:8 * i + 8]) for i in (0, 1))], 2.)
        x = [self.memo[tuple(a)]]
        x += [plane(AL, WL, c[i], 12) + wrap(s[16 + 3 * i:19 + 3 * i]) for i in range(3)]
        return shell([y[(y * y).sum(1) <= cap + 1e-9] for y in x], cap)

    def right(self, a, c, cap, fermions):
        k = tuple(a), c, cap, fermions
        if k in RIGHT:
            return RIGHT[k]
        s, t = a @ self.s, a @ self.r
        x = [plane(AR, WR, c[i], 8) + s[3 * i:3 * i + 3] for i in range(3)]
        n = np.array(list(itertools.product(np.arange(-2, 3) + (.5 if fermions else 0), repeat=4)))
        n = n[np.round((n - (.5 if fermions else 0)).sum(1)).astype(int) % 2 == (0 if fermions else 1)] + t
        RIGHT[k] = shell([n, *x], cap)                                 # the right side is the same for all models
        return RIGHT[k]

    def states(self, cap, fermions, rcap):
        """[(sector, left vectors, right vectors)] with p^2 <= cap, R^2 <= rcap; every pair of the entry is kept by the projections and has p^2 - R^2 = cap - rcap."""
        L, R, A = [], [], []
        for a in self.sec:
            for cl, cr in self.glue:
                x, y = self.left(np.array(a), cl, cap), self.right(np.array(a), cr, rcap, fermions)
                if not (len(x) and len(y)):
                    continue
                k = np.abs((x * x).sum(1)[:, None] - (y * y).sum(1)[None] - cap + rcap) < 1e-6
                for i in range(1 if self.susy else 2):
                    p = (x @ self.V[i])[:, None] - (y[:, :4] @ self.r[i] + y[:, 4:] @ self.s[i])[None] - np.dot(a, self.g[i]) / 2
                    k &= np.abs(p - np.round(p)) < 1e-6
                i, j = np.nonzero(k)
                L.append(x[i])
                R.append(y[j])
                A.append(np.tile(a, (len(i), 1)))
        return np.vstack(A), np.vstack(L), np.vstack(R)

    def massless(self):
        """gauge roots, scalars (sector, q, R), fermions (sector, q, R); tachyon count."""
        a, q, r = self.states(2., False, 1.)
        full = np.abs((q * q).sum(1) - 2) < 1e-6
        gauge = full & (np.abs(r[:, 0]) > .5)
        roots = np.unique(np.round(q[gauge], 6), axis=0)
        sc = full & (np.abs(r[:, 0]) < .5)
        f, p, w = self.states(2., True, 1.)
        k = np.abs((p * p).sum(1) - 2) < 1e-6
        low = (q * q).sum(1) < 2 - 1e-6                                # p^2 = 1 + R^2 with R^2 < 1
        osc = [self.states(0., x, 1.) for x in (False, True)]          # one left oscillator, p = 0
        ob, of = (24 * len(x[0]) for x in osc)
        return {"roots": roots, "sc": (a[sc], q[sc], r[sc]), "fe": (f[k], p[k], w[k]), "tachyons": int(low.sum()), "osc": osc,
                "n": int(full.sum()) + ob - int(k.sum()) - of, "neutral": (ob - 48, of)}


def fix(v, delta):
    """delta + lattice vector of E8 + E8 with v.delta even."""
    v, delta = np.array(v, float), np.array(delta, float)
    x = v @ delta
    root = E8[(E8 * E8).sum(1) < 2.1]
    c = [np.zeros(8), *root]
    for i, j in itertools.product(range(len(c)), range(len(c))):
        y = x + v[:8] @ c[i] + v[8:16] @ c[j]
        if abs(y / 2 - round(y / 2)) < 1e-6:
            return delta + np.r_[c[i], c[j], np.zeros(9)]
    raise ValueError("v.delta")


def lift(R):
    """Three exponentials of the vertex in the ghost picture 0: R - sign sqrt3 e_a; each has weight 1/3."""
    out = []
    for i in range(3):
        x = R[1 + i] * np.ones(3) / S3 + R[4 + 3 * i:7 + 3 * i]
        for a in range(3):
            if abs(x[a]) > 1e-6:
                assert abs(abs(x[a]) - 1 / S3) < 1e-6, x
                y = x.copy()
                y[a] -= np.sign(x[a]) * S3
                w = R.copy()
                w[1 + i] = y.sum() / S3
                w[4 + 3 * i:7 + 3 * i] = y - y.mean()
                out.append(w)
    assert len(out) == 3 and all(abs(w @ w - 2) < 1e-6 for w in out)
    return np.array(out)


if __name__ == "__main__":
    z8 = [0.] * 8
    u = [1 / 3, 1 / 3, -2 / 3, *[0.] * 5]
    d = [1., *[0.] * 7, 1., *[0.] * 7, *[0.] * 9]
    for name, tor, v in (("torus", "A", None), ("A (1,1,-2)", "A", [*u, *z8, *[0.] * 9]), ("E (1,1,-2)", "E", [*u, *z8, *[0.] * 9]),
                         ("A 2nd", "A", [1 / 3, 1 / 3, *[0.] * 6, 2 / 3, *[0.] * 7, *[0.] * 9]), ("A 3rd", "A", [*u, *u[:3], *u[:3], 0, 0, *[0.] * 9])):
        for susy in (True, False):
            if v is None:
                continue
            m = Model(tor, v, fix(v, d), susy).massless()
            print(name, "SUSY" if susy else "", "roots", len(m["roots"]), "scalars", len(m["sc"][0]), "fermions", len(m["fe"][0]), "N_b - N_f", m["n"], "p = 0 scalars, fermions", m["neutral"], "tachyons", m["tachyons"], flush=True)
