"""Massless states of the Z6-I models without supersymmetry with every label of the free fields
(task z6i-yukawa-orders).

A state of the sector theta^a h^k (h = (-1)^F e(p.delta)) has
    q   left charge in I (18 columns: exchanged sum | block 2 | block 3), orthonormal,
    P   right momentum of E6 at level 1 in the Cartan t' where the twist is the shift v'
        (e6_z6i_right), P in E6 + c omega + a v', c = class of the left part in L*/L,
    r   H-momentum N + a v + k w, v = (0, 1/6, 1/6, -1/3), w = (1, 0, 0, 0).
Massless: r^2 + P^2 = 1; left x^2 = 2 (a even), q^2 = 1 (a odd: the 8 reversed directions give 1/2).
Projections: h; theta with the two signs of a pair (x, sigma x), a sign + for a fixed x, and in the
sectors with a odd the sign fixed by theta^a h^k = e(L0 - L0bar) = 1.
Left out: states without any charge (q = 0), counted by hand in `neutral`.
Checks: `check` against the exact engine (states of e6_z6i_su4.py) and against e6_z6i_nosusy.net.
"""

import itertools

import e6_next_class as nc
import e6_z6i_index as zi
import e6_z6i_nosusy as ns
import e6_z6i_right as rr
import e6_z6i_scan as sc
import numpy as np

EPS = 1e-5
V = np.array([0, 1 / 6, 1 / 6, -1 / 3])
W = np.array([1., 0, 0, 0])
_CACHE = {}


def right(case="A"):
    if "R" not in _CACHE:
        w = np.array(nc.model(case).action(1).tolist(), float)[24:, 24:]
        _CACHE["R"] = rr.Right(w, (1 / 6, 1 / 6, 1 / 3))
    return _CACHE["R"]


def near(x):
    return np.abs(x - np.round(x)) < EPS


def right_states(a, k, norm=1.):
    """(r, P, class) with r^2 + P^2 = norm, all spin structures."""
    key = a, k, norm
    if key not in _CACHE:
        R, out = right(), []
        g = R.simple @ R.simple.T
        om = rr.omega(R)
        box = np.array(list(itertools.product(range(-2, 3), repeat=4)), float)
        ns_ = box[box.sum(1) % 2 == 1]
        rs = box - .5
        rs = rs[rs.sum(1) % 2 == 0]
        r = np.vstack([ns_, rs]) + a * V + k * W
        # (-1)^F h-shift by w: r^2 is only used below the bound
        r = r[(r**2).sum(1) < norm + EPS]
        from verify_610_hamiltonian import short
        for c in range(3):
            x = c * om + a * R.v
            p = short(g, x @ np.linalg.inv(R.simple), norm + EPS) @ R.simple
            n = (r**2).sum(1)[:, None] + (p**2).sum(1)[None]
            i, j = np.nonzero(np.abs(n - norm) < EPS)
            out.append((r[i], p[j], np.full(len(i), c)))
        _CACHE[key] = tuple(np.concatenate(t) for t in zip(*out, strict=True))
    return _CACHE[key]


def glue(case):
    """Invariant vector g of L* with x.g = c / 3 mod 1 on the class c."""
    if ("glue", case) not in _CACHE:
        m = nc.model(case)
        x = np.array(m.coords.tolist(), float)
        om = np.array([float(t) for t in nc.ne.OMEGA1])

        def cls(p):
            return next(c for c in range(3) if near(p - c * om).all())
        c = np.array([cls(p) for p in x[:, 24:]])
        g = x[np.flatnonzero(c)[0], :24] * c.max()          # class c, then c^2 = 1
        s = np.array(m.action(1).tolist(), float)[:24, :24]
        g = 2 * (g + g @ s)                                   # class 4 = 1, invariant
        n = 3 * x[:, :24] @ sc.G24 @ g
        assert near(n).all()
        k = next(k for k in (1, 2) if ((k * np.round(n) - c) % 3 == 0).all())
        _CACHE["glue", case] = k * g
    return _CACHE["glue", case]


class Model:
    """`states`: dict with arrays a, k, q, P, r (all sectors, both CPT halves)."""

    def __init__(self, row, susy=False):
        self.row, self.susy = row, susy                       # susy: the parent without h
        h, d = (np.array(row[x]) / 216 for x in ("216 h", "216 delta"))
        self.h, self.delta = h, d
        self.even = np.array(row.get("216 even", [0] * 24)) / 216    # extra even shift, order m
        if self.even.any():
            from e6_z6i_odd import Model as Net
            self.net = Net(row["case"], h, d, row["eps"], self.even, row["m"])
        else:
            self.net = ns.NoSusy(row["case"], h, d, row["eps"])
        self.hh, self.hd = h @ sc.G24 @ h, h @ sc.G24 @ d
        self.ff = d @ sc.G24 @ d
        self.g = glue(row["case"])
        parts = [self.sector(a, k) for a in range(4) for k in range(1 if susy else 2)]
        for t in [t for t in parts if len(t["a"]) and t["a"][0] in (1, 2)]:
            parts.append({"a": 6 - t["a"], "k": t["k"], "q": -t["q"], "P": -t["P"], "r": -t["r"]})
        self.s = {x: np.concatenate([t[x] for t in parts]) for x in ("a", "k", "q", "P", "r")}

    def left(self, a, k, target=None):
        """(q, x.h, x.delta, fixed, class) of the left points."""
        q18, _, fx, xd, s = self.net.points(a, k, target)
        x = s.reshape(-1, 24)                                  # invariant part
        hh = x @ sc.G24 @ self.h
        x0 = x - a * self.h - k * self.delta
        if self.even.any():                                    # the class is that of the old L*
            x0 = x0 - self.net.j[:, None] * self.even
        c = 3 * x0 @ sc.G24 @ self.g
        assert near(c).all()
        q = np.round(sc.euclid(q18), 7) + 0.
        return q, hh, xd, fx, np.round(c).astype(int) % 3

    def sector(self, a, k, norm=1.):
        R, eps = right(), self.row["eps"]
        q, hh, xd, fx, cl = self.left(a, k, norm if a % 2 else 1 + norm)
        r, P, cr = right_states(a, k, norm)
        out = []
        for c in range(3):
            i, j = np.flatnonzero(cl == c), np.flatnonzero(cr == c)
            if not len(i) or not len(j):
                continue
            ph = xd[i][:, None] - (r[j] @ W)[None] - k * (self.ff - 1) / 2 + a * eps / 2
            ok = near(ph) | self.susy
            t = (hh[i] - k * self.hd)[:, None] - (r[j] @ V + P[j] @ R.v)[None] + k * eps / 2
            t = t - a * (self.hh - V @ V - R.v @ R.v) / 2
            if a in (0, 2):                                     # theta^2 h^k = 1 is automatic
                ok &= near(2 * t)
                ok &= near(t) | ~fx[i][:, None]
            elif a == 3:
                ok &= near(2 * t)
            x, y = np.nonzero(ok)
            out.append((q[i[x]], P[j[y]], r[j[y]]))
        if not out:
            out = [(np.zeros((0, 18)), np.zeros((0, 6)), np.zeros((0, 4)))]
        q, P, r = (np.concatenate(t) for t in zip(*out, strict=True))
        # a pair x, sigma x gives one q twice in the list of points: keep one state per label
        if a in (0, 2):
            _, on = np.unique(np.round(np.hstack([q, P, r]), 4), axis=0, return_index=True)
            q, P, r = q[on], P[on], r[on]
        if norm == 1:
            on = np.abs(q).max(1) > EPS
            q, P, r = q[on], P[on], r[on]
        return {"a": np.full(len(q), a), "k": np.full(len(q), k), "q": q, "P": P, "r": r}

    def tachyons(self):
        """{(a, k, r^2 + P^2): states} below the massless level, all sectors (a = 4, 5 are
        conjugate to 2, 1)."""
        out = {}
        for a in range(4):
            for k in (0, 1):
                for x in low_norms(a, k):
                    n = len(self.sector(a, k, x)["a"])
                    if n:
                        out[a, k, round(x, 4)] = n
        return out


def low_norms(a, k):
    """Values of r^2 + P^2 < 1 on the right side of the sector (a, k)."""
    if ("low", a, k) not in _CACHE:
        from verify_610_hamiltonian import short
        R = right()
        box = np.array(list(itertools.product(range(-2, 3), repeat=4)), float)
        half = box - .5
        r = np.vstack([box[box.sum(1) % 2 == 1], half[half.sum(1) % 2 == 0]]) + a * V + k * W
        n = (r**2).sum(1)
        x = (np.arange(3)[:, None] * rr.omega(R) + a * R.v) @ np.linalg.inv(R.simple)
        g = R.simple @ R.simple.T
        p = np.concatenate([(((short(g, y, 1.) @ R.simple))**2).sum(1) for y in x])
        t = np.unique(np.round(np.add.outer(np.unique(np.round(n[n < 1], 7)), np.unique(
            np.round(p, 7))), 6))
        _CACHE["low", a, k] = [float(y) for y in t if y < 1 - EPS]
    return _CACHE["low", a, k]
