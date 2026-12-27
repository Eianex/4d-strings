"""One-loop vacuum energy of the non-supersymmetric models of e6_no_susy_orbits.py.

    V = -(M^4/2) I,   I = int_F d^2 tau/tau_2^2  Z(tau),   Z = tau_2^-1 |eta|^-4 (sum of sectors),
where M = M_s/(2 pi) with alpha' M_s^2 = 1, and Z = (N_b - N_f)/tau_2 + ... at large tau_2: eqs.
(2.1), (2.2) and (2.8) of arXiv:1502.03087. `so16` integrates the ten-dimensional SO(16) x SO(16)
string with the same convention: I = -725.967, where that paper quotes Lambda = -I = 725.

Einstein frame: k_a g_a^2 = g^2 = 4 kappa^2 alpha'^-1 with m^2 = 4 h/alpha', so M_s = g M_P/2
(M_P reduced) and V_E = V (M_P^2 alpha' g^2/4)^2 = v g^4 M_P^4/16 with v = V/M_s^4.

Each Z(theta^a h^al, theta^b h^be) is written as a representative with a = 0 and b | 6 evaluated at
gamma tau. There the lattice sum has a single term Theta_L[mu, nu] on the lattice L fixed by
theta^b. At the rational point L contains an orthogonal sum of planar lattices with finite index
(`planes`), so Theta is a finite sum over glue classes of products of planar theta functions,
without truncation in q.

Run (3 min for the toral data, kept in DIR, then 10 min):
PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_vacuum_energy.py [INDEX] [--cache DIR]
"""

import argparse
import itertools
import json
import math

import numpy as np
import sympy as sp
from scipy.special import expn

from strings4d import front_a3 as fa

# ------------------------------------------------------------------ frames of planar lattices

def kernel(m):
    """Integer basis (rows) of {n : n.m = 0}."""
    den = sp.ilcm(*(sp.Rational(x).q for x in m))
    _, u, r = fa._int_row_reduce((den * m).tolist())
    return sp.Matrix(u[r:])


def planes(gram, top=12):
    """Mutually orthogonal pairs (a, b), a^2 = b^2 = -2 a.b, or single vectors.

    Rows in the given basis; greedy by length, so that the index of the frame stays small."""
    n, out = gram.rows, []
    basis = sp.eye(n)
    while basis.rows:
        g = basis * gram * basis.T
        red = sp.Matrix(fa._lll(np.array(g.tolist(), float)).tolist())
        basis = red * basis
        g = np.array((basis * gram * basis.T).tolist(), int)
        found = None
        for norm in range(2, top + 1, 2):
            v = np.array(fa._short_shifted(g.astype(float), np.zeros(len(g)), norm + .1))
            v = v.reshape(-1, len(g)).astype(int)
            v = v[np.einsum("ni,ij,nj->n", v, g, v) == norm]
            if not len(v):
                continue
            ip = v @ g @ v.T
            hit = np.argwhere(2 * ip == -norm)
            if len(hit):
                found = v[hit[0]]
                break
            if len(g) == 1:
                found = v[:1]
                break
        if found is None:
            v = np.array(fa._short_shifted(g.astype(float), np.zeros(len(g)), min(np.diag(g)) + .1))
            v = v.reshape(-1, len(g)).astype(int)
            found = v[np.abs(v).sum(1) > 0][:1]
        rows = sp.Matrix(found.tolist()) * basis
        out.append(rows)
        if rows.rows == basis.rows:
            break
        basis = kernel(basis * gram * rows.T) * basis
    return out


class Frame:
    """Orthogonal planar decomposition of a Lat at the rational point."""

    def __init__(self, lat):
        self.lat, blocks = lat, []
        for keep, kill in ((lat.GL, lat.GR), (lat.GR, lat.GL)):
            k = kernel(kill)
            if k.rows:
                blocks += [(p * k, keep is lat.GR) for p in planes(k * keep * k.T)]
        g = lat.GL - lat.GR
        low = sp.Matrix.vstack(*(b for b, _ in blocks))
        assert low.rows == lat.r
        h, _, r = fa._int_row_reduce(low.tolist())
        diag = [abs(int(h[i][i])) for i in range(r)]
        self.index = math.prod(diag)
        self.reps = np.array(list(itertools.product(*map(range, diag))), dtype=np.int64)
        self.blocks = []
        for b, right in blocks:
            gb = b * g * b.T
            conv = g * b.T * gb.inv()                      # L coordinates -> block coordinates
            self.blocks.append((np.array((-gb if right else gb).tolist(), float), right,
                                np.array(conv.tolist(), float),
                                np.array(b.tolist(), float)))

    def theta(self, mu, nu, tau):
        """sum_p exp(i pi tau p_L^2 - i pi taubar p_R^2 + 2 pi i p.nu), p in L + mu.

        mu in coordinates of L, nu in dual coordinates (nu.b_i)."""
        return self.terms(mu, nu, tau).sum()

    def terms(self, mu, nu, tau):
        """The contribution of each glue class."""
        total, cache = np.ones(len(self.reps), complex), self.__dict__.setdefault("cache", {})
        for i, (gram, right, conv, b) in enumerate(self.blocks):
            if (i, mu.tobytes()) not in cache:
                c = (self.reps + mu) @ conv
                c = np.round(c - np.floor(c + 1e-9), 9)
                key, inv = np.unique(c, axis=0, return_inverse=True)
                exact = np.round(key * 20736) / 20736               # denominators 2^a 3^b
                assert abs(exact - key).max() < 1e-8
                cache[i, mu.tobytes()] = exact, inv
            key, inv = cache[i, mu.tobytes()]
            s = b @ nu
            t = -np.conj(tau) if right else tau
            low = np.linalg.eigvalsh(gram)[0]
            m = int(math.sqrt(90 / (math.pi * t.imag * low))) + 2
            n = np.array(list(itertools.product(range(-m - 1, m + 1), repeat=len(gram))), float)
            x = n[None] + key[:, None]
            quad = np.einsum("kni,ij,knj->kn", x, gram, x)
            total *= np.exp(1j * np.pi * t * quad + 2j * np.pi * (x @ s)).sum(1)[inv.ravel()]
        return total


# ------------------------------------------------------------------ partition function

def theta1d(a, b, tau):
    n = np.arange(-60, 61) + float(a)
    return np.exp(1j * np.pi * tau * n**2 + 2j * np.pi * n * float(b)).sum()


def eta(tau):
    q = np.exp(2j * np.pi * tau)
    return np.exp(1j * np.pi * tau / 12) * np.prod(1 - q ** np.arange(1, 400))


def act(word, tau):
    """Point where the representative is evaluated: Z.word(tau) = Z(word applied)."""
    for op in reversed(word):
        tau = tau + 1 if op == "T" else -1 / tau
    return tau


class Vacuum:
    """All pairs of a Split: {pair: (representative, word)} and the frames."""

    def __init__(self, split):
        self.split = split
        orb = split.orb
        self.frames = {d: Frame(lat) for d, lat in orb.lats.items()}
        self.frame_of = {id(lat): self.frames[d] for d, lat in orb.lats.items()}
        self.table, self.data = {}, {}
        reps = [(0, al, b, be) for b in (0, 1, 2, 3) for al in (0, 1) for be in (0, 1)]
        for rep in sorted(reps, key=lambda x: (x[1], x[2])):
            if rep in self.table or rep == (0, 0, 0, 0):
                continue
            self.data[rep] = split.Z(*rep)
            assert all(len(v.C) == 1 for v in self.data[rep].values())
            todo = [rep]
            self.table[rep] = (rep, "")
            for a, al, b, be in todo:
                word = self.table[a, al, b, be][1]
                for op, x in (("T", (a, al, (a + b) % 6, (al + be) % 2)),
                              ("S", (b, be, -a % 6, -al % 2))):
                    if x not in self.table:
                        self.table[x] = (rep, word + op)
                        todo.append(x)
        assert len(self.table) == 143

    def value(self, rep, tau):
        out, cache = 0, {}
        e = eta(tau)
        for (el, er, facs), lv in self.data[rep].items():
            key = (id(lv.lat), lv.MU.tobytes(), lv.NU.tobytes())
            if key not in cache:
                cache[key] = self.frame_of[id(lv.lat)].theta(lv.MU[0] / lv.D, lv.NU[0] / lv.D, tau)
            x = lv.C[0] * cache[key] * e**el * np.conj(e) ** er
            for side, role, _, a, b in facs:
                t = theta1d(a, b, tau)
                t = np.conj(t) if side == "R" else t
                x = x / t if role == "B" else x * t
            out += x
        return out / (abs(e) ** 4 * tau.imag)

    def total(self, tau):
        """Z(tau) of the model."""
        return sum(self.value(rep, act(w, tau)) for rep, w in self.table.values()) / 12


def gauss(n, a, b):
    x, w = np.polynomial.legendre.leggauss(n)
    return (b - a) / 2 * x + (a + b) / 2, (b - a) / 2 * w


def degeneracies(total, ys, top=5, n1=12):
    """{j: bosons - fermions with alpha' m^2 = 4 j/6}, from the constant mode in tau_1.

    At the rational point p_R^2 is a multiple of 1/3, so all the levels are multiples of 1/6."""
    ys = np.asarray(ys)
    g = np.array([np.mean([total(complex((k + .5) / n1, y)).real for k in range(n1)]) * y
                  for y in ys])
    j = np.arange(-3, top + 1)
    err = 1e-13 * np.exp(2 * np.pi * ys) + 1e6 * np.exp(-4 * np.pi * ys * (top + 1) / 6)
    a = np.exp(-4 * np.pi * np.outer(ys, j / 6)) / err[:, None]
    scale = a.max(0)
    f = np.linalg.lstsq(a / scale, g / err, rcond=1e-13)[0] / scale
    return dict(zip(j.tolist(), f.tolist(), strict=True))


def integral(total, deg, nx=8, ny=12, cut=2.5):
    """(I, tail). Gauss-Legendre up to cut; beyond it sum_j n_j E_3(4 pi cut j/6)/cut^2."""
    inner = 0.
    for x, wx in zip(*gauss(nx, 0., .5), strict=True):
        for y, wy in zip(*gauss(ny, math.sqrt(1 - x * x), cut), strict=True):
            inner += 2 * wx * wy * total(complex(x, y)).real / y**2          # Z(-taubar) = Z*
    if any(abs(n) > 1e-3 for j, n in deg.items() if j < 0):
        raise ValueError("tachyon")
    tail = sum(n * expn(3, 4 * np.pi * cut * j / 6) for j, n in deg.items() if j >= 0) / cut**2
    return inner + tail, tail


def so16(tau):
    """Z of the ten-dimensional SO(16) x SO(16) heterotic string."""
    def chars(n, t):
        a, b, c = theta1d(0, 0, t) ** n, theta1d(0, .5, t) ** n, theta1d(.5, 0, t) ** n
        return (a + b) / 2, (a - b) / 2, c / 2
    big, small = chars(8, tau), [np.conj(x) for x in chars(4, tau)]
    (o, v, s), (ro, rv, rs) = big, small
    z = rv * (o * o + s * s) - 2 * rs * o * s + 2 * ro * v * s - rs * (v * v + s * s)
    return z / eta(tau) ** 24 / np.conj(eta(tau)) ** 12 / tau.imag**4


def net_massless(states):
    """N_b - N_f from the eight sectors; 4 = graviton (2), dilaton, axion."""
    n = 4
    for (a, _), st in states.items():
        for (_, _, r), m in st.items():
            n += (1 if a in (0, 3) else 2) * m * (1 if r[0].denominator == 1 else -1)
    return n


def model(index, cache=None):
    """Vacuum of a stored model of orbit 5."""
    import e6_no_susy as ns
    import e6_no_susy_orbits as no
    raw = {m["index"]: m for m in json.loads(no.DATA.read_text())["models"]}[index]
    return Vacuum(ns.Split(no.setup(5, cache)["orb"], raw["d"], raw["eps"]))


def report(index, cache=None):
    ys = np.arange(1.5, 3.3, .2)
    ten = [integral(so16, {0: 0}, 12, 20, c)[0] - 2112 / (5 * c**5) for c in (3., 4.)]
    print("SO(16) x SO(16), D = 10: I =", ten)
    vac = model(index, cache)
    z = .137 + 1.21j
    print("without h: |Z| =", abs(sum(vac.value(r, act(w, z)) for p, (r, w) in vac.table.items()
                                      if p[1] == p[3] == 0) / 6))
    print("modular invariance:", abs(vac.total(z + 1) - vac.total(z)),
          abs(vac.total(-1 / z) - vac.total(z)))
    deg = degeneracies(vac.total, ys)
    print("N_b - N_f for alpha' m^2 = 4 j/6:", {j: round(n, 4) for j, n in deg.items()})
    for nx, ny, cut in ((6, 9, 2.), (8, 12, 2.), (8, 12, 2.5), (10, 15, 3.)):
        val, tail = integral(vac.total, deg, nx, ny, cut)
        print(f"nodes {nx} x {ny}, cut {cut}: I = {val:.6f} (tail {tail:.6f}), "
              f"V/M_s^4 = {-val / (2 * (2 * np.pi) ** 4):.7f}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("index", type=int, nargs="?", default=610)
    ap.add_argument("--cache", help="directory for the toral data of the orbifold (3 min)")
    args = ap.parse_args()
    report(args.index, args.cache)
