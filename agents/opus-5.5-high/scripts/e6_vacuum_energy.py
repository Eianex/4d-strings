"""One-loop vacuum energy of the non-supersymmetric models of e6_no_susy_orbits.py.

    V = -(M^4/2) I,   I = int_F d^2 tau/tau_2^2  Z(tau),   Z = tau_2^-1 |eta|^-4 (sum of sectors),
where M = M_s/(2 pi) with alpha' M_s^2 = 1, and Z = (N_b - N_f)/tau_2 + ... at large tau_2.

Each Z(theta^a h^al, theta^b h^be) is written as a representative with a = 0 and b | 6 evaluated at
gamma tau. There the lattice sum has a single term Theta_L[mu, nu] on the lattice L fixed by
theta^b. At the rational point L contains an orthogonal sum of planar lattices with finite index
(`planes`), so Theta is a finite sum over glue classes of products of planar theta functions, without
truncation in q.
"""

import itertools
import math
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

from strings4d import front_a3 as fa


# ------------------------------------------------------------------ frames of planar lattices

def kernel(m):
    """Integer basis (rows) of {n : n.m = 0}."""
    den = sp.ilcm(*(sp.Rational(x).q for x in m))
    _, u, r = fa._int_row_reduce((den * m).tolist())
    return sp.Matrix(u[r:])


def planes(gram, top=12):
    """Mutually orthogonal pairs (a, b), a^2 = b^2 = -2 a.b, or single vectors, in a definite lattice.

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
        total = np.ones(len(self.reps), complex)
        for gram, right, conv, b in self.blocks:
            c = (self.reps + mu) @ conv
            c = np.round(c - np.floor(c + 1e-9), 9)
            key, inv = np.unique(c, axis=0, return_inverse=True)
            s = b @ nu
            t = -np.conj(tau) if right else tau
            low = np.linalg.eigvalsh(gram)[0]
            m = int(math.sqrt(40 / (math.pi * t.imag * low))) + 2
            n = np.array(list(itertools.product(range(-m - 1, m + 1), repeat=len(gram))), float)
            x = n[None] + key[:, None]
            quad = np.einsum("kni,ij,knj->kn", x, gram, x)
            total *= np.exp(1j * np.pi * t * quad + 2j * np.pi * (x @ s)).sum(1)[inv.ravel()]
        return total.sum()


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


def integral(vac, massless, nx=8, ny=12, cut=3.):
    """(I, contribution of tau_2 > cut) with Gauss-Legendre up to cut.

    Beyond the cut the massless states give massless/(2 cut^2) and the rest is a single exponential
    fitted at cut - 0.5 and cut."""
    def gauss(n, a, b):
        x, w = np.polynomial.legendre.leggauss(n)
        return (b - a) / 2 * x + (a + b) / 2, (b - a) / 2 * w
    total = 0.
    for x, wx in zip(*gauss(nx, 0., .5), strict=True):
        for y, wy in zip(*gauss(ny, math.sqrt(1 - x * x), cut), strict=True):
            total += 2 * wx * wy * vac.total(complex(x, y)).real / y**2      # Z(-taubar) = Z*

    def rest(y):
        return np.mean([vac.total(complex((k + .5) / 16, y)).real for k in range(8)]) * y - massless
    r1, r0 = rest(cut - .5), rest(cut)
    tail = massless / (2 * cut**2)
    if abs(r0) > 1e-9 and r1 / r0 > 1:
        rate = 2 * math.log(r1 / r0)
        y = cut + (np.arange(4000) + .5) * .005
        tail += (r0 * np.exp(-rate * (y - cut)) / y**3).sum() * .005
    return total + tail, tail


def net_massless(states):
    """N_b - N_f of all the massless states, with the gravity multiplet, from the eight sectors."""
    n = 4
    for (a, _), st in states.items():
        for (_, _, r), m in st.items():
            n += (1 if a in (0, 3) else 2) * m * (1 if r[0].denominator == 1 else -1)
    return n
