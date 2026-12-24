# ruff: noqa: E501
r"""Spectra of (22, 6) orbifolds by Z6 x Z3, right rotations written as shifts (task a2cubed-check). Own code.

Definition. Gamma = union over glue classes of (left class, right class). Left: a2cubed_check_left.py.
Right: planes A2 + A2 + A2 (E6 is a glued version). theta = nu e(h.p) times a right rotation, phi = e(s.p)
times a right rotation; the lift of nu times the right rotation is trivial on the vectors it fixes.

Method. A right rotation by 1/3 of one A2 plane is conjugate, inside SU(3), to the shift V = (a1 + a2)/3; the
rotation by 1/2 (charge conjugation) to the swap a1 <-> a2 times the shift (a1 + a2)/4. In that basis
only one involution N = (nu, swaps) is left; everything else is a shift W = (h; V, r), r the angles on
the bosonised right fermions (vector + spinor of D4, light-cone gauge). With U_g the shift of g,
X the vector with N^2 = e(X.P), Lorentzian products (left minus right) and D = L0 - Lbar0:
  g even, h any     : e(U_h.(P - U_g/2)), P in Gamma + U_g (h odd: only P with N P = P)
  g odd,  h even    : e(U_h.(P - U_g/2)), P in proj(Gamma) + U_g, sqrt(2^(reversed) / det I) copies
  g odd,  h odd     : e((U_h - U_g).(P - U_g/2)) e(D)
times constants c(g, h), SOLVED from covariance of the 324 pairs under S and T, c(g, 1) = 0 and
additivity in each sector; what is left free is the discrete torsion. Nothing is fitted to a spectrum.
"""

import itertools
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np
from a2cubed_check_left import A2, EPS, closest, echelon

U = 432  # units of the charge vectors
G18 = [(a, b) for a in range(6) for b in range(3)]
W1 = np.array([2, 1]) / 3
DEN = 72


def a2cubed_right():
    """Planes with charge conjugation, V in units of a1 + a2, r; allowed classes for each left label."""
    t, s, q = Fr(1, 3), Fr(1, 6), Fr(1, 4)
    return {
        "swap": (1, 1, 0),
        "V": ((q - t, q - t, t), (t, -t, Fr(0))),
        "r": ((Fr(0), s, s, -t), (Fr(0), t, -t, Fr(0))),
        "glue": {c: [c] for c in itertools.product(range(3), repeat=3)},
    }


def e6_right():
    """Right E6 = A2^3 with glue (1, 1, 1); twist Z3 and the rotation (0, 1/3, -1/3)."""
    t = Fr(1, 3)
    return {
        "swap": (0, 0, 0),
        "V": ((t, t, t), (Fr(0), t, -t)),
        "r": ((Fr(0), t, t, -2 * t), (Fr(0), Fr(0), t, -t)),
        "glue": {
            (j,): [tuple(int(x) for x in (np.array([0, j, -j]) + k) % 3) for k in range(3)]
            for j in range(3)
        },
    }


def ints(x, tol=1e-4):
    y = np.round(np.asarray(x))
    assert np.abs(y - x).max(initial=0) < tol, "not in the expected units"
    return y.astype(np.int64)


def add(g, h):
    return (g[0] + h[0]) % 6, (g[1] + h[1]) % 3


class Model:
    """R: rows r_i of L*, orthogonal mod 1, norm 2/3 or 4/3 mod 2, that read off the glue class."""

    def __init__(self, left, right, R, h, s, torsion=0):
        self.lat, self.right, self.R = left, right, np.array(R, float)
        self.sw = np.array(right["swap"], bool)
        self.nr = int(self.sw.sum())
        g = 3 * left.ip(self.R, self.R)
        self.qs = ints(np.diag(g)) % 6  # 2 or 4
        assert set(self.qs) <= {2, 4}
        off = (g - np.diag(np.diag(g))) / 3
        assert np.abs(off - np.round(off)).max() < EPS
        self.sig = np.eye(6)
        for i in np.flatnonzero(self.sw):
            self.sig[2 * i : 2 * i + 2, 2 * i : 2 * i + 2] = [[0, 1], [1, 0]]
        self.gr = np.kron(np.eye(3), A2)
        self.gammas()
        self.find_x()
        self.met = np.zeros((32, 32))  # 22 left, 6 right bosons, 4 right fermions
        self.met[:22, :22] = left.gram
        self.met[22:28, 22:28] = -self.gr
        self.met[28:, 28:] = -np.eye(4)
        self.W = []
        for i, a in enumerate((h, s)):
            v = [float(x) for x in right["V"][i] for _ in range(2)]
            self.W.append(
                np.concatenate([np.array(a, float), v, [float(x) for x in right["r"][i]]])
            )
            w = self.W[-1]
            assert np.abs(w[:28] @ self.nn28 - w[:28]).max() < EPS, "shift not invariant"
        self.X = np.concatenate([self.chi, np.repeat(np.where(self.sw, 0.5, 0.0), 2), np.zeros(4)])
        for y in (6 * self.W[0] + 3 * self.X, 3 * self.W[1]):
            assert self.in_gamma(y[:28]), "wrong order"
            assert ints(y[28:]).sum() % 2 == 0
        d = 2.0 ** (left.n + self.nr) / self.detG
        self.d = round(d**0.5)
        assert abs(self.d**2 - d) < 1e-9, d
        self.solve(torsion)

    def gammas(self):
        """Basis of Gamma as (p_L, p_R), its fixed sublattice and its projection."""
        gens = []
        for p, lb in zip(self.lat.Ls, self.label(self.lat.Ls), strict=True):
            c = self.right["glue"][lb][0]
            gens.append(np.concatenate([p, *(x * W1 for x in c)]))
        for c in self.right["glue"][(0,) * len(self.R)]:
            gens.append(np.concatenate([np.zeros(22), *(x * W1 for x in c)]))
        gens += [np.concatenate([np.zeros(22), x]) for x in np.eye(6)]
        b = echelon(ints(12 * np.array(gens))).astype(float) / 12
        met = np.zeros((28, 28))
        met[:22, :22], met[22:, 22:] = self.lat.gram, -self.gr
        g = b @ met @ b.T
        assert len(b) == 28 and np.abs(g - np.round(g)).max() < EPS
        assert not (np.round(np.diag(g)) % 2).any() and abs(abs(np.linalg.det(g)) - 1) < 1e-3
        self.G, self.metb, self.Ginv = b, met, np.linalg.inv(b)
        nn = np.zeros((28, 28))
        nn[:22, :22], nn[22:, 22:] = self.lat.nu, self.sig
        t = b @ nn @ self.Ginv
        assert np.abs(t - np.round(t)).max() < EPS, "N does not preserve Gamma"
        self.nn28 = nn
        self.M = echelon(ints(24 * b @ (np.eye(28) + nn) / 2)).astype(float) / 24
        gm = self.M @ met @ self.M.T
        self.IG = np.linalg.inv(gm) @ self.M  # dual of the projection = fixed sublattice
        assert all(self.in_gamma(x) for x in self.IG)
        self.detG = abs(round(1 / np.linalg.det(gm)))

    def in_gamma(self, x):
        c = np.asarray(x) @ self.Ginv
        return bool(np.abs(c - np.round(c)).max() < EPS)

    def label(self, p, keep=None):
        """Glue label c with p = sum c_i r_i mod L (`keep`: only these components)."""
        k = list(range(len(self.R))) if keep is None else keep
        x = ints(3 * self.lat.ip(p, self.R[k])) * np.where(self.qs[k] == 2, -1, 1)
        return [tuple(int(t) for t in r) for r in x % 3]

    def find_x(self):
        """chi in I/2 with P.NP/2 = chi.p_L - (a1 + a2)/2 . p_R mod 1 on Gamma."""
        q = np.einsum("ni,ij,nj->n", self.G @ self.nn28, self.metb, self.G) / 2
        q = q + self.G[:, 22:] @ self.gr @ np.repeat(np.where(self.sw, 0.5, 0.0), 2)
        t = ints(2 * q)
        a = ints(self.lat.ip(self.G[:, :22], self.lat.I)) % 2
        rows = np.hstack([a, t[:, None] % 2])
        piv, r = [], 0
        for c in range(a.shape[1]):
            k = [i for i in range(r, len(rows)) if rows[i, c]]
            if not k:
                continue
            rows[[r, k[0]]] = rows[[k[0], r]]
            for i in range(len(rows)):
                if i != r and rows[i, c]:
                    rows[i] ^= rows[r]
            piv.append(c)
            r += 1
        assert not rows[r:, -1].any(), "N^2 is not a shift"
        z = np.zeros(a.shape[1])
        z[piv] = rows[:r, -1]
        self.chi = z @ self.lat.I / 2

    # ------------------------------------------------------------ phases
    def shift(self, g):
        return g[0] * self.W[0] + g[1] * self.W[1] + (g[0] // 2) * self.X

    def delta_l(self, g, p, osc=0.0):
        """L0 - Lbar0 of states with total momenta p (rows of 32) and left oscillator number osc."""
        e = np.einsum("ni,ij,nj->n", p, self.met, p) / 2 + osc - 0.5
        return e + ((self.lat.n - self.nr) / 16 if g[0] % 2 else 0)

    def base(self, g, h, p, osc=0.0):
        ug, uh = self.shift(g), self.shift(h)
        x = p - ug / 2
        if g[0] % 2 and h[0] % 2:
            return x @ self.met @ (uh - ug) + self.delta_l(g, p, osc)
        return x @ self.met @ uh

    def samples(self, g, h):
        """Momenta of the sector g on which h has a trace (a basis, sums; vector and spinor)."""
        b = self.M if g[0] % 2 else (self.IG if h[0] % 2 else self.G)
        v = [(1, 0, 0, 0), (0, -1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
        v += [(0.5,) * 4, (0.5, -0.5, -0.5, 0.5), (0.5, 0.5, -0.5, -0.5)]
        rows = [*b, *(b[1:] + b[:-1]), *(b[2:] - b[:-2])]
        k = [np.concatenate([x, v[i % 7]]) for i, x in enumerate(rows)]
        k += [np.concatenate([np.zeros(28), x]) for x in v]
        return np.array(k) + self.shift(g)

    @staticmethod
    def const(x):
        """The common value mod 1 of an array, as a fraction."""
        y = x - x[0]
        assert np.abs(y - np.round(y)).max() < 1e-5, "phases do not match"
        f = Fr(float(x[0])).limit_denominator(5184) % 1
        assert abs((float(x[0]) - float(f) + 0.5) % 1 - 0.5) < 1e-6
        return f

    def solve(self, torsion):
        """The constants c(g, h) as exact fractions; asserts closure, positivity and additivity."""
        pairs = [(g, h) for g in G18 for h in G18]
        edges = defaultdict(list)

        def link(a, b, k):
            edges[a].append((b, k))
            edges[b].append((a, -k))

        for g, h in pairs:
            p = self.samples(g, h)
            hg = add(g, h)
            link(
                (g, h),
                (g, hg),
                self.const(self.base(g, h, p) + self.delta_l(g, p) - self.base(g, hg, p)),
            )
            if not (g[0] % 2 and h[0] % 2):  # S on the pairs (odd, odd) follows from these
                gi = (-g[0] % 6, -g[1] % 3)
                p = self.samples(h, gi)
                f = -(p - self.shift(h) / 2) @ self.met @ self.shift(g)
                link((g, h), (h, gi), self.const(f - self.base(h, gi, p)))
        pot, orbit, n = {}, {}, 0
        for start in pairs:
            if start in pot:
                continue
            pot[start], orbit[start] = Fr(0), n
            todo = [start]
            for a in todo:
                for b, k in edges[a]:
                    if b not in pot:
                        pot[b], orbit[b] = (pot[a] + k) % 1, n
                        todo.append(b)
            n += 1
        for a in pairs:
            for b, k in edges[a]:
                assert (pot[a] + k - pot[b]).denominator == 1, ("modular closure fails", a, b)
        val = {}
        for g in G18:  # c(g, 1) = 0: positive degeneracies
            v = -pot[g, (0, 0)] % 1
            assert val.setdefault(orbit[g, (0, 0)], v) == v, "degeneracy not positive"
        eqs = set()
        for g in G18:
            for a in G18:
                for b in G18:
                    if a[0] % 2:
                        continue
                    c = add(a, b)
                    p = self.samples(g, b)
                    k = self.const(self.base(g, a, p) + self.base(g, b, p) - self.base(g, c, p))
                    k += pot[g, a] + pot[g, b] - pot[g, c]
                    co = Counter()
                    for x, sg in ((a, 1), (b, 1), (c, -1)):
                        o = orbit[g, x]
                        if o in val:
                            k += sg * val[o]
                        else:
                            co[o] += sg
                    co = tuple(sorted((o, m) for o, m in co.items() if m))
                    eqs.add((co, k % 1))
        assert all(k == 0 for c, k in eqs if not c), "phases not additive on cyclic pairs"
        assert all((k * DEN).denominator == 1 for _, k in eqs)
        free = sorted(set(range(n)) - set(val))
        sols = [{}]
        for i, o in enumerate(free):
            done = set(free[: i + 1])
            use = [(c, k) for c, k in eqs if {x for x, _ in c} <= done and o in dict(c)]
            sols = [
                t
                for s in sols
                for t in ({**s, o: Fr(v, DEN)} for v in range(DEN))
                if all((sum(m * t[x] for x, m in c) + k).denominator == 1 for c, k in use)
            ]
            assert len(sols) < 6000
        self.info = {"orbits of pairs": n, "free orbits": len(free), "torsions": len(sols)}
        assert len(sols) == 3, self.info
        t = {**val, **sols[torsion]}
        self.c = {x: float((pot[x] + t[orbit[x]]) % 1) for x in pairs}

    # ------------------------------------------------------------ states
    def fermion_momenta(self, u, bound):
        """r in (vector or spinor of D4) + u with r^2 <= bound."""
        out = []
        for half in (0.0, 0.5):
            ax = [
                np.arange(np.ceil(-(bound**0.5) - 1 - a - half), bound**0.5 + 2 - a - half)
                for a in u
            ]
            k = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 4)
            r = k + half + u
            ok = (r * r).sum(1) <= bound + EPS
            par = (np.round(k.sum(1)) % 2) == (0 if half else 1)  # spinor: even number of -1/2
            out.append(r[ok & par])
        return np.vstack(out)

    def planes(self, g, bound):
        """For each plane the (class, vector) with norm <= bound (class None if projected)."""
        u, out = self.shift(g)[22:28], []
        for i in range(3):
            a = u[2 * i : 2 * i + 2]
            if g[0] % 2 and self.sw[i]:
                m = np.arange(-30, 31) / 2 + a[0]
                out.append([(None, np.array([x, x])) for x in m if 2 * x * x <= bound + EPS])
            else:
                out.append([(c, x) for c in range(3) for x in closest(A2, a + c * W1, bound)])
        return out

    def right_states(self, g, energy):
        """(class triple, P_R, r) with right-moving energy `energy` (0: massless). Right oscillators
        cost at least 1/2 above a state of energy > -1/2, so they never appear for energy <= 0."""
        size = 2 * energy + 1 - (self.nr / 8 if g[0] % 2 else 0)
        fer = self.fermion_momenta(self.shift(g)[28:], size)
        assert not len(fer) or (fer * fer).sum(1).min() > 1e-3
        out = []
        for t in itertools.product(*self.planes(g, size)):
            pr = np.concatenate([x[1] for x in t])
            e = pr @ self.gr @ pr
            out += [(tuple(x[0] for x in t), pr, r) for r in fer if abs(e + r @ r - size) < 1e-5]
        return out

    def sector(self, g, energy=0.0):
        """({(charge in units 1/U, 6 r): number}, the same for one space-time left oscillator)."""
        lat, u, odd = self.lat, self.shift(g), g[0] % 2
        rs = self.right_states(g, energy)
        top = 2 * (energy + 1) - (lat.n / 8 if odd else 0)
        if not rs or top < -EPS:
            return {}, {}
        pl = lat.projected(u[:22], top) if odd else lat.dual(u[:22], top)
        nrm = np.einsum("ni,ij,nj->n", pl, lat.gram, pl)
        lev = (top - nrm) / 2
        f = 2 if odd else 1
        ok = np.abs(f * lev - np.round(f * lev)) < 1e-5
        pl, lev = pl[ok], np.round(f * lev[ok]) / f
        assert lev.max(initial=0) <= 1
        keep = [2] if odd and self.nr else None
        groups = defaultdict(list)
        for i, x in enumerate(self.label(pl - u[:22], keep) if len(pl) else []):
            groups[x].append(i)
        fixed = np.abs(pl @ lat.nu - pl).max(1) < EPS if len(pl) else np.zeros(0)
        q = ints(pl @ lat.proj * U, 1e-3)
        acc, grav = defaultdict(complex), defaultdict(complex)
        n, r0 = lat.n, lat.r
        for t, pr, r in rs:
            rkey = tuple(ints(6 * r).tolist())
            fr = np.abs(pr @ self.sig - pr).max() < EPS
            if keep:
                labels = [(t[2],)]
            else:
                labels = [lb for lb, cs in self.right["glue"].items() if t in cs]
            for idx in (groups[lb] for lb in labels if lb in groups):
                p = np.hstack([pl[idx], np.tile(np.concatenate([pr, r]), (len(idx), 1))])
                lv = lev[idx]
                one = lv == 1
                if odd:
                    w = self.d * np.where(lv == 0, 1, np.where(one, n * (n + 1) // 2 + r0, n))
                    w = {0: w, 1: w}
                    ws = {0: 2 * self.d * one, 1: 2 * self.d * one}
                else:
                    fx = fixed[idx] * fr
                    w = {0: np.where(one, 22, 1), 1: np.where(one, r0 - n, 1) * fx}
                    ws = {0: 2 * one, 1: 2 * one * fx}
                tot, spt = np.zeros(len(idx), complex), np.zeros(len(idx), complex)
                for h in G18:
                    ph = np.exp(2j * np.pi * (self.base(g, h, p, lv) + self.c[g, h])) / 18
                    tot += ph * w[h[0] % 2]
                    spt += ph * ws[h[0] % 2]
                for i, a, b in zip(idx, tot, spt, strict=True):
                    acc[tuple(q[i].tolist()), rkey] += a
                    grav[tuple(q[i].tolist()), rkey] += b
        return self.whole(acc, g), self.whole(grav, g)

    @staticmethod
    def whole(acc, g):
        out = {}
        for k, v in acc.items():
            m = round(v.real)
            assert abs(v - m) < 1e-4 and m >= 0, ("bad multiplicity", g, v)
            if m:
                out[k] = m
        return out

    def spectrum(self):
        """{g: (states, states with a space-time left oscillator)}, massless."""
        return {g: self.sector(g) for g in G18}

    def tachyons(self):
        """[(sector, right energy, number of physical states)] for all negative right energies."""
        found = []
        for g in G18:
            zero = 1 - (self.nr / 8 if g[0] % 2 else 0)
            f = self.fermion_momenta(self.shift(g)[28:], zero)
            es = {round(float(x @ x), 6) for x in f}
            ps = [{round(float(x[1] @ A2 @ x[1]), 6) for x in p} for p in self.planes(g, zero)]
            en = {round((sum(t) - zero) / 2, 5) for t in itertools.product(es, *ps)}
            for e in sorted(x for x in en if x < -1e-4):
                e = float(Fr(e).limit_denominator(144))
                found.append((g, round(e, 5), sum(self.sector(g, e)[0].values())))
        return found
