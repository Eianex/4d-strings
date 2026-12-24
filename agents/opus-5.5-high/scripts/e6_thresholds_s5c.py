r"""One-loop string thresholds of model S5c: colour, weak SU(2), hypercharge and hidden SU(3).

Conventions (fixed before the comparison, see reports/thresholds-s5c.md). Kaplunovsky,
hep-th/9205070 with the erratum hep-th/9205068:
    16 pi^2/g_a^2(mu) = k_a 16 pi^2/g^2 + b_a log(M_s^2/mu^2) + Delta_a,
    Delta_a = int_F d^2tau/tau_2 (B_a - b_a),  b_a = -11/3 V + 2/3 F + 1/3 S,
    B_a = -2 str(Q_a^2 chi^2 q^H qbar^Hbar),  Q_a^2/k_a = (v_a.p)^2/2 with v_a a unit vector.
The full operator (v_a.p)^2/2 - 1/(8 pi tau_2) makes every B_a modular invariant by itself; its
second term is the same for all a and is the universal part. 1/alpha_i(M_s) = common + delta_i,
delta_i = (Delta_i/k_i)/(2 pi), alpha_1 = (5/3) alpha_Y.

S5c is the Z6-II orbifold of the neighbour lattice of e6_susy_shifts.neighbour_model. For g = 1, 2,
3 the lattice fixed by theta^g is I + M_g plus glue, I = theta-fixed lattice (14, 0), M_1 = 0,
M_2 = N of signature (8, 2), M_3 = the right plane 2. All charges are in I.
`Lines`    sums over I + shifts with (v.p)^2: exact, through 14 orthogonal vectors of I.
`Orbit`    the SL(2, Z) orbit of the pairs (a, b) with gcd g, as in e6_thresholds.py.
`Kernel`   g = 2: B_a(tau; z) = sum_c K_a,c(tau) Theta_(N+c)(tau; z); K does not depend on the
           moduli z, which are boosts of N. Above the cut only level-matched states enter (E1).
`checks`   Z3 standard embedding (Delta_3 - Delta_8 = 11 in hep-th/9205070) and the formula of
           Dixon, Kaplunovsky and Louis for a (2, 2) torus.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics python FILE ...
     ORB5.pkl FIELDS.pkl LOCUS.pkl CACHEDIR [--save]
"""

import itertools
import math

import numpy as np
import sympy as sp
from e6_thresholds import eta, nodes, null, theta
from scipy.linalg import expm
from scipy.special import exp1, expn

from strings4d import front_a3 as fa

PI = math.pi


def num(m):
    return np.array(sp.Matrix(m).tolist(), float)


def short(q, c, bound):
    """All integer n with (n + c) q (n + c)^T <= bound, vectorised."""
    d = len(q)
    low = np.linalg.cholesky(q)
    n, part = np.zeros((1, 0)), np.zeros(1)                   # columns j+1..d-1
    for j in range(d - 1, -1, -1):
        rest = (n + c[j + 1:]) @ low[j + 1:, j]
        rad = np.sqrt(np.maximum(bound + 1e-9 - part, 0)) / low[j, j]
        centre = -rest / low[j, j] - c[j]
        lo, hi = np.ceil(centre - rad), np.floor(centre + rad)
        size = np.maximum(hi - lo + 1, 0).astype(int)
        at = np.repeat(np.arange(len(n)), size)
        first = np.repeat(np.cumsum(size) - size, size)
        x = lo[at] + np.arange(len(at)) - first
        part = part[at] + ((x + c[j]) * low[j, j] + rest[at]) ** 2
        n = np.hstack([x[:, None], n[at]])
    return n


# ------------------------------------------------------------------ sums over the fixed lattice I
def orthogonal(basis, form, tries=60, seed=1):
    """Orthogonal vectors of the positive lattice `basis`, small product of the norms."""
    rng, best = np.random.default_rng(seed), None
    for _ in range(tries):
        left, rows = basis, []
        while left.rows:
            left = sp.Matrix(fa._lll(num(left * form * left.T)).tolist()) * left
            g = num(left * form * left.T)
            if left.rows == 1:
                rows.append(left)
                break
            top = 2
            while not len(v := short(g, np.zeros(len(g)), top)[1:]) or top < g.min():
                v = short(g, np.zeros(len(g)), top)
                v = v[abs(v).sum(1) > 0]
                if len(v):
                    break
                top += 2
            v = v[abs(v).sum(1) > 0]
            norm = np.einsum("ni,ij,nj->n", v, g, v)
            v = v[norm < norm.min() + (1e-6 if rng.random() < .8 else 2.1)]
            x = sp.Matrix([[int(t) for t in v[rng.integers(len(v))]]]) * left
            rows.append(x)
            left = null(left * form * x.T) * left
        size = math.prod(int((x * form * x.T)[0]) for x in rows)
        if best is None or size < best[0]:
            best = size, rows
    return sp.Matrix.vstack(*best[1])


class Lines:
    """sum_{p in I + u} exp(i pi tau p^2 + 2 pi i p.s) (1, (v.p)^2) for a list of shifts u."""

    def __init__(self, basis, form, vectors, frame=None):
        self.form, self.basis = form, basis
        self.frame = f = orthogonal(basis, form) if frame is None else frame
        norm = f * form * f.T
        assert norm.is_diagonal()
        self.norm = np.array([int(norm[i, i]) for i in range(f.rows)])
        self.to = form * f.T * norm.inv()                             # vector -> frame coordinates
        co = sp.Matrix(basis * self.to)
        low = co.inv()                                                # frame in the basis
        h, _, r = fa._int_row_reduce(low.tolist())
        assert r == f.rows
        reps = np.array(list(itertools.product(*(range(abs(int(h[i][i]))) for i in range(r)))),
                        dtype=np.int64)
        self.index, self.den = len(reps), int(sp.ilcm(*(sp.Rational(x).q for x in co)))
        assert self.index**2 * int((basis * form * basis.T).det()) == math.prod(
            map(int, self.norm))
        self.reps = np.mod(reps @ np.array((self.den * co).tolist(), dtype=np.int64), self.den)
        self.v = num(f * form * sp.Matrix.vstack(*vectors).T)         # line x vector

    def prepare(self, shifts, s):
        """Tables for the classes u in `shifts` (exact rows) and the characteristic s."""
        co = [sp.Matrix([list(u)]) * self.to for u in shifts]
        den = int(sp.ilcm(self.den, *(sp.Rational(x).q for c in co for x in c)))
        co = np.array([[int(x * den) for x in c] for c in co], dtype=np.int64)
        c = (self.reps[None] * (den // self.den) + co[:, None]) % den
        i = self.basis
        y = s * self.form * i.T * (i * self.form * i.T).inv()         # s modulo I
        s = y.applyfunc(lambda x: x - sp.floor(x)) * i
        phase = num(self.frame * self.form * s.T)[:, 0]
        lines = []
        for k in range(len(self.norm)):
            keys, inv = np.unique(c[:, :, k], return_inverse=True)
            lines.append((keys / den, inv.reshape(c.shape[:2]), phase[k]))
        return lines

    def __call__(self, tau, lines):
        """Array (shift, 1 + vectors)."""
        shape = lines[0][1].shape
        m0 = np.ones(shape, complex)
        nv = self.v.shape[1]
        m1, m2 = np.zeros((*shape, nv), complex), np.zeros((*shape, nv), complex)
        for (c, inv, ph), g, v in zip(lines, self.norm, self.v, strict=True):
            k = int(math.sqrt(42 / (PI * tau.imag * g))) + 2
            x = np.arange(-k, k + 1)[None] + c[:, None]
            e = np.exp(1j * PI * tau * g * x * x + 2j * PI * ph * x)
            t0, t1, t2 = ((e * x**j).sum(1)[inv] for j in range(3))
            on = np.abs(v) > 1e-12
            if on.any():
                w = v[on]
                m2[..., on] = m2[..., on] * t0[..., None] + 2 * m1[..., on] * (
                    t1[..., None] * w) + (m0 * t2)[..., None] * w**2
                m1[..., on] = m1[..., on] * t0[..., None] + (m0 * t1)[..., None] * w
            if not on.all():
                m2[..., ~on] *= t0[..., None]
                m1[..., ~on] *= t0[..., None]
            m0 = m0 * t0
        return np.concatenate([m0.sum(1)[:, None], m2.sum(1)], 1)


# ------------------------------------------------------------------ orbits of pairs (a, b)
def images(n, g):
    """[((p, q, c, e), number of twins)] for the pairs (a, b) = g (c, e) mod N, n = N / g."""
    out = []
    pairs = {(a, b) for a in range(n) for b in range(n) if math.gcd(a, b, n) == 1}
    while pairs:
        a, b = min(pairs)
        twins = {(a, b), (-a % n, -b % n)}
        pairs -= twins
        cands = [(c, e) for c in range(-n, n + 1) for e in range(-n, n + 1)
                 if (c - a) % n == 0 and (e - b) % n == 0 and math.gcd(c, e) == 1]
        c, e = min(cands, key=lambda t: (abs(complex(*t)), t))
        p, q = next((p, q) for p in range(-n - 1, n + 2) for q in range(-n - 1, n + 2)
                    if p * e - q * c == 1)
        out.append(((p, q, c, e), len(twins)))
    return out


class Orbit:
    """B(tau) of the orbit gcd(a, b, N) = g; row = (coefficient of -1/(8 pi tau_2), operators)."""

    def __init__(self, orb, g, vectors, frame=None):
        self.g, self.orb, n = g, orb, orb.N // g
        self.form = orb.gram_l - orb.gram_r
        self.traces = [(k, complex(lv.C[0])) for k, lv in orb.untwisted(g).items()]
        self.s = g * sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in orb.h]])
        lv, lat = next(iter(orb.untwisted(g).values())), orb.lats[g]
        nu = lat.basis * self.form * self.s.T
        assert all((sp.Rational(int(a), lv.D) - b).is_integer
                   for a, b in zip(lv.NU[0], nu, strict=True))
        self.lines = Lines(orb.I.basis, self.form, vectors, frame)
        self.glue(lat.basis)
        self.tab = self.lines.prepare([u for u, _ in self.classes], self.s)
        self.gammas = images(n, g)

    def glue(self, basis):
        """Classes of the lattice modulo I + M: (part in I, part in M)."""
        i, f = self.orb.I.basis, self.form
        proj = f * i.T * (i * f * i.T).inv() * i
        self.m = None
        if basis.rows == i.rows:
            self.classes = [(sp.zeros(1, i.cols), None)]
            return
        self.m = m = null(basis * f * i.T) * basis
        both = sp.Matrix.vstack(i, m)
        co = both * basis.T * (basis * basis.T).inv()
        h, _, r = fa._int_row_reduce(co.tolist())
        self.classes = []
        for n in itertools.product(*(range(abs(int(h[k][k]))) for k in range(r))):
            x = sp.Matrix([n]) * basis
            self.classes.append((x * proj, x - x * proj))
        if self.g == 3:
            q = -num(m * f * m.T)
            to = f * m.T * (m * f * m.T).inv()
            self.right = q, [np.array([float(t) for t in w * to]) for _, w in self.classes]

    def prefactor(self, tau):
        """Everything of B(0, g) except the lattice sum."""
        right = left = 0
        for (el, er, facs), c in self.traces:
            lt, rt = eta(tau) ** el, np.conj(eta(tau)) ** er
            for side, role, idx, al, be in facs:
                x = 1 / theta(al, be, tau) if role == "B" else theta(al, be, tau,
                                                                      2 if idx == 0 else 0)
                if side == "L":
                    lt = lt * x
                else:
                    rt = rt * np.conj(x)
            left, right = lt, right + c * rt
        return -2 / self.orb.N * abs(eta(tau)) ** -4 * left * right / 2

    def seed(self, tau):
        """B(0, g), classes not summed for g = 2."""
        x = self.lines(tau, self.tab)
        if self.g == 3:
            q, ws = self.right
            top = 42 / (PI * tau.imag)
            x = sum(row * np.exp(-1j * PI * tau.conjugate() * np.einsum(
                "ni,ij,nj->n", y, q, y)).sum() for row, w in zip(x, ws, strict=True)
                for y in [short(q, w, top) + w])
        elif self.g == 1:
            x = x[0]
        return self.prefactor(tau) * x

    def __call__(self, tau):
        """(B_0, full B_a): the universal term of B_a is -B_0 / (4 pi tau_2)."""
        out = 0
        for (p, q, c, e), k in self.gammas:
            j = c * tau + e
            t = (p * tau + q) / j
            t -= round(t.real)
            x = self.seed(t)
            full = (x[1:] - x[0] / (4 * PI * t.imag)) / abs(j) ** 2
            out = out + k * np.r_[x[0] * j / j.conjugate(), full]
        return out


# ------------------------------------------------------------------ the N = 2 orbit of theta^2
class Kernel:
    """K_a,c(tau) of the docstring on a grid of F, and the integral at any plane-3 modulus.

    Row 0 of K is the coefficient B_0 of the universal term; rows 1.. are the operators (v.p)^2/2
    without it. With only = True rows are differences to the first operator (harmonic, so that K
    is a vector-valued modular form and the S transformation needs no universal term)."""

    def __init__(self, orbit, grid=(8, 16, 3.), samples=8):
        self.o = o = orbit
        m, f = o.m, o.form
        self.gram = sp.Matrix(m * f * m.T)
        self.gi = self.gram.inv()
        self.det = abs(int(self.gram.det()))
        h, _, _ = fa._int_row_reduce(self.gram.tolist())
        self.h = np.array(h, dtype=np.int64)
        self.h *= np.sign(np.diag(self.h))[:, None]
        self.box = np.diag(self.h)
        self.reps = np.array(list(itertools.product(*(range(b) for b in self.box))),
                             dtype=np.int64)                          # dual coordinates
        assert len(self.reps) == self.det
        self.gf = num(self.gi)
        dual = [[int(x) for x in w * f * m.T] for _, w in o.classes]
        self.at = self.label(np.array(dual, dtype=np.int64))
        assert len(set(self.at)) == len(self.at)
        den = int(sp.ilcm(*(sp.Rational(x).q for x in self.gi)))
        gi = np.array((den * self.gi).tolist(), dtype=np.int64)
        pair = np.mod(np.array(dual) @ gi @ self.reps.T, den)
        self.pair = np.exp(-2j * PI * np.arange(den) / den)[pair]                  # glue x classes
        self.norm = np.einsum("ni,ij,nj->n", self.reps, gi, self.reps) % (2 * den) / den   # mod 2
        self.maj0 = self.gf @ num(m * (o.orb.gram_l + o.orb.gram_r) * m.T) @ self.gf
        self.cut = grid[2]
        self.nodes = list(nodes(*grid))
        self.k = [self.kernel(t) for t, _ in self.nodes]
        # coefficients k_c(n), n = -norm/2 + integer: value of each class from `samples` points
        t2 = 2.
        ks = [self.kernel(complex(j / samples, t2)) for j in range(samples)]
        self.first = np.ceil(-1 - 1e-9 + self.norm / 2) - self.norm / 2           # lowest n >= -1
        self.coef = np.array([sum(k * np.exp(-2j * PI * (self.first + r) * complex(j / samples, t2))
                                  for j, k in enumerate(ks)) / samples for r in range(3)])

    def label(self, x):
        """Index in `reps` of dual coordinates x modulo N."""
        x = np.array(x, dtype=np.int64)
        for i in range(len(self.box)):
            x = x - (x[:, i] // self.h[i, i])[:, None] * self.h[i]
        out = np.zeros(len(x), dtype=np.int64)
        for i, b in enumerate(self.box):
            out = out * b + x[:, i]
        return out

    def rows(self, tau):
        """Rows of K for B(0, 2): B_0, full operators (without 1/tau_2: added in `kernel`)."""
        x = self.o.lines(tau, self.o.tab).T
        return self.o.prefactor(tau) * x

    def kernel(self, tau):
        """(B_0; differences to operator 1; operator 1 with its universal term), per class."""
        def split(x, t2):
            one = x[1] - x[0] / (4 * PI * t2)
            return np.vstack([x[0], one, x[2:] - x[1]])
        out = np.zeros((self.rowsize, self.det), complex)
        n = self.o.orb.N // 2
        assert n == 3
        a = split(self.rows(tau), tau.imag)
        out[:, self.at] += 2 * a
        for j in (-1, 0, 1):
            t = tau + j
            x = split(self.rows(-1 / t), (-1 / t).imag) / abs(t) ** 2
            x[0] *= t / t.conjugate() * abs(t) ** 2
            weil = (-1j * t) ** 4 * (1j * t.conjugate()) / math.sqrt(self.det)
            out += 2 * weil * (x @ self.pair) * np.exp(1j * PI * j * self.norm)
        return out

    rowsize = property(lambda self: 1 + self.o.lines.v.shape[1])

    # ---------------------------------------------- a point of the moduli space
    def vectors(self, maj, bound):
        """(p^2, |p|^2, class, weight) of the vectors of N* with |p|^2 <= bound, sorted; one of
        each pair p, -p, because K_a,c = K_a,-c."""
        u = np.array(fa._lll(maj).tolist(), float)
        n = short(u @ maj @ u.T, np.zeros(len(u)), bound)
        n = np.round(n @ u).astype(np.int64)
        first = np.sign(n @ (1 + 1e-4 * np.arange(1, 11) ** 3.1))
        n, wt = n[first >= 0], np.where(first == 0, 1., 2.)[first >= 0]
        big = np.einsum("ni,ij,nj->n", n, maj, n)
        order = np.argsort(big)
        n, big, wt = n[order], big[order], wt[order]
        return np.einsum("ni,ij,nj->n", n, self.gf, n), big, self.label(n), wt

    def value(self, k, tau, vec):
        q, big, lab, wt = vec
        top = np.searchsorted(big, self.reach / tau.imag)
        w = wt[:top] * np.exp(1j * PI * tau.real * q[:top] - PI * tau.imag * big[:top])
        th = np.bincount(lab[:top], w.real, self.det) + 1j * np.bincount(lab[:top], w.imag,
                                                                        self.det)
        return k @ th

    reach = 5.2                                            # exp(-pi reach) = 8e-8 on the whole F

    def massless(self, vec, tol=1e-9):
        q, big, lab, wt = vec
        right = (big - q) / 2
        s = right < tol
        return self.states(q[s], right[s], lab[s], wt[s])[0]

    def states(self, q, right, lab, wt):
        """Coefficients of the level-matched states: their sum, the list, and its p_R^2."""
        r = np.round(-q / 2 - self.first[lab]).astype(int)
        ok = (r >= 0) & (r < 3)
        c = self.coef[r[ok], :, lab[ok]].real * wt[ok, None]
        return c.sum(0), c, right[ok]

    def integral(self, maj=None, limit=None):
        """(b, Delta) of the differences to operator 1 (rows 2..) at the majorant `maj`."""
        maj = self.maj0 if maj is None else maj
        vec = self.vectors(maj, self.reach / .8660)
        q, big, lab, wt = vec
        right = (big - q) / 2
        b = self.massless(vec)[2:]
        body = np.zeros(len(b))
        for (t, w), k in zip(self.nodes, self.k, strict=True):
            body += w * (self.value(k, t, vec)[2:].real - b)
        near = (right > 1e-9) & (right < 1.2)
        _, c, r = self.states(q[near], right[near], lab[near], wt[near])
        tail = exp1(2 * PI * self.cut * r) @ c[:, 2:]
        return b, body + tail

    def common(self, maj=None):
        """(b, Delta) of operator 1 with its universal term -1/(8 pi tau_2) (theta^2 orbit)."""
        vec = self.vectors(self.maj0 if maj is None else maj, self.reach / .8660)
        q, big, lab, wt = vec
        right = (big - q) / 2
        near = right < 1.2
        _, c, r = self.states(q[near], right[near], lab[near], wt[near])
        op, zero = c[:, 1] + c[:, 0] / (4 * PI * 2.), c[:, 0]        # `coef` was read at tau_2 = 2
        b = op[r < 1e-9].sum()
        body = sum(w * (self.value(k, t, vec)[1].real - b)
                   for (t, w), k in zip(self.nodes, self.k, strict=True))
        x = 2 * PI * self.cut * np.maximum(r, 0)
        tail = exp1(x[r > 1e-9]) @ op[r > 1e-9] - expn(2, x) @ zero / (4 * PI * self.cut)
        return b, body + tail

    def boosted(self, frame, b):
        """Majorant after the boost b (8 x 2) in the frame (rows: dual coordinates -> R^(8,2))."""
        out = expm(np.block([[np.zeros((8, 8)), b], [b.T, np.zeros((2, 2))]]))
        x = frame @ out
        return x @ x.T

    # ---------------------------------------------- large torus
    def planes(self, frame, keep, bound=6.):
        """Isotropic planes E orthogonal to `keep` (rows in the left frame) spanned by short null
        vectors of N*: [(6D coefficients b_E of the differences, covolume, basis in the frame)].

        For the volume V times larger, Delta = (pi/3) b_E V / covolume + slower terms. The vectors
        of N* orthogonal to E stay light: b_E sums the coefficients of the level-matched ones
        over (N* orthogonal to E) / (N in E)."""
        n = short(self.maj0, np.zeros(10), bound)
        x = n @ frame
        s = (abs((x[:, :8] ** 2).sum(1) - (x[:, 8:] ** 2).sum(1)) < 1e-9) & (
            abs(x[:, :8] @ keep.T).max(1) < 1e-9) & (abs(n).sum(1) > 0)
        n, x = np.round(n[s]).astype(int), x[s]
        sign = np.r_[np.ones(8), -np.ones(2)]
        ip = (x * sign) @ x.T
        out, seen = [], set()
        for i, j in zip(*np.nonzero(np.triu(abs(ip) < 1e-9, 1)), strict=True):
            if np.linalg.matrix_rank(x[[i, j]]) < 2:
                continue
            _, _, vt = np.linalg.svd(x[[i, j]])
            proj = vt[:2].T @ vt[:2]
            key = tuple(np.round(proj.ravel() * 1e4 * 2**.5).astype(int))
            if key in seen:
                continue
            seen.add(key)
            m = _orth(_orth(n[[i, j]]).tolist())
            cls, todo = {0: np.zeros(10, int)}, [np.zeros(10, int)]
            m = np.array(m.tolist(), dtype=np.int64)               # basis of N* in the plane
            while todo:
                v = todo.pop()
                for y in m:
                    k = int(self.label((v + y)[None])[0])
                    if k not in cls:
                        cls[k] = v + y
                        todo.append(v + y)
            ids, vecs = np.array(list(cls)), np.array(list(cls.values()))
            den = int(sp.ilcm(*(sp.Rational(x).q for x in self.gi)))
            perp = np.array(_orth(np.round(den * m @ self.gf)).tolist(), dtype=np.int64)
            co = np.round(np.linalg.lstsq(perp.T.astype(float), m.T, rcond=None)[0]).astype(int)
            _, u, _ = fa._int_row_reduce(co.tolist())                       # 8 x 8 unimodular
            rest = np.array(sp.Matrix(u).inv().T.tolist(), dtype=np.int64)[2:] @ perp
            g = rest @ self.gf @ rest.T
            w = np.round(short(g, np.zeros(6), 2 + 1e-6)).astype(np.int64) @ rest
            w = (w[:, None] + vecs[None]).reshape(-1, 10)
            lab = self.label(w)
            q = np.einsum("ni,ij,nj->n", w, self.gf, w)
            b = self.states(q, 0 * q, lab, np.ones(len(q)))[0][2:]
            z = m @ frame
            cov = math.sqrt(np.linalg.det(z @ z.T)) * len(ids)
            out.append((b, cov, z))
        return out


def _orth(rows):
    """Integer basis (rows) of the vectors orthogonal (Euclidean) to the integer rows."""
    return null(sp.Matrix(np.asarray(rows).tolist()).T)


def cusp(z, volume):
    """Boost (8 x 2) that makes the torus of the isotropic plane z `volume` times larger."""
    left, right = z[:, :8], z[:, 8:]
    b = left.T @ np.linalg.inv(left @ left.T) @ right
    return -math.log(volume) / 2 * b


def holomorphic(z):
    """Boost of the holomorphic modulus z in C^8 (e6_charm_s5c.boost)."""
    return np.stack([z.real, -z.imag], 1) * math.sqrt(2)


# ------------------------------------------------------------------ comparison with the couplings
def compare(d12, d32, cases=None):
    """alpha_3(M_Z) and m_S for delta_1 - delta_2 = d12 and delta_3 - delta_2 = d32: m_S from
    alpha_1 = alpha_2 at M_s, everything else as in e6_high_scale.solve (R6128). The part common to
    the three couplings is absorbed in g, so 1/alpha_2(M_s) = 8 pi/g_st^2."""
    import e6_high_scale as hs
    from scipy.optimize import brentq
    ex = ["octet 1", "octet 2", "triplet 1", "triplet 2", "(3,2) pair"]
    rg = dict(zip(ex, hs.running_masses(1e10)[[0, 0, 1, 1, 2]], strict=True))
    every = {"one mass": {}, "exotics 1/3 m_S": dict.fromkeys(ex, 1 / 3),
             "exotics 3 m_S": dict.fromkeys(ex, 3.), "exotics equal at M_s": rg,
             "exotics and gauginos equal at M_s": rg | {"gluino": 1.4, "wino": .9}}
    out = {}
    for name in cases or every:
        got = None
        xs, last = np.linspace(np.log(3e16), np.log(1e6), 40), None
        for x in xs:
            r = hs.run(math.exp(x), 1.2, every[name])
            v = None if r is None else r["d12"] - d12
            if v is None and last is not None:                        # edge of strong coupling
                lo, hi = x, last
                for _ in range(16):
                    mid = (lo + hi) / 2
                    r = hs.run(math.exp(mid), 1.2, every[name])
                    if r is not None and r["d12"] > d12:
                        x, v = mid, 1.
                        break
                    lo, hi = (mid, hi) if r is None else (lo, mid)
            if v is not None and v > 0 and last is not None:
                got = hs.run(math.exp(brentq(lambda y, n=name: hs.run(
                    math.exp(y), 1.2, every[n])["d12"] - d12, x, last, xtol=1e-3)), 1.2,
                    every[name])
            if v is None or v > 0:
                break
            last = x
        out[name] = got and {"m_S": got["m_S"], "g_st": got["g_st"], "misfit of 1/alpha_3":
                             got["d32"] - d32, "alpha_3(M_Z)": 1 / (1 / hs.A3 - got["d32"] + d32)}
    return out


def tev(d12, d32, kinds=("1 TeV", "10 TeV")):
    """The same with superpartners at 1 or 10 TeV and the mass M of the exotics fitted (R6124)."""
    import e6_charm_running as cr
    from scipy.optimize import brentq
    out = {}
    for kind in kinds:
        for loops in (1, 2):
            def point(x, kind=kind, loops=loops):
                return cr.string_point(cr.runup(cr.scenario(kind, math.exp(x)), loops))

            def gap(x):
                p = point(x)
                return math.nan if p is None else p[2][0] - p[2][1] - d12
            xs = np.log(np.logspace(10, 16.5, 27))
            v = [gap(x) for x in xs]
            i = next((i for i in range(26) if v[i] * v[i + 1] <= 0), None)
            if i is None:
                out[f"{kind}, {loops} loops"] = None
                continue
            x = brentq(gap, xs[i], xs[i + 1], xtol=1e-4)
            _, g, a = point(x)
            out[f"{kind}, {loops} loops"] = {
                "M": math.exp(x), "g_st": g,
                "alpha_3(M_Z)": 1 / (1 / .118 + a[1] - a[2] + d32)}
    return out


# ------------------------------------------------------------------ checks and main program
def fixed(orbit, cut=3., grid=(10, 20), levels=10):
    """(b, Delta) of every full operator for an orbit without moduli (g = 1, 3).

    The average over tau_1 keeps the level-matched states, of level n/6: each trace (the neutral
    one x_0 and those of the charges) is a sum of c_n exp(-4 pi tau_2 n/6). The c_n come from
    heights between 1.1 and the cut; the part above the cut is then a sum of E_1 and E_2."""
    t2 = np.linspace(1.1, cut, 2 * levels)
    x = np.array([sum(orbit(complex((k + .5) / 16, t)).real for k in range(16)) / 16 for t in t2])
    x[:, 1:] += x[:, :1] / (4 * PI * t2[:, None])
    a = 2 * PI / 3 * np.arange(levels)
    c = np.linalg.lstsq(np.exp(-np.outer(t2 - 1, a)), x, rcond=None)[0] * np.exp(a)[:, None]
    lim = c[0, 1:]
    body = sum(w * (orbit(t).real[1:] - lim) for t, w in nodes(*grid, cut))
    tail = exp1(a[1:] * cut) @ c[1:, 1:] - expn(2, a * cut) @ c[:, 0] / (4 * PI * cut)
    return lim, body + tail


def z3_check():
    """T^6/Z3, standard embedding: (b_3 - b_8, Delta_3 - Delta_8, |B_3 - B_6|)."""
    orb = fa.symmetric_model("Z3")
    form, inv = orb.gram_l - orb.gram_r, orb.ambient.inv()
    vs = []
    for x in ([1, -1], [0, 0, 0, 1, 1], [0] * 8 + [1, 1]):               # roots of SU(3), E6, E8
        v = sp.Matrix([x + [0] * (28 - len(x))]) * inv
        vs.append(v / sp.sqrt((v * form * v.T)[0]))
    b, d = fixed(Orbit(orb, 1, vs), 3.5, (10, 20))
    return b[0] - b[2], d[0] - d[2], abs(d[0] - d[1])


def torus_check(t, u, cut=3.):
    """int_F d^2tau/tau_2 (Z_(2,2) - 1) against -log(8 pi e^(1-gamma)/(3 sqrt 3) T_2 U_2
    |eta(T) eta(U)|^4) (Dixon, Kaplunovsky, Louis; the form is in hep-th/9303017)."""
    n = np.array(list(itertools.product(range(-9, 10), repeat=4)))
    m1, m2, n1, n2 = n.T
    right = abs(m2 - m1 * u + n1 * t + n2 * t * u) ** 2 / (2 * t.imag * u.imag)          # p_R^2
    spin = m1 * n1 + m2 * n2
    keep = right + abs(spin) < 14
    right, spin = right[keep], spin[keep]
    size = right / 2 + spin                                                        # p_L^2 / 2
    body = sum(w * ((np.exp(2j * PI * tau * size - 2j * PI * tau.conjugate() * right / 2)).sum()
                    .real - 1) for tau, w in nodes(12, 24, cut))
    on = (spin == 0) & (right > 1e-9)
    body += exp1(2 * PI * cut * right[on]).sum()
    want = -math.log(8 * PI * math.exp(1 - np.euler_gamma) / 27**.5 * t.imag * u.imag
                     * abs(eta(t) * eta(u)) ** 4)
    return body, want


class Model:
    """S5c: orbifold of the neighbour lattice, gauge directions, moduli and spectra."""

    NAMES = ("colour", "colour, second direction", "weak", "Y", "hidden SU(3)")

    def __init__(self, paths):
        import pickle

        import e6_charm_s5c as cc
        import e6_model_s5 as s5
        import e6_susy_shifts as ss
        import e6_top_s5c as t5
        st = ss.Start(paths[0])
        with open(paths[1], "rb") as f, open(paths[2], "rb") as g:
            data = pickle.load(f)["S5c"]
            ham = next(v[1] for k, v in pickle.load(g).items() if k[0] == "S5c")
        rational, locus = (s5.Point(st, "S5c", data, h) for h in (None, ham))
        p, models = ss.neighbour_model(st.orb, s5.CASES["S5c"][0])
        self.orb = models[0]                                     # checked: b_a of the spectrum
        self.form = self.orb.gram_l - self.orb.gram_r
        gi = sp.Matrix([[sp.Rational(round(float(x) * 720), 720) for x in r] for r in st.gi])
        base = st.orb.I.basis * p.inv()

        def root(r):
            return sp.Matrix([[round(float(x)) for x in r]]) * gi * base
        a, b = st.simple[rational.rule[1]]
        y = sp.Matrix([[round(float(x)) for x in rational.y6]]) * base
        rows = [root(a), root(a) + 2 * root(b), root(rational.rule[3]), y,
                root(s5.hidden_roots(locus)[0])]
        norm = [(v * self.form * v.T)[0] for v in rows]
        assert norm == [1, 3, 1, 60, 2]                          # k = 2, 2, 10/3 and 1
        self.v = [v / sp.sqrt(n) for v, n in zip(rows, norm, strict=True)]
        self.frame = orthogonal(self.orb.I.basis, self.form)
        self.spectrum = {k: self.beta(x, st.gi) for k, x in (("rational", rational),
                                                              ("locus", locus))}
        lat = t5.Lattice(st)
        lat.gi = np.array(st.gi, float)
        assert abs(lat.gram - num(self.form)).max() < 1e-9
        self.e, self.free, vec = cc.frame_of(lat, st, locus)
        h = locus.fields[cc.TOP[2]]
        keep = [vec(0, tuple(round(6 * x) for x in np.array(r)), [t5.Fr(0)] * 6)
                for r in [*st.roots[locus.rule[1]], locus.rule[3]]]
        self.keep = np.array([*keep, vec(h.a, h.q, h.p)])
        got = cc.four(lat, self.e, [locus.fields[i] for i in cc.FOUR["source of V"]])
        ell = (self.free.T @ (self.free @ got[1]))[:, 1]
        self.ell = np.linalg.svd((self.free @ ell)[None])[2][1:].conj() @ self.free     # l.z = 0

    @staticmethod
    def beta(point, gi):
        """b_a/k_a of colour, weak and Y from the massless spectrum."""
        colour, weak = 0., 0.
        root = np.array(point.simple[0]) @ np.linalg.inv(gi) / 2             # simple = 2 gi root
        y = weak = colour = 0.
        for x in point.fields:
            q = np.array(x.q) / 6
            colour += x.n * float(q @ gi @ root) ** 2
            weak += x.n * (x.t3 / 2) ** 2
            y += x.n * (x.y / 6) ** 2
        return [(colour - 9) / 2, (weak - 6) / 2, y * 3 / 10]

    def frame_n(self, m):
        """Dual coordinates of N -> R^(8, 2), left part in the frame of the moduli."""
        w = num((m * self.form * m.T).inv() * m)
        gr = w @ num(self.orb.gram_r) @ w.T
        u, s, _ = np.linalg.svd(gr)
        assert s[2] < 1e-9
        return np.hstack([w @ num(self.form) @ self.e.T, u[:, :2] * np.sqrt(s[:2])])


def delta(d):
    """(delta_1 - delta_2, delta_3 - delta_2) from the differences to colour of `Kernel.integral`:
    (second colour direction, weak, Y, hidden)."""
    return (d[2] - d[1]) / (2 * PI), -d[1] / (2 * PI)


CASES = ("one mass", "exotics equal at M_s")


def main(args):
    import json
    import pickle
    from pathlib import Path

    import e6_high_scale_vacuum as hv
    out = {"check: Z3 standard embedding, b_3 - b_8, Delta_3 - Delta_8, |Delta_3 - Delta_6|":
           z3_check(), "check: (2, 2) torus, integral and closed form": [
               torus_check(*x) for x in ((1.3j, 1.1j), (.2 + 2.1j, .3 + 1.2j), (4j, .5 + 1j))]}
    m = Model(args)
    orbits = {g: Orbit(m.orb, g, m.v, m.frame) for g in (1, 2, 3)}
    for g in (1, 3):
        tau, o = .23 + 1.1j, orbits[g]
        a = o(tau)
        out[f"theta^{g} orbit"] = {
            "covariance of each B_a under S, T": [
                abs(a[1:] - o(-1 / tau)[1:] / abs(tau) ** 2).max(), abs(a - o(tau + 1)).max()],
            "b_a/k_a, Delta_a/k_a": [x.tolist() for x in fixed(o)]}
    cache = [Path(args[3]) / f"kernel{i}.pkl" for i in (0, 1)]
    kernels = []
    for path, grid in zip(cache, ((10, 20, 3.5), (6, 10, 3.)), strict=True):
        if not path.exists():
            path.write_bytes(pickle.dumps(Kernel(orbits[2], grid)))
        kernels.append(pickle.loads(path.read_bytes()))
    fine, quick = kernels
    frame = m.frame_n(fine.o.m)
    assert abs(frame @ frame.T - fine.maj0).max() < 1e-9
    b1, d1 = fine.common()
    b, d = fine.integral()
    out["theta^2 orbit, rational point"] = {
        "colour b/k, Delta/k": [b1, d1],
        "differences to colour (second direction, weak, Y, hidden)": [b.tolist(), d.tolist()],
        "same, coarser grid": quick.integral()[1].tolist()}
    fix = [out[f"theta^{g} orbit"]["b_a/k_a, Delta_a/k_a"] for g in (1, 3)]
    out["b_a/k_a: partition function, spectrum"] = [
        [fix[0][0][i] + fix[1][0][i] + b1 + b[i - 1] for i in (1, 2, 3)], m.spectrum]
    out["Delta_a/k_a, rational point (colour, weak, Y)"] = [
        fix[0][1][i] + fix[1][1][i] + d1 + d[i - 1] for i in (1, 2, 3)]

    def judge(x):
        return {"delta_1 - delta_2, delta_3 - delta_2": x, "m_S": compare(*x, CASES),
                "TeV": tev(*x)}
    out["no thresholds"] = {"high scale": compare(0, 0), "TeV": tev(0, 0)}
    x0 = delta(d)
    out["RATIONAL POINT"] = judge(x0) | {"all variants": compare(*x0)}
    print(json.dumps(out, indent=1, default=float), flush=True)
    rng = np.random.default_rng(11)

    # the pairs D-d^c and H_u-L of V, one loop, random coefficients
    vac, rows = json.loads(hv.DATA.read_text()), []
    for _ in range(40):
        s = hv.split(vac, .35, 1.65, 8.7e17, rng)[2]
        r = compare(x0[0] - s[0] + s[1], x0[1] - s[2] + s[1], CASES[1:])[CASES[1]]
        rows.append([s[0] - s[1], s[2] - s[1], *((r["m_S"], r["alpha_3(M_Z)"]) if r else
                                                  (np.nan, np.nan))])
    out["with the pairs of V (matching): shifts 1-2, 3-2, m_S, alpha_3; 16, 50, 84 %"] = \
        np.nanquantile(np.array(rows), (.16, .5, .84), axis=0).tolist()

    def point(k, b):
        x = k.integral(k.boosted(frame, b))
        return x[0], x[1]
    rows = out["points of the light-Higgs locus"] = []
    for tag, basis, n in (("generic", m.free, 6), ("l.z = 0", m.ell, 6)):
        for i in range(n):
            u = (rng.normal(size=len(basis)) + 1j * rng.normal(size=len(basis))) @ basis
            u /= np.linalg.norm(u)
            for r in (.1, .2, .3):
                b, d = point(quick, holomorphic(r * u))
                rows.append({"set": tag, "direction": i, "|z|": r, "b": b[1:].tolist(),
                             "Delta/k - colour (weak, Y, hidden)": d[1:].tolist()}
                            | judge(delta(d)))
                print(rows[-1], flush=True)
    rows = out["large torus"] = []
    seen = set()
    for beta, cov, z in sorted(fine.planes(frame, m.keep), key=lambda x: x[1]):
        key = tuple((np.round(beta[1:], 4) + 0.).tolist())
        if key in seen:
            continue
        seen.add(key)
        for v in (2, 4, 6, 8, 16):
            b, d = point(quick, cusp(z, v))
            rows.append({"6D coefficients (weak, Y, hidden) - colour": key, "covolume": cov,
                         "V": v, "b": b[1:].tolist(), "Delta/k - colour": d[1:].tolist(),
                         "slope expected": (PI / 3 * beta[1:] / cov).tolist()} | judge(delta(d)))
            print(rows[-1], flush=True)
    out = json.loads(json.dumps(out, default=float), parse_float=lambda x: float(f"{float(x):.5g}"))
    if "--save" in args:
        path = Path(__file__).resolve().parents[1] / "data" / "e6_thresholds_s5c.json"
        path.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    import sys
    main(sys.argv[1:])
