"""Points of model 610 with N_b = N_f: independent check, exact vacuum energy and stability.

Notation of e6_susy_boundary.py (K, w_i, t, alpha, m(q), n = N_b - N_f, alpha' m^2 = 2 y_n^2 for the
gravitino, V = -(M_s^4/2 (2 pi)^4) I).

`Levels`    The multiplicities of all the levels, as Fourier coefficients of F_c(tau, sigma) with
            tau and sigma = -conj(tau) independent. The old least-squares fit has errors of
            order 10 in some classes above the massless level; here they are integers to 1e-4 for
            the levels used. (8 min, kept in DIR/levels610.pkl)
`strip`     V near the boundary as an exact sum over 5D states of mass M: for a net number N of
            states with Wilson-line phase a = alpha.q
              V = -(N M^2 m^2/2 pi^4) sum_(k odd > 0) cos(pi k a) f(pi k M/m)/k^3, m = gravitino,
              f(z) = (1 + 3/z + 3/z^2) e^-z,  and -(93 zeta(5)/64 pi^6) N C(a) m^4 for M = 0.
            Valid for y_n^2 < 1/16; no integration.
`domain`    the same number from the fundamental domain with the exact levels above the cut.
`point`     --check: spectrum with the Hamiltonian enumeration of verify_610_hamiltonian.py and
            exact charges, anomalies and electric charges with one colour orientation.
`hessian`   --saddle: second derivatives of V in alpha and t. Both are given by the same matrix
            H = sum m(q) S(alpha.q) q (x) q, S(a) = sum_(k odd) cos(pi k a)/k^3 with S(0) = 1 after
            normalisation, V_t being a third of V_alpha.
`maxima`    --maxima: a minimum of V at leading order is a maximum of
            n(t, alpha) = 44 + sum m(q) C(alpha.q) over real alpha with H >= 0. For every face of
            the chamber and every type of m, local maxima with SU(3)_c x SU(2)_w unbroken.
`beta`      --beta: massless 5D multiplets and N = 2 beta coefficients b/k of the SM couplings.
Without options: V at the stored point from the data file, and the trace bound.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/\
e6_no_scale_points.py [--cache DIR] [--check] [--saddle] [--maxima] [--beta] [--domain POT.pkl]
(DIR as in e6_region_610.py; POT = potential with other nodes, for example fine610.pkl)
"""

import argparse
import itertools
import json
import math
import pickle
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.special import expn, zeta

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_no_scale_points.json"
BEST, PI = "0124567", math.pi
CORE = {"01467": 400, "014567": 160}                # faces with a type that needs a grid
UNIT = -1 / (2 * (2 * PI) ** 4)
ODD = np.arange(1, 2001, 2)


def series(a, power):
    """sum_(k odd) cos(pi k a)/k^power, normalised to 1 at a = 0: C for 5, S for 3."""
    a = np.atleast_1d(np.asarray(a, float))
    w = 1. / ODD**power
    return (np.cos(PI * np.outer(a, ODD)) * w).sum(1) / w.sum()


def strip(tower, y2):
    """V/M_s^4 at y_n^2 = y2 from rows (alpha' M^2/4, net number, alpha.q)."""
    e, n, a = np.asarray(tower, float).T
    m2, light, out = 2 * y2, e < 1e-9, 0.
    out -= 93 * zeta(5) / (64 * PI**6) * m2**2 * (n[light] * series(a[light], 5)).sum()
    mass, n, a = 2 * np.sqrt(e[~light]), n[~light], a[~light]
    for k in ODD:
        z = PI * k * mass / math.sqrt(m2)
        if z.min(initial=99) > 80:
            break
        f = (1 + 3 / z + 3 / z**2) * np.exp(-z)
        out -= (n * mass**2 * np.cos(PI * k * a) * f).sum() * m2 / (2 * PI**4 * k**3)
    return float(out)


def trace_bound(total):
    """Lower bound of n at any point with H >= 0 when all the charged q have the same length.

    Tr H >= 0 gives sum m S >= 0, so n = 44 + sum m C >= 44 - max|S - C| sum|m| (sum over all q
    except the roots of SU(3)_c x SU(2)_w, where S = C = 1)."""
    a = np.linspace(0, 1, 2001)
    return 44 - abs(series(a, 3) - series(a, 5)).max() * 1.0001 * total


# ------------------------------------------------------------------ exact multiplicities

class Levels:
    ENERGY = np.arange(-3, 13) / 6

    def __init__(self, cache):
        path = Path(cache) / "levels610.pkl"
        if not path.exists():
            path.write_bytes(pickle.dumps(self._compute(cache)))
        self.table, self.error = pickle.loads(path.read_bytes())

    def _compute(self, cache, y=.8, nt=10, ns=48):
        import e6_vacuum_energy as ve
        import e6_vacuum_moduli as vm
        self.ve, self.mod = ve, vm.Moduli(ve.model(610, cache))
        norm, f = self.mod.norm, []
        s1, t1 = 6 * (np.arange(ns) + .5) / ns - 3, (np.arange(nt) + .5) / nt - .5
        for s in s1:
            k = round(s / 2)                                       # F(tau + 1, sigma - 1) known
            pts = [(t + k + 1j * y, s - k + 1j * y) for t in t1]
            f.append(self.kernel(pts) * np.exp(1j * PI * norm * k)[:, None])
        f, table, error = np.array(f), {}, {}
        right = np.exp(-2j * PI * np.outer(self.ENERGY, s1)) / ns
        g = np.einsum("sct,es->cte", f, right) * np.exp(2 * PI * self.ENERGY * y)
        for off in (-6, -4, -2, 0, 2, 4, 6):
            x, table[off] = norm + off, np.zeros((len(norm), len(self.ENERGY)))
            for j, e in enumerate(self.ENERGY):
                h = e - x / 2                                      # left energy
                on = h > -1 - 1e-6
                c = (g[:, :, j] * np.exp(-2j * PI * np.outer(h, t1))).sum(1) / nt
                c = (c * np.exp(2 * PI * h * y))[on]
                table[off][on, j] = np.round(c.real)
                error[off, j] = float(abs(c - np.round(c.real)).max(initial=0))
        return table, error

    def kernel(self, pts):
        """tau_2 F_c at pairs (tau, sigma); Moduli.kernel with the two variables separated."""
        m, out = self.mod, np.zeros((len(self.mod.order), len(pts)), complex)
        for pair in m.moving:
            rep, word = m.vac.table[pair]
            v = np.array([self._seed(rep, *self._act(word, *p)) for p in pts]).T
            for k, op in enumerate(word):
                if op == "T":
                    v = v * m.t[:, None]
                else:
                    ts = [self._act(word[k + 1:], *p) for p in pts]
                    v = m.s @ v * np.array([(-1j * t) ** 4 * (-1j * s) * (-t * s) for t, s in ts])
            out += v / 12
        return out

    @staticmethod
    def _act(word, t, s):
        for op in reversed(word):
            t, s = (t + 1, s - 1) if op == "T" else (-1 / t, -1 / s)
        return t, s

    def _seed(self, rep, t, s):
        ve, m, out, cache = self.ve, self.mod, 0, {}
        e, eb = ve.eta(t), ve.eta(s)
        for (el, er, facs), lv in m.vac.data[rep].items():
            key = lv.NU.tobytes()
            if key not in cache:
                frame, cls, part, inn = m.splits[id(lv.lat)]
                nu = lv.NU[0] / lv.D
                w = self._terms(frame, nu, t, s) * np.exp(2j * PI * (part @ np.round(inn @ nu)))
                cache[key] = (np.bincount(cls, w.real, len(m.order))
                              + 1j * np.bincount(cls, w.imag, len(m.order)))
            x = lv.C[0] * e**el * eb**er
            for side, role, _, a, b in facs:
                th = ve.theta1d(a, -b, s) if side == "R" else ve.theta1d(a, b, t)
                x = x / th if role == "B" else x * th
            out = out + x * cache[key]
        return out / (e * eb) ** 2

    @staticmethod
    def _terms(frame, nu, t, s):
        total, cache = np.ones(len(frame.reps), complex), frame.__dict__.setdefault("cosets", {})
        for i, (gram, right, conv, b) in enumerate(frame.blocks):
            if i not in cache:
                c = frame.reps @ conv
                key, inv = np.unique(np.round(c - np.floor(c + 1e-9), 9), axis=0,
                                     return_inverse=True)
                cache[i] = np.round(key * 20736) / 20736, inv.ravel()
            (key, inv), z = cache[i], s if right else t
            size = int(math.sqrt(90 / (PI * z.imag * np.linalg.eigvalsh(gram)[0]))) + 2
            n = np.array(list(itertools.product(range(-size - 1, size + 1), repeat=len(gram))),
                         float)
            x = n[None] + key[:, None]
            total *= np.exp(1j * PI * z * np.einsum("kni,ij,knj->kn", x, gram, x)
                            + 2j * PI * (x @ (b @ nu))).sum(1)[inv]
        return total


# ------------------------------------------------------------------ points near the boundary

class Points:
    def __init__(self, cache):
        import e6_susy_boundary as sb
        import e6_vacuum_moduli as vm
        self.sb, self.vm, self.cache = sb, vm, cache
        path = Path(cache) / "bulk.pkl"                            # 6 GB for a moment
        if not path.exists():
            path.write_bytes(pickle.dumps(sb.Bulk(vm.potential(610, cache))))
        self.bulk, self.lev = pickle.loads(path.read_bytes()), Levels(cache)
        self.zeros = json.loads(sb.DATA.read_text())["zeros"]
        self.null = self.bulk.cusp.n @ self.bulk.gi

    def rows(self, name, y2=.05):
        """Plane of the stored zero, moved to y_n^2 = y2."""
        w = np.array([[float(Fr(x)) for x in r] for r in self.zeros[name]["plane"]])
        return np.array([w[0] - (1 / y2 - 20) / 2 * self.null, w[1]])

    def coordinates(self, name):
        """(unit t, alpha), pairings with the w_i."""
        a, t = (self.bulk.base @ x for x in self.rows(name))
        assert abs(a[8] - 1) < 1e-9 and abs(t[8]) < 1e-9
        return t[:8] / math.sqrt(-t[:8] @ np.linalg.inv(self.bulk.ci) @ t[:8]), a[:8]

    def tower(self, t, alpha, top=1.55):
        """All the 5D states with alpha' M^2/4 <= top: rows (alpha' M^2/4, number, alpha.q)."""
        ci, mod, out = self.bulk.ci, self.bulk.pot.mod, []
        q = self.vm.short(ci / 2 + np.outer(t, t), 4 * top + 3)
        c, y2 = mod.classes(q @ self.bulk.lift), (q @ t) ** 2 / 2
        s, a = np.einsum("ni,ij,nj->n", q, ci, q) / 2, q @ alpha
        for off, f in self.lev.table.items():
            on = abs(s - mod.norm[c] - off) < 1e-6
            for j, e in enumerate(self.lev.ENERGY):
                k = np.flatnonzero(on & (e + y2 / 2 < top + 1e-9))
                n = f[c[k], j]
                out.append(np.c_[e + y2[k] / 2, n, a[k]][n != 0])
        return np.concatenate(out)

    def domain(self, pot, name, y2, bound=10.):
        """V/M_s^4 from the fundamental domain cut at pot.cut."""
        mod = self.bulk.pot.mod
        x, y, c = mod.vectors(self.bulk.cusp.plane(self.rows(name, y2)), bound)
        x2, y2 = (x**2).sum(1), (y**2).sum(1)
        by = np.argsort(x2 + y2)
        x2, y2, c, out = x2[by], y2[by], c[by], 0.
        for k, (t, w) in enumerate(pot.nodes):
            n = np.searchsorted(x2 + y2, 3 + (bound - 3) * .87 / t.imag)
            z = pot.f_nodes[c[:n], k] * np.exp(1j * PI * t.real * (x2 - y2)[:n])
            out += w * (np.exp(-PI * t.imag * (x2 + y2)[:n]) * z.real).sum()
        s = x2 - y2 - mod.norm[c]
        for off, f in self.lev.table.items():
            hit = np.flatnonzero(abs(s - off) < 1e-6)
            for j, m in enumerate(self.lev.ENERGY):
                e = m + y2[hit] / 2
                on = e < 1.4
                out += (f[c[hit[on]], j] * expn(3, 4 * PI * np.maximum(e[on], 0) * pot.cut)
                        ).sum() / pot.cut**2
        return out * UNIT

    def charged(self, t, alpha):
        """(components of the q orthogonal to t, m(q), alpha.q, frame, q^2)."""
        b = self.bulk
        q = b.orthogonal(t)
        low = np.linalg.cholesky(b.ci + 2 * np.outer(t, t))
        return (q @ low, b.m[b.label(q)].astype(float), q @ alpha, low,
                np.einsum("ni,ij,nj->n", q, b.ci, q))


def hessian(pts, name=BEST, y2=1 / 40, h=.02):
    """[(eigenvalue of H, part in the SM root space, V_alpha, V_t)], derivatives of V/M_s^4 in the
    canonical boosts (kinetic term M_P^2 (dk)^2/2)."""
    t, al = pts.coordinates(name)
    q, m, a, low, _ = pts.charged(t, al)
    w, u = np.linalg.eigh((q * (m * series(a, 3))[:, None]).T @ q)
    sm = np.linalg.svd((pts.bulk.sm @ low).T)[0][:, :3]
    td, out = np.linalg.solve(low, t), []

    def energy(da, dt):
        d = np.linalg.norm(dt)
        new = t if d == 0 else math.cosh(d) * t + math.sinh(d) * (low @ dt / d)
        return strip(pts.tower(new, al + low @ da / math.sqrt(2 * y2), .85), y2)
    zero = np.zeros(8)
    for j in range(8):
        v = u[:, j]
        if abs(v @ td) > .5:                                       # t itself: nothing to vary
            continue
        va, vt = ((energy(*x) + energy(*(-z for z in x)) - 2 * energy(zero, zero)) / h**2
                  for x in ((h * v, zero), (zero, h * v)))
        out.append((float(w[j]), float(((sm.T @ v) ** 2).sum()), va, vt))
    return out


def ascents(pts, name=BEST, starts=40):
    """Where the unstable directions lead: {(final n, lowest eigenvalue of H, SM kept): number}."""
    from scipy.optimize import minimize
    rng, (t, al) = np.random.default_rng(0), pts.coordinates(name)
    q, m, a0, low, _ = pts.charged(t, al)
    k, out = ODD[:200], Counter()

    def f(x):
        ph = PI * np.outer(a0 + q @ x, k)
        z = (1. / ODD**5).sum()
        return (-44 - (m * (np.cos(ph) / k**5).sum(1)).sum() / z,
                q.T @ (m * (PI * np.sin(ph) / k**4).sum(1)) / z)
    for _ in range(starts):
        r = minimize(f, .03 * rng.normal(size=8), jac=True, method="BFGS", options={"gtol": 1e-7})
        s = series(a0 + q @ r.x, 3)
        move = pts.bulk.sm @ low @ r.x
        out[round(-float(r.fun), 2),
            round(float(np.linalg.eigvalsh((q * (m * s)[:, None]).T @ q)[0]), 2) + 0.,
            bool(abs(move - 2 * np.round(move / 2)).max() < 1e-3)] += 1
    return dict(out)


# ------------------------------------------------------------------ all the maxima of n

def types(states):
    """{face: (state numbers, roots data)}: one state per set of invariants of |m| and the SM."""
    import e6_susy_boundary as sb
    b, x, out = states.bulk, states.all, {}
    for size in range(3, 8):
        for face in itertools.combinations(range(8), size):
            if np.linalg.eigvalsh(b.cartan[np.ix_(face, face)])[0] < 1e-9:
                continue
            q, norm, comp = sb.roots_of(b, face)
            half = np.array([tuple(v) > tuple(-v) for v in q])
            q, norm, comp = q[half], norm[half], comp[half]
            lab, inside = b.label(q), np.zeros(768, bool)
            inside[lab[norm > 1.9]] = True
            sel = np.flatnonzero(inside[x[:, 1:]].all(1))
            if not len(sel):
                continue
            key = np.c_[np.abs(states.sign[x[sel, 0]][:, lab]), x[sel, 1:]]
            sel = sel[np.unique(key, axis=0, return_index=True)[1]]
            m, n = np.abs(states.sign[x[sel, 0]][:, lab]).astype(float), len(sel)
            v = comp[np.array([(lab[None] == x[sel, j][:, None]).argmax(1) for j in (1, 2, 3)]).T]
            colour = np.einsum("nji,njk->nik", v[:, :2], v[:, :2])
            weak = np.einsum("ni,nj->nij", v[:, 2], v[:, 2])
            qq = np.einsum("ni,nj->nij", comp, comp).reshape(len(comp), -1)
            a, b2 = ((z @ qq).reshape(n, size, size) for z in (m, m**2))
            near = m @ (comp @ comp.T) ** 2
            inv = [np.linalg.eigvalsh(z) for z in (a, b2, a + 3.7 * colour + 1.3 * weak,
                                                   b2 + 2.3 * colour + 7.1 * weak)]
            inv += [(m == k) @ np.c_[norm > 1.9, norm < 1.9] for k in (2, 4, 6, 8, 12)]
            inv += [z.sum(1)[:, None] for z in (near**3, (near * m) ** 2, near**2 * m)]
            pick = np.unique(np.round(np.concatenate(inv, 1), 4), axis=0, return_index=True)[1]
            out[face] = sel[pick], lab, norm, comp
    return out


def climb(states, data, starts, rng, steps=80):
    """(n, lowest eigenvalue of H, |gradient|) at the end of Newton-like ascents in real alpha."""
    sel, lab, _, comp = data
    x, r = states.all, comp.shape[1]
    s = np.repeat(sel, starts)
    n, m = len(s), states.sign[x[s, 0]][:, lab].astype(float)
    k = np.arange(1, 20, 2)
    z5, z3 = (1. / ODD**5).sum(), (1. / ODD**3).sum()
    pos = np.array([(lab[None] == x[s, j][:, None]).argmax(1) for j in (1, 2, 3)]).T
    v = comp[pos]
    want = (m[np.arange(n)[:, None], pos] < 0) + 2. * rng.integers(0, 4, (n, 3))
    g = np.linalg.inv(np.einsum("nji,nki->njk", v, v))
    free = np.eye(r)[None] - np.einsum("nji,njl,nlk->nik", v, g, v)
    al = (np.einsum("nij,nj->ni", free, rng.uniform(-6, 6, (n, r)))
          + np.einsum("nj,njl,nli->ni", want, g, v))
    qq = np.einsum("ni,nj->nij", comp, comp).reshape(len(comp), -1)

    def value(a, mm):
        ph = PI * (a @ comp.T)
        c, d, e = (np.zeros_like(ph) for _ in range(3))
        for j in k:
            c += np.cos(j * ph) / j**5 / z5
            d += np.sin(j * ph) / j**4 / z5
            e += np.cos(j * ph) / j**3 / z3
        return 44 + 2 * (mm * c).sum(1), d, e
    val, d, e = value(al, m)
    for _ in range(steps):
        grad = -2 * PI * np.einsum("nij,nj->ni", free, (m * d) @ comp)
        h = -2 * PI**2 * z3 / z5 * free @ ((m * e) @ qq).reshape(n, r, r) @ free
        w, u = np.linalg.eigh(h)
        step = np.einsum("nij,nj->ni", u, np.einsum("nji,nj->ni", u, grad)
                         / np.maximum(abs(w), 3.))
        size = np.linalg.norm(step, axis=1)
        step *= np.minimum(1, .5 / np.maximum(size, 1e-12))[:, None]
        for _ in range(9):
            new = al + step
            v2, d2, e2 = value(new, m)
            bad = v2 < val - 1e-9
            if not bad.any():
                break
            step[bad] /= 3
        step[bad] = 0
        al = al + step
        val, d, e = value(al, m)
        if np.quantile(size, .995) < 1e-5:
            break
    low = np.linalg.eigvalsh(2 * ((m * e) @ qq).reshape(n, r, r))[:, 0]
    return val, low, np.linalg.norm(np.einsum("nij,nj->ni", free, (m * d) @ comp), axis=1)


def weighted_bounds(states, data):
    """For every type, a lower bound of n at any real alpha with H >= 0 and the SM unbroken.

    Tr(W H) >= 0 for every W >= 0. With x = q.W.q and 0 <= sum m x S,
    n = 44 + sum m C >= 44 + sum m (C - x S) >= 44 - sum |m| phi(x), phi(x) = max_a |C - x S|,
    and exactly +|m| (1 - x) for the roots of SU(3)_c x SU(2)_w. phi is convex, so its linear
    interpolation is an upper bound. W is optimised; any W gives a valid bound."""
    from scipy.optimize import minimize
    sel, lab, _, comp = data
    r, a, grid = comp.shape[1], np.linspace(0, 1, 1001), np.linspace(0, 3, 1501)
    phi = abs(series(a, 5) - grid[:, None] * series(a, 3)).max(1)
    slope, tri, out = np.gradient(phi, grid), np.tril_indices(r), []
    for s in sel:
        m = 2. * abs(states.sign[states.all[s][0]][lab])
        pos = [int(np.flatnonzero(lab == states.all[s][j])[0]) for j in (1, 2, 3)]
        sm = np.zeros(len(m), bool)
        sm[pos] = True
        for x in (1, -1):
            c = comp[pos[0]] + x * comp[pos[1]]
            sm |= np.minimum(abs(comp - c).max(1), abs(comp + c).max(1)) < 1e-6
        assert sm.sum() == 4

        def f(v, m=m, sm=sm):
            low = np.zeros((r, r))
            low[tri] = v
            y = comp @ low
            x = (y**2).sum(1)
            z = np.minimum(x, 3)
            val = np.where(sm, x - 1, np.interp(z, grid, phi) + x - z)
            der = np.where(sm | (x > 3), 1., np.interp(z, grid, slope))
            return (m * val).sum(), (2 * (comp * (m * der)[:, None]).T @ y)[tri]
        best = min(minimize(f, np.linalg.cholesky(k @ k.T)[tri], jac=True, method="L-BFGS-B",
                            options={"maxiter": 400}).fun
                   for k in (np.eye(r) * .75 + .03 * np.random.default_rng(i).normal(size=(r, r))
                             for i in range(2)))
        out.append(44 - best)
    return np.array(out)


def core(states, data, sel, size):
    """The one type without a positive bound, on a complete grid of the free Wilson lines.

    ([lowest n at a local maximum with H >= 0, grid maxima, lowest n of the grid], rows (m, phase,
    components of q) at a stationary point with n = 0 and H >= 0, or None)."""
    from scipy.optimize import minimize
    (s,), (_, lab, _, q), rng = sel, data, np.random.default_rng(0)
    m, r = states.sign[states.all[s][0]][lab].astype(float), q.shape[1]
    pos = [int(np.flatnonzero(lab == states.all[s][j])[0]) for j in (1, 2, 3)]
    fixed = (m[pos] < 0).astype(float)
    while True:                                                    # basis of the lattice of the q
        b = q[pos + list(rng.choice(len(q), r - 3, replace=False))]
        if abs(np.linalg.det(b)) > 1e-6:
            x = q @ np.linalg.inv(b)
            if abs(x - np.round(x)).max() < 1e-6:
                break
    x, fine = np.round(x), np.linspace(-1, 1, 4001)
    c5, c3 = series(fine, 5), series(fine, 3)

    def values(c, table, w):
        ph = np.c_[np.tile(fixed, (len(c), 1)), c] @ x.T
        return np.interp((ph + 1) % 2 - 1, fine, table) * m @ w
    pts = np.array(list(itertools.product(2 * np.arange(size) / size, repeat=r - 3)))
    parts = np.array_split(pts, len(pts) // 20000 + 1)
    n = np.concatenate([44 + 2 * values(c, c5, np.ones(len(q))) for c in parts])
    n = n.reshape((size,) * (r - 3))
    top = np.ones(n.shape, bool)
    for d in itertools.product((-1, 0, 1), repeat=r - 3):
        top &= n >= np.roll(n, d, tuple(range(r - 3))) - 1e-9
    k, qq, ends = ODD[:300], np.einsum("ni,nj->nij", q, q).reshape(len(q), -1), []
    z5 = (1. / ODD**5).sum()

    def f(c):
        ph = PI * np.outer(x @ np.r_[fixed, c], k)
        return (-44 - 2 * m @ (np.cos(ph) / k**5).sum(1) / z5,
                (2 * PI * (m * (np.sin(ph) / k**4).sum(1)) @ x / z5)[3:])
    for c in np.argwhere(top):
        start = 2 * c / size + .01 * rng.normal(size=r - 3)        # leaves flat saddles
        z = minimize(f, start, jac=True, method="BFGS", options={"gtol": 1e-9})
        low = np.linalg.eigvalsh((2 * values(z.x[None], c3, qq)).reshape(r, r))[0]
        if low > -1e-3:
            ends.append(-z.fun)
    zero = None
    for c in pts[abs(n.ravel()) < 1e-6]:
        if np.linalg.norm(f(c)[1]) < 1e-6 and np.linalg.eigvalsh(
                (2 * values(c[None], c3, qq)).reshape(r, r))[0] > -1e-6:
            ph = (x @ np.r_[fixed, c] + 1) % 2 - 1
            zero = [[int(a), round(float(p), 9), *map(float, v)]
                    for a, p, v in zip(m, ph, q, strict=True) if a]
            break
    return [round(float(min(ends)), 3), int(top.sum()), round(float(n.min()), 3)], zero


def marginal(rows):
    """(n, |gradient|, eigenvalues of H, largest cubic coefficient of n among the flat directions)
    of a point given by rows (m, alpha.q, components of q), one of each pair q, -q."""
    from scipy.optimize import minimize
    m, a, q = np.array(rows)[:, 0], np.array(rows)[:, 1], np.array(rows)[:, 2:]
    sines = {p: (np.sin(PI * np.outer(a, ODD)) / 1. / ODD**p).sum(1) for p in (2, 4)}
    z5 = (1. / ODD**5).sum()
    w, u = np.linalg.eigh(2 * (q * (m * series(a, 3))[:, None]).T @ q)
    flat = q @ u[:, abs(w) < 1e-6]

    def cubic(v):
        return -PI**3 / 3 / z5 * (m * sines[2]) @ (flat @ v / np.linalg.norm(v)) ** 3
    rng = np.random.default_rng(0)
    top = max(-minimize(cubic, rng.normal(size=flat.shape[1])).fun for _ in range(20))
    return (44 + 2 * m @ series(a, 5), np.linalg.norm(2 * PI / z5 * (m * sines[4]) @ q),
            np.round(w, 6) + 0., top)


def maxima(pts, starts=100):
    """{face: [types, sum|m| (all q, without the SM roots), |q^2 = 4/3|, lowest n at a maximum,
    maxima, runs, types with a positive bound, lowest bound]}, and `core` for the others."""
    path = Path(pts.cache) / "states610.pkl"
    if not path.exists():
        path.write_bytes(pickle.dumps(pts.sb.States(pts.bulk)))    # 8 min
    states, rng, out = pickle.loads(path.read_bytes()), np.random.default_rng(0), {}
    states.bulk, cores = pts.bulk, {}
    for face, data in types(states).items():
        val, low, grad = climb(states, data, starts, rng)
        bound = weighted_bounds(states, data)
        good = (grad < 1e-4) & (low > -1e-4)
        m = np.abs(states.sign[states.all[data[0], 0]][:, data[1]]).astype(int)
        name = "".join(map(str, face))
        out[name] = [len(data[0]), int(2 * m.sum(1).max()) - 24, int((data[2] < 1.9).sum()) * 2,
                     round(float(val[good].min()), 3), int(good.sum()), len(val),
                     int((bound > 0).sum()), round(float(bound.min()), 2)]
        if name in CORE:
            cores[name] = core(states, data, data[0][bound <= 0], CORE[name])
            print("  ", name, "complete grid:", cores[name][0], flush=True)
        print("  ", name, out[name], flush=True)
    return out, cores


# ------------------------------------------------------------------ spectrum and couplings

def hamiltonian(pts, name, y2):
    """Model of verify_610_hamiltonian.py at a stored zero."""
    import e6_no_susy_orbits as no
    import e6_region_610 as rg
    import verify_610_hamiltonian as vh
    w = pts.rows(name, y2)
    den = max(Fr(float(x)).limit_denominator(1000).denominator for x in w.ravel())
    orb = rg.moved(no.setup(5, pts.cache)["orb"], pts.bulk.pot.mod.basis, w * den)
    out = vh.Model(orb, vh.D610, 1)
    out.seen = Counter()
    return out


def point(pts, name=BEST, y2=1 / 40):
    """(rows as in e6_susy_boundary.json, tachyon candidates before any projection)."""
    model, rows, raw = hamiltonian(pts, name, y2), Counter(), 0
    for a, al in itertools.product(range(4), (0, 1)):
        for (q, r), n in model.states(a, al).items():
            rows[(a, al, -round(r[0] / 3), *map(int, q))] += n
        low = model.states(a, al, below=True)
        assert not low
        raw += model.raw
    return [[*k, n] for k, n in sorted(rows.items())], raw


def exact_charges(rows):
    """Integer checks of hypercharge, electric charge, anomalies and global SU(2) anomaly."""
    import sympy as sp
    import verify_610_certificate as vc
    raw = json.loads(vc.DATA.read_text())
    gi, y6, big = np.array(raw["ginv6"], object), np.array(vc.Y6, object), np.array(vc.F, object)
    gram = (sp.Matrix(raw["ginv6"]) / 6).inv()

    def ip(x, y):                                                  # 6 x.y
        return np.array(x, object) @ gi @ np.array(y, object)
    ferm = [(np.array(q, object) * (1 if r > 0 else -1), n) for a, _, r, *q, n in rows
            if abs(r) == 1 and (a in (1, 2) or r > 0)]
    scal = [(np.array(q, object), n) for _, _, r, *q, n in rows if r == 0]
    roots = [[x // 6 for x in q] for _, _, r, *q, n in rows if r == 2 and any(q)]
    a, b = raw["weak_factor"]
    weak = next(r for r in (a, b, [x + y for x, y in zip(a, b, strict=True)])
                if sum(x * y for x, y in zip(r, raw["d"], strict=True)) % 2 == 0)
    weak = weak if ip(weak, big) > 0 else [-x for x in weak]
    sm = [*raw["colour"], weak]
    assert all(r in roots for r in sm) and all(np.dot(r, y6) == 0 for r in roots)

    def label(q, r):
        x = Fr(int(2 * ip(q, r)), int(6 * ip(r, r)))
        assert x.denominator == 1
        return int(x)
    bad = Counter()
    for q, n in (*ferm, *scal):
        l1, l2, lw = (label(q, r) for r in sm)
        y = Fr(int(q @ y6), 6)
        assert y.denominator == 1 and int(q @ big) % 6 == 0
        for sign in (1, -1):
            bad[sign] += n * bool((y + 3 * lw + sign * 2 * (l1 - l2)) % 6)
    lin = [int(sum(n * q[i] for q, n in ferm)) for i in range(14)]
    for i, j, k in itertools.combinations_with_replacement(range(14), 3):
        cubic = int(sum(n * q[i] * q[j] * q[k] for q, n in ferm))
        assert sp.Rational(cubic, 18) == (lin[i] * gram[j, k] + lin[j] * gram[i, k]
                                          + lin[k] * gram[i, j]) / 6
    odd = 0
    for r in roots:
        w = Counter()
        for q, n in ferm:
            w[label(q, r)] += n
        odd += (w[1] - w[3]) % 2
    return {"fermions, scalars": (sum(n for _, n in ferm), sum(n for _, n in scal)),
            "roots": len(roots), "wrong electric charge with sign +1, -1": (bad[1], bad[-1]),
            "Tr Y": sum(n * int(q @ y6) for q, n in ferm),
            "Tr Y^3": sum(n * int(q @ y6) ** 3 for q, n in ferm), "odd SU(2)": odd}


def beta(pts, name):
    """({kind: number of states}, {coupling: b/k}) of the 5D theory: projection by theta^2 only.

    Each massless 5D multiplet shows its bosons or its fermions, 4 states for each. Vector
    multiplets have r.(2v) integer. b = (sum over hypers - sum over vectors) T^2/2."""
    import verify_610_certificate as vc
    import verify_610_hamiltonian as vh
    raw, mod = json.loads(vc.DATA.read_text()), hamiltonian(pts, name, .05)
    out = defaultdict(Counter)
    gi = np.array(raw["ginv6"]) / 6
    a, b = (np.array(x) for x in raw["weak_factor"])
    weak = next(r for r in (a, b, a + b) if r @ np.array(raw["d"]) % 2 == 0)
    col = np.array(raw["colour"][0])
    gens = {"colour": (gi @ col / (col @ gi @ col), 2), "weak": (gi @ weak / (weak @ gi @ weak), 2),
            "Y": (np.array(vc.Y6) / 6, 10 / 3)}
    assert all(x == .5 for x in mod.phil)                          # theta^2 fixes all oscillators
    for a, al in ((0, 0), (0, 1), (2, 0), (2, 1)):
        rs = mod.right(a, al, 0.)
        p, l2, r2 = mod.momenta(a, al, -2 * mod.el[a], -2 * min(x for _, x in rs))
        fixed = abs(p @ mod.act @ mod.act - p).max(1) < 1e-6
        q = p @ mod.g @ mod.ib.T
        ph = p @ mod.g @ mod.delta - al * (mod.ip(mod.delta, mod.delta) - 1) / 2
        for r, er in rs:
            need = er + r2 / 2 - l2 / 2 - mod.el[a]
            for i in np.flatnonzero(abs(er + r2 / 2) < 1e-6):
                num = {0: 1, 1: 24}.get(round(need[i], 6), 0)
                if not num or np.exp(2j * PI * (ph[i] - r @ vh.W)).real < 0:
                    continue
                vector = False
                if a == 0:
                    z = np.exp(4j * PI * (p[i] @ mod.g @ mod.h - r @ mod.v))
                    num *= ((1 + z + z * z) if fixed[i] else 1).real / 3
                    vector = bool(integral(2 * r @ mod.v))
                else:
                    num *= 2 * round(mod.deg[2])
                kind = ("vector" if vector else "hyper", "boson" if integral(r[0]) else "fermion")
                out[kind][tuple(np.round(6 * q[i]).astype(int).tolist())] += num
    res = {g: sum((1 if k[0] == "hyper" else -1) * n * (np.array(x) / 6 @ v) ** 2
                  for k, c in out.items() for x, n in c.items()) / 2 / lev
           for g, (v, lev) in gens.items()}
    return ({" ".join(k): round(float(sum(c.values()))) for k, c in out.items()},
            {g: round(float(x), 4) + 0. for g, x in res.items()})


def integral(x):
    return abs(x - round(float(x))) < 1e-6


# ------------------------------------------------------------------

def fold(tower):
    """Rows (alpha' M^2/4, |alpha.q| mod 2 in [0, 1], number) of a tower."""
    out = Counter()
    for e, n, a in tower:
        a = abs((a + 1) % 2 - 1)
        out[round(float(e), 9), round(float(a), 9)] += int(n)
    return [[e, a, n] for (e, a), n in sorted(out.items()) if n]


def report(raw):
    tower = [(e, n, a) for e, a, n in raw["tower"]]
    print("lightest 5D masses alpha' M^2 with a net number sum n cos(pi alpha.q):")
    c = defaultdict(float)
    for e, n, a in tower:
        c[e] += n * math.cos(PI * a)
    print("  ", {round(4 * e, 4): round(v, 3) for e, v in list(c.items())[:6]})
    for k in (20, 30, 40, 60, 80, 160):
        m = math.sqrt(2 / k)
        lead = -408 * (4 / 3) * m**2 / (2 * PI**4) * math.exp(-PI * math.sqrt(4 / 3) / m)
        print(f"   m_3/2 = {m:.4f} M_s: V = {strip(tower, 1 / k):.5e} M_s^4, asymptotic {lead:.3e}")
    faces = raw.get("maxima", {}).values()
    if not faces:
        return
    equal = [f for f in faces if not f[2]]
    print(f"{len(equal)} of {len(raw['maxima'])} faces with q^2 = 2 only: sum|m| <= "
          f"{max(f[1] for f in equal)}, so n >= {trace_bound(max(f[1] for f in equal)):.2f} at any "
          "point with H >= 0")
    print(f"{sum(f[6] == f[0] for f in faces)} faces with a positive weighted bound for every "
          "type; types without it:", {k: f[0] - f[6] for k, f in raw["maxima"].items()
                                        if f[6] < f[0]},
          "| lowest positive-face bound", min(f[7] for f in faces if f[6] == f[0]))
    print("lowest n at a maximum, sampled in all faces:", min(f[3] for f in faces))
    for face, (rec, zero) in raw["core"].items():
        print(face, "type without a bound, complete grid: lowest n at a local maximum with H >= 0,"
              " grid maxima, lowest n:", rec)
        if zero:
            print("   stationary point with n = 0 and H >= 0 (n, |dn|, H, cubic):", *marginal(zero))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache")
    for x in ("check", "saddle", "maxima", "beta"):
        ap.add_argument("--" + x, action="store_true")
    ap.add_argument("--domain", metavar="POT.pkl")
    args = ap.parse_args()
    raw = json.loads(DATA.read_text()) if DATA.exists() else {}
    if args.cache:
        pts = Points(args.cache)
        t, al = pts.coordinates(BEST)
        raw["tower"] = fold(pts.tower(t, al))
        e = pts.lev.error
        print("distance of the multiplicities to integers, largest for energy <= 5/6 and offset "
              f">= -2: {max(v for (o, j), v in e.items() if o >= -2 and j <= 8):.1e}")
    if args.check:
        import e6_region_610 as rg
        rows, cand = point(pts)
        ref = json.loads(pts.sb.DATA.read_text())["spectra"][BEST]["states6"]
        print("Hamiltonian spectrum equal to the stored one:", sorted(rows) == sorted(ref),
              "| tachyon candidates", cand, "| Weyl, scalars, vectors, N_b - N_f:",
              rg.counts(rows))
        print("  ", exact_charges(rows))
    if args.domain:
        with open(args.domain, "rb") as f:
            pot = pickle.load(f)
        cusp = pts.sb.rg.Cusp(pot)
        cusp.sharpen()
        for k in (20, 30, 40):
            print(f"   y_n^2 = 1/{k}: V = {pts.domain(pot, BEST, 1 / k):.5e} (cut {pot.cut})",
                  flush=True)
    if args.saddle:
        raw["hessian"] = hessian(pts)
        for h, sm, va, vt in raw["hessian"]:
            print(f"   H = {h:7.2f}, SM part {sm:.2f}: V_alpha = {va:.3e}, V_t = {vt:.3e}, "
                  f"m^2/(g m_3/2)^2 = {va * 40 / 8:.4f}, {vt * 40 / 8:.4f}")
        print("ascents of n:", ascents(pts))
    if args.maxima:
        raw["maxima"], raw["core"] = maxima(pts)
    if args.beta:
        raw["beta"] = {name: beta(pts, name) for name in pts.zeros}
    for name, (num, b) in raw.get("beta", {}).items():
        print(name, num, "b/k", b)
    if args.cache:
        DATA.write_text(json.dumps(raw, separators=(",", ":")) + "\n")
    report(raw)


if __name__ == "__main__":
    main()
