"""One-loop vacuum energy of model 610 along the torus moduli.

Moduli. theta acts as -1 on 8 left and 2 right directions of the Narain lattice Gamma and fixes no
other pair (left, right) with a common eigenvalue, so the neutral untwisted moduli are the boosts
SO(8, 2)/(SO(8) x SO(2)): 16 real ones, all with plane 3. They fix delta, which lies in I.
N = {p in Gamma: theta p = -p} has Gram matrix 2 (E8 + A2(-1)), determinant 3072. Then
    Z = const + sum_c F_c(tau) Theta_(N+c)(tau; point),  c in N*/N,
const = 0 numerically (the pairs with an odd power of theta), and F_c does not depend on the
moduli: it is computed once, with the Weil representation of N (`Moduli.kernel`).

`Potential`  I(point) and its exact first and second derivatives; V = -(M^4/2) I.
             Above the cut only level-matched states enter, with their multiplicities.
`tachyonic`  the states that can become tachyons: scalars of right energy -1/2 (sector h) and -1/6
             (sector theta^2 h) before y^2/2.
`cone`       at the rational point 264 such vectors are massless. A boost k changes alpha' m^2/4 by
             x.k.y at first order. sum of x (x) y = 0 with positive weights and rank 16, so any
             k != 0 makes one of them tachyonic: no direction is safe.

Without arguments the script checks this and the points of ../data/e6_vacuum_moduli.json.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_vacuum_moduli.py [--cache DIR]
[--search STARTS]
(toral data 3 min, kernel 3 min, both kept in DIR; then 1 min)
"""

import argparse
import itertools
import json
import math
import pickle
from pathlib import Path

import e6_vacuum_energy as ve
import numpy as np
import sympy as sp
from scipy.linalg import expm
from scipy.optimize import linprog
from scipy.special import expn

from strings4d import front_a3 as fa

PI = math.pi
DATA = Path(__file__).resolve().parents[1] / "data" / "e6_vacuum_moduli.json"


def num(m):
    return np.array(m.tolist(), float)


def short(q, bound):
    """All integer n with n q n^T <= bound, q positive definite (breadth first, vectorised)."""
    size = len(q)
    low = np.linalg.cholesky(q)
    part, rest = np.zeros((1, 0), np.int32), np.zeros(1)
    for j in range(size - 1, -1, -1):
        c = part @ low[j + 1:, j]
        rad = np.sqrt(np.maximum(bound - rest, 0)) / low[j, j]
        lo = np.ceil(-c / low[j, j] - rad - 1e-9).astype(int)
        hi = np.floor(-c / low[j, j] + rad + 1e-9).astype(int)
        k = np.maximum(hi - lo + 1, 0)
        idx = np.repeat(np.arange(len(k)), k)
        v = lo[idx] + np.arange(len(idx)) - np.repeat(np.cumsum(k) - k, k)
        rest = rest[idx] + (v * low[j, j] + c[idx]) ** 2
        part = np.c_[v.astype(np.int32), part[idx]]
    return part


class Moduli:
    """Z = constant + sum_c F_c(tau) Theta_(N+c)(tau; X, Y), N = {p in Gamma: theta p = -p}."""

    def __init__(self, vac):
        self.vac, orb = vac, vac.split.orb
        self.gl, self.gr = num(orb.gram_l), num(orb.gram_r)
        self.g = self.gl - self.gr
        g = orb.gram_l - orb.gram_r
        _, u, r = fa._int_row_reduce((orb.A + sp.eye(28)).tolist())
        basis = sp.Matrix(u[r:])
        basis = sp.Matrix(fa._lll(num(basis * (orb.gram_l + orb.gram_r) * basis.T)).tolist()
                          ) * basis
        self.basis, self.gram = basis, basis * g * basis.T
        self.b, gi = num(basis), self.gram.inv()
        # frame at the rational point: p.X = left components, p.Y = right components
        self.rational = tuple(self._frame(num(basis * m * basis.T)) for m in
                              (orb.gram_l, orb.gram_r))
        # discriminant group: dual vector n.G^-1 (n integer) modulo N
        self.gi = num(gi)
        d = int(sp.ilcm(*(x.q for x in gi)))
        self.den, self.adj = d, np.array((d * gi).tolist(), np.int64)
        h = fa._int_row_reduce(self.gram.tolist())[0]
        box = [abs(int(h[i][i])) for i in range(basis.rows)]
        reps = np.array(list(itertools.product(*map(range, box))), np.int64)
        self.key = {}
        lab = self._label(reps)
        self.order = np.sort(lab)
        assert len(np.unique(lab)) == math.prod(box) == abs(int(self.gram.det()))
        reps = reps[np.argsort(lab)]
        ip = reps @ self.adj @ reps.T                              # d * (c.c')
        self.s = np.exp(-2j * PI * (ip % d) / d) / math.sqrt(len(reps))
        self.t = np.exp(1j * PI * (np.diag(ip) % (2 * d)) / d)
        self.norm = (np.diag(ip) % (2 * d)) / d                    # c^2 mod 2
        self.splits = {}
        for rep in ((0, 0, 0, 1), (0, 0, 2, 0), (0, 0, 2, 1)):
            lat = next(iter(vac.data[rep].values())).lat
            if id(lat) not in self.splits:
                self.splits[id(lat)] = self._split(lat)
        # the orbit of (0, 0, 2, 0) also depends on the moduli but is supersymmetric: zero
        self.moving = [p for p, (r, _) in vac.table.items() if r in
                       ((0, 0, 0, 1), (0, 0, 2, 1))]
        assert len(self.moving) == 27

    @staticmethod
    def _frame(m):
        w, v = np.linalg.eigh(m)
        keep = w > 1e-9
        return v[:, keep] * np.sqrt(w[keep])                       # rows: basis vectors

    def _label(self, n):
        """Integer label of the class of n.G^-1 modulo N."""
        c = (n @ self.adj) % self.den
        return c @ (self.den ** np.arange(c.shape[1], dtype=np.int64))

    def classes(self, n):
        return np.searchsorted(self.order, self._label(n))

    def _split(self, lat):
        """Frame of the part of lat orthogonal to N, with the class in N*/N of each glue vector."""
        g = lat.GL - lat.GR
        amb = self.vac.split.orb.gram_l - self.vac.split.orb.gram_r
        cross = lat.basis * amb * self.basis.T                     # dual N coordinates
        w = ve.kernel(cross)                                       # lat coordinates
        blocks = []
        for keep, kill in ((lat.GL, lat.GR), (lat.GR, lat.GL)):
            k = ve.kernel(sp.Matrix.hstack(kill, cross))
            if k.rows:
                blocks += [(p * k, keep is lat.GR) for p in ve.planes(k * keep * k.T)]
        inn = num(self.basis) @ np.linalg.pinv(num(lat.basis))
        inn = sp.Matrix(np.round(inn).astype(int).tolist())
        assert inn * lat.basis == self.basis and w.rows + inn.rows == lat.r
        low = sp.Matrix.vstack(*(b for b, _ in blocks), inn)
        assert low.rows == lat.r
        h, _, r = fa._int_row_reduce(low.tolist())
        reps = np.array(list(itertools.product(*(range(abs(int(h[i][i]))) for i in range(r)))),
                        dtype=np.int64)
        dual = reps @ np.array(cross.tolist(), np.int64)
        frame = ve.Frame.__new__(ve.Frame)
        frame.reps, frame.index, frame.blocks = reps, len(reps), []
        for b, right in blocks:
            gb = b * g * b.T
            frame.blocks.append((num(-gb if right else gb), right, num(g * b.T * gb.inv()), num(b)))
        return frame, self.classes(dual), dual @ self.gi, num(inn)

    def kernel(self, taus):
        """F_c(tau): array (classes, len(taus))."""
        out = np.zeros((len(self.order), len(taus)), complex)
        for pair in self.moving:
            rep, word = self.vac.table[pair]
            v = np.array([self._seed(rep, ve.act(word, t)) for t in taus]).T
            for k, op in enumerate(word):
                if op == "T":
                    v = v * self.t[:, None]
                else:
                    t = np.array([ve.act(word[k + 1:], x) for x in taus])
                    v = self.s @ v * (-1j * t) ** 4 * (1j * np.conj(t))
            out += v / 12
        return out

    def _seed(self, rep, tau):
        """Coefficients of the theta functions of N + c in vac.value(rep, tau)."""
        out, cache, e = 0, {}, ve.eta(tau)
        for (el, er, facs), lv in self.vac.data[rep].items():
            key = lv.NU.tobytes()
            assert not (lv.MU % lv.D).any()
            if key not in cache:
                frame, cls, part, inn = self.splits[id(lv.lat)]
                nu = lv.NU[0] / lv.D
                on_n = np.round(inn @ nu)                          # integers: a phase per class
                assert abs(inn @ nu - on_n).max() < 1e-9
                w = frame.terms(np.zeros(lv.lat.r), nu, tau) * np.exp(2j * PI * (part @ on_n))
                cache[key] = (np.bincount(cls, w.real, len(self.order))
                              + 1j * np.bincount(cls, w.imag, len(self.order)))
            x = lv.C[0] * e**el * np.conj(e) ** er
            for side, role, _, a, b in facs:
                t = ve.theta1d(a, b, tau)
                t = np.conj(t) if side == "R" else t
                x = x / t if role == "B" else x * t
            out = out + x * cache[key]
        return out / (abs(e) ** 4 * tau.imag)

    def constant(self, tau):
        """The part of Z without moduli."""
        skip = set(self.moving)
        return sum(self.vac.value(r, ve.act(w, tau)) for p, (r, w) in self.vac.table.items()
                   if p not in skip) / 12

    # ------------------------------------------------------------ points of the moduli space
    def boost(self, point, k):
        """The point moved by exp of the (8, 2) boost k (8 x 2 matrix)."""
        x, y = point
        n, m = x.shape[1], y.shape[1]
        z = np.c_[x, y] @ expm(np.block([[np.zeros((n, n)), k], [k.T, np.zeros((m, m))]])).T
        return z[:, :n], z[:, n:]

    def vectors(self, point, bound):
        """(x, y, class) of the vectors of N* with x^2 + y^2 <= bound."""
        x, y = (self.gi @ z for z in point)                        # dual basis
        q = x @ x.T + y @ y.T
        u = fa._lll(q).astype(int)
        n = short(u @ q @ u.T, bound) @ u
        return n @ x, n @ y, self.classes(n)


class Potential:
    """I(point) = int_F d^2 tau/tau_2^2 Z with first and second derivatives along the boosts.

    F is cut at tau_2 = cut: Gauss-Legendre below, level-matched states above. levels[off][c, j] is
    the net number (bosons - fermions) of states of right energy ENERGY[j] (without y^2/2) for each
    vector of N + c with x^2 - y^2 = norm[c] + off."""
    ENERGY = np.arange(-3, 6) / 6                                  # -1/2 ... 5/6

    def __init__(self, mod, nx=7, ny=11, cut=2.5, grid=None):
        self.mod, self.cut = mod, cut
        grid = np.arange(1.5, 4.1, .25) if grid is None else grid
        self.nodes = [(complex(x, y), 2 * wx * wy / y**2) for x, wx in zip(*ve.gauss(nx, 0., .5),
                      strict=True) for y, wy in zip(*ve.gauss(ny, math.sqrt(1 - x * x), cut),
                                                    strict=True)]
        self.f_nodes = mod.kernel([t for t, _ in self.nodes])
        n1 = 12
        lines = [complex((k + .5) / n1, y) for y in grid for k in range(n1)]
        f = mod.kernel(lines).reshape(-1, len(grid), n1)
        x1 = np.array([t.real for t in lines[:n1]])
        y = np.array(grid)
        basis = np.exp(-4 * PI * np.outer(y, self.ENERGY))
        self.levels = {}
        for off in (-4, -2, 0, 2):
            s = mod.norm + off                                      # x^2 - y^2 for each class
            g = np.einsum("cyk,ck->cy", f, np.exp(1j * PI * np.outer(s, x1))).real / n1
            g = g * y * np.exp(-PI * np.outer(s, y))                # sum_j f_j basis_j
            out = np.zeros((len(s), len(self.ENERGY)))
            for v in np.unique(s.round(9)):
                on = abs(s - v) < 1e-6
                # rounding error of the kernel, and the first energy left out with 10^6 states
                err = 1e-14 * np.exp((3 - v) * PI * y) + 1e6 * np.exp(-4 * PI * y)
                j = v / 2 - 1 <= self.ENERGY + 1e-9                 # left energy j - v/2 >= -1
                if not j.any():
                    continue
                a = basis[:, j] / err[:, None]
                scale = a.max(0)
                sol = np.linalg.lstsq(a / scale, (g[on] / err).T, rcond=1e-13)[0].T / scale
                out[np.ix_(on, j)] = sol
            self.levels[off] = out

    def weights(self, point, bound=7., order=2):
        """(x, y, (W0, W1, W2), smallest alpha' m^2/4): contributions of each vector to I and to its
        first two derivatives with respect to x^2 + y^2 at fixed x^2 - y^2 (factor 1/2)."""
        x, y, c = self.mod.vectors(point, bound)
        x2, y2 = (x**2).sum(1), (y**2).sum(1)
        w = np.zeros((3, len(c)))
        by = np.argsort(x2 + y2)
        x, y, c, x2, y2 = x[by], y[by], c[by], x2[by], y2[by]
        r2 = x2 + y2
        for k, (t, wt) in enumerate(self.nodes):
            n = np.searchsorted(r2, 3 + (bound - 3) * .87 / t.imag + 1e-9)
            z = self.f_nodes[c[:n], k]
            v = np.exp(-PI * t.imag * r2[:n]) * wt
            ph = PI * t.real * (x2[:n] - y2[:n])
            v *= z.real * np.cos(ph) - z.imag * np.sin(ph)
            for j in range(order + 1):
                w[j, :n] += v * (-2 * PI * t.imag) ** j
        s = x2 - y2 - self.mod.norm[c]
        light = np.inf
        for off, f in self.levels.items():
            hit = np.flatnonzero(abs(s - off) < 1e-6)
            for j, m in enumerate(self.ENERGY):
                num_ = f[c[hit], j]
                on = (abs(num_) > 1e-3) & (m + y2[hit] / 2 < .8)
                p, num_ = hit[on], num_[on]
                e = m + y2[p] / 2                                  # alpha' m^2 / 4
                if len(e):
                    light = min(light, float(e.min()))
                b = np.maximum(4 * PI * e, 0) * self.cut
                bad = e < -1e-7
                w[0, p] += num_ * expn(3, b) / self.cut**2
                w[0, p[bad]] = -np.inf
                if order > 0:
                    w[1, p] -= 2 * PI * num_ * expn(2, b) / self.cut
                if order > 1:
                    b[y2[p] < 1e-10] = np.inf                   # the vertex x.y vanishes
                    w[2, p] += (2 * PI) ** 2 * num_ * expn(1, b)
        return x, y, w, light

    def __call__(self, point, bound=7., order=2):
        """(I, gradient (8, 2), Hessian (8, 2, 8, 2), smallest alpha' m^2/4)."""
        x, y, w, light = self.weights(point, bound, order)
        val = w[0].sum()
        if order == 0:
            return val, None, None, light
        grad = 2 * (x * w[1][:, None]).T @ y
        if order == 1:
            return val, grad, None, light
        n, m = x.shape[1], y.shape[1]
        h = 2 * np.einsum("ij,ab->iajb", np.eye(n), (y * w[1][:, None]).T @ y)
        h += 2 * np.einsum("ij,ab->iajb", (x * w[1][:, None]).T @ x, np.eye(m))
        xy = np.einsum("ni,na->nia", x, y).reshape(len(x), -1)
        h += 4 * ((xy * w[2][:, None]).T @ xy).reshape(n, m, n, m)
        return val, grad, h, light

    def tachyonic(self, point, top=1e-6):
        """(x, y, number, alpha' m^2/4) of the vectors of states with negative energy at y = 0."""
        x, y, c = self.mod.vectors(point, 3 + 4 * top)
        y2, out = (y**2).sum(1), []
        s = (x**2).sum(1) - y2 - self.mod.norm[c]
        for off, f in self.levels.items():
            for j in range(3):
                e = self.ENERGY[j] + y2 / 2
                on = (abs(s - off) < 1e-6) & (e < top)
                n = np.round(f[c, j], 2)
                on &= abs(n) > .4
                out.append((x[on], y[on], n[on], e[on]))
        return tuple(np.concatenate(z) for z in zip(*out, strict=True))

    def massless(self, point):
        """N_b - N_f."""
        x, y, c = self.mod.vectors(point, 3.5)
        y2, out = (y**2).sum(1), 0.
        s = (x**2).sum(1) - y2 - self.mod.norm[c]
        for off, f in self.levels.items():
            for j, m in enumerate(self.ENERGY):
                out += f[c[(abs(s - off) < 1e-6) & (abs(m + y2 / 2) < 1e-6)], j].sum()
        return out


def cone(pot):
    """(vectors, number of states not positive, |sum x (x) y|, rank) at the rational point."""
    x, y, n, e = pot.tachyonic(pot.mod.rational)
    v = np.einsum("ni,na->nia", x, y).reshape(len(x), -1)
    assert abs(e).max() < 1e-9
    return len(x), int((n <= 0).sum()), float(abs(n @ v).max()), int(np.linalg.matrix_rank(v))


def point_from(mod, y):
    """Point with the given right components of the basis of N, projected on the constraint."""
    y = np.array(y)
    w, u = np.linalg.eigh(-y.T @ mod.gi @ y)
    y = y @ u / np.sqrt(w) @ u.T
    m = num(mod.gram) + y @ y.T
    w, u = np.linalg.eigh(m)
    assert w[1] < 1e-6 < w[2]
    return u[:, 2:] * np.sqrt(w[2:]), y


def climb(pot, point, u, steps=40, top=.05):
    """Raise the lightest alpha' m^2/4 up to top with boosts in the span of u (linear programs)."""
    def low(q):
        x, y, _, e = pot.tachyonic(q, 1.5 * top)
        return x, y, e, min(e.min(initial=9.), top)
    n, tr, (x, y, e, best) = u.shape[1], .4, low(point)
    for _ in range(steps):
        while tr > 1e-4:
            c = np.einsum("ni,na->nia", x @ u, y).reshape(-1, 2 * n)
            z = linprog(np.r_[np.zeros(2 * n), -1], A_ub=np.c_[-c, np.ones(len(c))], b_ub=e,
                        bounds=[(-tr, tr)] * (2 * n) + [(None, 1)]).x[:-1]
            new = pot.mod.boost(point, u @ z.reshape(n, 2))
            data = low(new)
            if data[3] > best + 1e-7:
                break
            tr /= 2
        else:
            break
        point, (x, y, e, best), tr = new, data, min(1.6 * tr, .6)
    return point, best


def descend(pot, point, u, steps=60):
    """Follow -dV (V = -(M^4/2) I) until a state becomes tachyonic: (I, point, reason)."""
    step, (val, g, _, _) = .05, pot(point, 6., 1)
    for _ in range(steps):
        g = u @ (u.T @ g)
        if np.linalg.norm(g) < 1e-3:
            return val, point, "stationary"
        new = pot.mod.boost(point, step * g / np.linalg.norm(g))
        if pot.tachyonic(new)[3].min(initial=1.) < 0:
            step /= 2
            if step < 1e-3:
                return val, point, "tachyon boundary"
            continue
        v, g1, _, _ = pot(new, 6., 1)
        if v > val:
            point, val, g, step = new, v, g1, min(1.5 * step, .4)
        else:
            step /= 2
    return val, point, "steps exhausted"


def search(pot, starts, seed=0):
    """Random starts that keep the whole gauge group or only SU(3)_c x SU(2)_w."""
    raw, rng = json.loads(DATA.read_text()), np.random.default_rng(seed)
    x0 = pot.mod.gi @ pot.mod.rational[0]
    for name in ("gauge_x", "colour_weak_x"):
        _, sing, w = np.linalg.svd(np.array(raw[name]) @ x0)
        u = w[(sing > 1e-6).sum():].T
        for i in range(starts):
            k = rng.normal(size=(u.shape[1], 2))
            k *= rng.uniform(.5, 2.5) / np.linalg.norm(k)
            point, best = climb(pot, pot.mod.boost(pot.mod.rational, u @ k), u)
            if best < 1e-3:
                continue
            first = pot(point, 6., 0)[0]
            val, _, why = descend(pot, point, u)
            print(f"{name} start {i}: {2 * u.shape[1]} moduli, alpha' m^2 >= {4 * best:.3f}, "
                  f"I = {first:.3f} -> {val:.3f}, {why}", flush=True)


def potential(index=610, cache=None, **opts):
    path = Path(cache) / f"vacuum{index}.pkl" if cache else None
    if path and path.exists():
        return pickle.loads(path.read_bytes())
    pot = Potential(Moduli(ve.model(index, cache)), **opts)
    pot.mod.vac = pot.mod.s = None                                # only needed for the kernel
    if path:
        path.write_bytes(pickle.dumps(pot))
    return pot


def report(cache=None):
    raw, pot = json.loads(DATA.read_text()), potential(610, cache)
    mod, unit = pot.mod, -1 / (2 * (2 * PI) ** 4)
    assert mod.gram.tolist() == raw["gram"]
    f = np.concatenate([v[:, :3] for off, v in pot.levels.items() if off >= 0])
    print("tachyonic multiplicities: distance to integers", abs(f - np.round(f)).max())
    val = pot(mod.rational, 8., 0)[0]
    print(f"rational point: I = {val:.4f}, V/M_s^4 = {val * unit:.6f}, "
          f"N_b - N_f = {pot.massless(mod.rational):.2f}")
    print("cone (vectors, not positive, |sum|, rank):", cone(pot))
    for p in raw["points"]:
        point = point_from(mod, p["y"])
        val, grad, _, _ = pot(point, 8., 1)
        kept = [bool(abs(np.array(raw[k]) @ mod.gi @ point[1]).max() < 1e-6)
                for k in ("colour_weak_x", "gauge_x")]
        e = pot.tachyonic(point, .2)[3].min(initial=np.inf)
        print(f"{p['name']}: I = {val:.3f}, V/M_s^4 = {val * unit:.6f}, |dV|/M_s^4 = "
              f"{-np.linalg.norm(grad) * unit:.5f}, N_b - N_f = {pot.massless(point):.1f}, "
              f"lightest alpha' m^2 = {4 * e:.4f}, SM kept {kept[0]}, group kept {kept[1]}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache")
    ap.add_argument("--search", type=int, metavar="STARTS", help="descents of V from random points")
    args = ap.parse_args()
    if args.search:
        search(potential(610, args.cache), args.search)
    else:
        report(args.cache)
