r"""Model S5c on a large plane-3 torus: Yukawas, the F-term source l of vacuum V and thresholds.

e6_charm_s5c.py sums the lattice of one amplitude with a cut on the unboosted vectors, which is only
good for small moduli. Here the vectors of (N + plane 3)-cosets are listed by their boosted length,
so any point of the moduli space works. A point is a 10 x 10 matrix of O(8, 2) acting on row vectors
(8 left, 2 right components) in the frames of e6_charm_s5c.
`Torus`    caches, null planes that keep colour, weak and the light Higgs, and `turn`, the matrix
           between the right frames of e6_thresholds_s5c and e6_charm_s5c. It is fixed by the D4
           classes of the theta^3 theta^3 products; its determinant is -1.
`Five`     Q u^c H_u s s' at any point: `Five.value` returns I, y = g_st^3 alpha' s s' I / 4 pi^2.
           Large tau_2 is an exponential (light Kaluza-Klein states): its tail is added by hand.
`four`     W = g_st (g_st sqrt(alpha') / 2 pi) I x four twisted fields, at any point.
`on_shell` the nearest point with l = 0 when the area direction is not allowed to move.
A          area of the torus of a null plane, in units of its value at the rational point.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics python FILE ...
     ORB5.pkl FIELDS.pkl LOCUS.pkl CACHEDIR [--save]      (kernel1.pkl of e6_thresholds_s5c.py)
"""

import itertools
import json
import math
import pickle
import sys
from pathlib import Path

import e6_charm_s5c as cc
import e6_thresholds_s5c as th
import e6_top_s5c as t5
import numpy as np
import sympy as sp

from strings4d import front_a3 as fa

PI = math.pi
DATA = Path(__file__).resolve().parents[1] / "data" / "e6_large_torus_s5c.json"
UP = ((122, 147, 36, "J"), (122, 159, 86, "J"), (124, 147, 35, "J"), (124, 158, 86, "J"),
      (195, 158, 36, "0"), (195, 159, 35, "0"))                    # Q, u^c, s; H_u 107, s' 137
FIRST, SECOND = 2, 5                                               # the two entries that V turns on
CLASSES = {"(0, -3x)": (18, 18), "(-0.4x, -x)": (6, 3.6), "(+1.6x, -2x)": (12, 21.6)}


def boost(b):
    """10 x 10 matrix of the real boost b (8 x 2)."""
    from scipy.linalg import expm
    return expm(np.block([[np.zeros((8, 8)), b], [b.T, np.zeros((2, 2))]]))


class Torus:
    def __init__(self, paths):
        import e6_model_s5 as s5
        import e6_susy_shifts as ss
        self.model = m = th.Model(paths)
        with open(paths[1], "rb") as f, open(paths[2], "rb") as g:
            data = pickle.load(f)["S5c"]
            ham = next(v[1] for k, v in pickle.load(g).items() if k[0] == "S5c")
        self.kernel = pickle.loads((Path(paths[3]) / "kernel1.pkl").read_bytes())
        self.frame = m.frame_n(self.kernel.o.m)
        st = ss.Start(paths[0])
        point, rational = (s5.Point(st, "S5c", data, h) for h in (ham, None))
        self.f, self.lat = point.fields, t5.Lattice(st)
        self.lat.gi = np.array(st.gi, float)
        self.e, self.free, vec = cc.frame_of(self.lat, st, point)
        self.left = self.lat.n @ self.lat.gram @ self.e.T
        self.basis = np.block([[self.left, np.zeros((8, 2))], [np.zeros((2, 8)), cc.A3]])
        self.planes = self.kernel.planes(self.frame, m.keep)
        have = {(x.a, x.q) for x in self.f}
        self.lifted = []                      # charged fields of the rational point heavy in V
        for x in rational.fields:
            if x.a % 2 == 0 and (x.a, x.q) not in have and any((*x.colour, x.t3, x.y)):
                self.lifted.append((x, vec(x.a, x.q, x.p)))
        p = ss.neighbour_model(st.orb, s5.CASES["S5c"][0])[0]
        gi = sp.Matrix([[sp.Rational(round(float(x) * 720), 720) for x in r] for r in st.gi])
        self.turn = self.align(gi * st.orb.I.basis * p.inv() / 6)
        self.reduced = {}

    def align(self, charges, pairs=60):
        """Orthogonal T with p (e6_charm_s5c) @ T = r (e6_thresholds_s5c), up to the sign."""
        o, roots = self.kernel.o, cc.flat(cc.ROOTS)
        basis = o.orb.I.basis
        co = basis.T * (basis * basis.T).inv()
        dual = [(u, num(w * o.form * o.m.T)[0] @ self.frame) for u, w in o.classes]
        cell = min((np.array(z) for z in itertools.product(roots, repeat=2)
                    if abs(np.linalg.det(z)) > 1e-3), key=lambda z: abs(np.linalg.det(z)))
        rng, out, rows = np.random.default_rng(1), [], []
        f = [x for x in self.f if x.a == 3]
        for i, j in rng.integers(len(f), size=(pairs, 2)):
            q = sp.Matrix([[int(a + b) for a, b in zip(f[i].q, f[j].q, strict=True)]]) * charges
            hit = [r for u, r in dual if all(t.is_integer for t in (q - u) * co)]
            assert len(hit) == 1
            rows.append((hit[0][8:], cc.flat(cc.weight(f[i]) + cc.weight(f[j]))[0]))
        inv = np.linalg.inv(self.frame)
        x = th.short(self.kernel.maj0, np.zeros(10), cc.A3[0] @ cc.A3[0] + .01) @ self.frame
        x = x[(abs(x[:, :8]).max(1) < 1e-6) & (abs((x**2).sum(1) - cc.A3[0] @ cc.A3[0]) < 1e-6)]
        for r, det in itertools.product(x[:, 8:], (1, -1)):           # images of the first of L3
            c, s = (r / np.linalg.norm(r)).tolist()
            a, b = (cc.A3[0] / np.linalg.norm(cc.A3[0])).tolist()
            t = np.array([[a, b], [-b, a]]).T @ np.array([[c, s], [-det * s, det * c]])
            y = np.hstack([np.zeros((2, 8)), cc.A3 @ t]) @ inv
            if abs(y - np.round(y)).max() > 1e-6:                  # L3 must lie in the dual of N
                continue
            d = [(r @ t.T - p) @ np.linalg.inv(cell) for r, p in rows]
            if abs(np.array(d) - np.round(d)).max() < 1e-6:
                out.append(t)
        assert len(out) == 2 and np.allclose(out[0], -out[1])
        return out[0]

    # ------------------------------------------------------------- points
    def cusp(self, z, area):
        return boost(th.cusp(z, area) @ self.turn.T)

    def thresholds(self, point):
        """(delta_1 - delta_2, delta_3 - delta_2), and the rows of Kernel.integral."""
        x = self.frame @ np.block([[np.eye(8), np.zeros((8, 2))],
                                   [np.zeros((2, 8)), self.turn.T]]) @ point
        b, d = self.kernel.integral(x @ x.T)
        return th.delta(d), b, d, self.kernel.common(x @ x.T)[1] + d[-1]

    def light(self, point):
        """Masses x sqrt(alpha') of the lifted charged fields (norm of the right momentum)."""
        out = {}
        for x, n in self.lifted:
            key = f"theta^{x.a}, colour {x.colour != (0, 0)}, 2 T3 {abs(x.t3)}, 6 Y {abs(x.y)}"
            m = math.sqrt(2) * np.linalg.norm((np.r_[n, 0, 0] @ point)[8:])
            out[key] = min(out.get(key, 99.), m)
        return out

    def short(self, point, shift, bound):
        """Vectors of shift + (N + L3) with boosted length^2 <= bound: integers, vector, image."""
        key = point.tobytes()
        if key not in self.reduced:
            g = self.basis @ point
            self.reduced = {key: np.array(fa._lll(g @ g.T).tolist(), float)}
        u = self.reduced[key]
        g = u @ self.basis @ point
        c = np.linalg.solve(self.basis.T, shift)
        cu = np.linalg.solve(u.T, c)
        n = th.short(g @ g.T, cu - np.round(cu), bound) - np.round(cu)
        n = np.round(n @ u)
        x = n @ self.basis + shift
        return n, x, x @ point

    def coset(self, f, z):
        """Classes of the channel (ab)(cd): N part, its partner, plane-3 part, its partner."""
        g, h = (self.pair(f[z[i]], f[z[i + 1]]) for i in (0, 1))
        lam, mu = (cc.weight(f[z[i]]) + cc.weight(f[z[i + 1]]) for i in (0, 1))
        for v in lam + cc.ROOTS:
            p = cc.flat(v)[0]
            k = 2 * p @ np.linalg.inv(cc.A3)
            if abs(k - np.round(k)).max() > .1:
                break
        c = np.linalg.lstsq(self.lat.n.T, g, rcond=None)[0]
        return (c - np.round(c)), h, p, mu

    def pair(self, x, y):
        return self.lat.lift(x.a + y.a, [a + b for a, b in zip(x.q, y.q, strict=True)],
                             [a + b for a, b in zip(x.p, y.p, strict=True)])

    def terms(self, point, f, z, eps, bound):
        """(integers, vector, p^J after the boost with its sign, p_R^2) of one channel."""
        c, h, p, mu = self.coset(f, z)
        out = []
        for s in (1, -1):
            n, x, y = self.short(point, np.r_[c @ self.left, s * p], bound)
            w = np.round(np.cos(PI * n[:, :8] @ self.lat.n @ self.lat.gram @ h))
            w = w * (-1.) ** (np.round(n[:, 8:] @ cc.L3 @ cc.C @ mu) % 2) * (1 if s == 1 else eps)
            out.append(((c + n[:, :8]) @ self.lat.n, x, w * (y[:, 8:] @ [1, 1j]) / 2**.5,
                        (y[:, 8:] ** 2).sum(1)))
        return [np.concatenate(k) for k in zip(*out, strict=True)]


def num(m):
    return np.array(sp.Matrix(m).tolist(), float)


# ------------------------------------------------------------------ five fields
class Five(cc.Config):
    patch = cc.Patch

    def __init__(self, torus, ids, kind):
        self.t, self.f = None, [torus.f[i] for i in ids]
        super().__init__(torus.lat, torus.e, self.f, kind, 8.1, 12.)
        self.t, f = torus, self.f
        pn = torus.lat.lift(f[2].a, f[2].q, f[2].p)
        self.pn = next(y for y in torus.lat.coset(pn, 2.01)
                       if abs(y @ torus.lat.gram @ y - 2 + self["left"][2, 2]) < 1e-6)
        self.at_point(torus.generic)
        t5.Patch = cc.Patch
        found, self.closure = t5.patches(self)
        self.phase = {(*k, 4): v.phase for k, v in found.items()}

    def at_point(self, point, bound=13.):
        self.sums = {}
        for perm, (_, _, _, p, chi) in self.terms.items():
            eps = -1. if self.kind == "J" else 1.
            n, x, pj, pr2 = self.t.terms(point, self.f, perm, eps, bound)
            k = np.round(2 * n @ self.t.lat.gram @ self.pn) / 2
            ks, at = np.unique(k, return_inverse=True)
            p2 = (x[:, 8:] ** 2).sum(1)
            self.sums[perm] = ks, at, (x[:, :8] ** 2).sum(1), p2, pr2 - p2, pj, (p, chi)

    def value(self, point, n=(4, 24, 12, 10), scale=8., top=20.):
        """(I, |tail|): Im tau from the arc to arc + top, then the exponential."""
        self.at_point(point)
        xr, wr = (z / 2 for z in np.polynomial.legendre.leggauss(n[0]))
        xs, ws = np.polynomial.legendre.leggauss(n[1])
        end = 1 - math.exp(-top / scale)
        xs, ws = (xs + 1) / 2 * end, ws / 2 * end
        ys, wy = -scale * np.log(1 - xs), ws * scale / (1 - xs)
        u, wu = t5.nodes(n[2] // 2)
        v, wv = t5.nodes(n[3])
        u, wu = np.r_[u / 2, (1 + u) / 2], np.r_[wu, wu] / 2
        u, v = np.meshgrid(u, v / 2, indexing="ij")
        w = np.outer(wu, wv / 2)
        total, last = 0, np.zeros(2, complex)
        for perm, phase in self.phase.items():
            patch = self.patch(self, perm)
            for a, wa in zip(xr, wr, strict=True):
                def line(y, a=a, wa=wa, patch=patch, phase=phase):
                    tau = a + 1j * (math.sqrt(1 - a * a) + y)
                    return phase * wa * (patch(tau, u + v * tau) * w).sum()
                total += sum(c * line(y) for y, c in zip(ys, wy, strict=True))
                last += [line(top - 1), line(top)]
        tail = last[1] / np.log(last[0] / last[1]) if abs(last[1]) > 1e-12 * abs(total) else 0.
        return total + tail, abs(tail)


# ------------------------------------------------------------------ four twisted fields
class Four:
    def __init__(self, torus, ids):
        self.t, self.f = torus, [torus.f[i] for i in ids]
        self.at = 3 if cc.exponents(self.f, 3) else 2
        self.kind, self.right, self.coef = cc.exponents(self.f, self.at)
        q = np.array([x.q for x in self.f], float)
        self.left = q @ torus.lat.gi @ q.T / 36
        lam, self.zero = [cc.weight(x) for x in self.f], {}
        for z in itertools.permutations(range(3)):
            z = (*z, 3)
            p, chi = cc.plane3(lam[z[0]] + lam[z[1]], lam[z[1]] + lam[z[2]], 14.)
            eps = -1. if self.kind == "J" else 1.
            self.zero[z] = np.vstack([p, -p]), np.r_[chi, eps * chi]
        self.phase, self.closure = self.glue(self.channels(torus.generic))

    def channels(self, point, bound=12.):
        out = {}
        for z in self.zero:
            _, x, pj, pr2 = self.t.terms(point, self.f, z, -1. if self.kind == "J" else 1., bound)
            out[z] = (x[:, :8] ** 2).sum(1) - (x[:, 8:] ** 2).sum(1), pj, pr2
        return out

    def integrand(self, z, sums, tau):
        (a, b, c, _), (spin, pj, pr2), (p, chi) = z, sums, self.zero[z]
        l2, l3, l4 = (complex(y) for y in t5.log_theta(np.array(.1 * tau + .1), tau)[:3])
        x, x1 = 4 * (l2 - l3), 4 * (l4 - l3)
        extra = -2 * l3 - [x, x + x1, x1, 0][z.index(self.at)] / 2 if self.kind == "0" else 0
        out = self.coef * np.exp(self.left[a, b] * x + self.left[b, c] * x1 - x - x1 - 8 * l3
                                 + np.conj(self.right[a, b] * x + self.right[b, c] * x1 + extra))
        t = np.exp(-1j * PI * np.conj(tau) * (p**2).sum(1) / 2) * chi
        t = t * (p @ [1, 1j]) / 2**.5 if self.kind == "J" else t
        s = (pj * np.exp(1j * PI * tau * spin / 2 - PI * tau.imag * pr2)).sum() / t.sum()
        return out * s, x, x1, l3

    def glue(self, sums):
        """Relative phases of the six channels from T and S; largest failure."""
        first = (0, 1, 2, 3)
        phase, todo, err = {first: 1.}, [first], 0.
        while todo:
            z = todo.pop()
            a, b, c, d = z
            for step, new in (("T", (b, a, c, d)), ("S", (c, b, a, d))):
                r = []
                for tau in (-.4 + 1.2j, -.3 + 1.05j):
                    i1, _, x1, _ = self.integrand(z, sums[z], tau)
                    i2 = self.integrand(new, sums[new], tau + 1 if step == "T" else -1 / tau)[0]
                    r.append(i2 / i1 / (abs(np.exp(x1)) ** 4 if step == "T" else 1.))
                err = max(err, abs(r[0] - r[1]), abs(abs(r[0]) - 1))
                if new in phase:
                    err = max(err, abs(phase[new] - phase[z] / r[0]))
                else:
                    phase[new] = phase[z] / r[0]
                    todo.append(new)
        return phase, err

    def value(self, point, n=(8, 14), bound=10.):
        xr, wr = (z / 2 for z in np.polynomial.legendre.leggauss(n[0]))
        xs, ws = np.polynomial.legendre.leggauss(n[1])
        xs, ws = (xs + 1) / 2, ws / 2
        total = 0
        for z, sums in self.channels(point, bound).items():
            for a, wa in zip(xr, wr, strict=True):
                for s, wb in zip(xs, ws, strict=True):
                    tau = a + 1j * (math.sqrt(1 - a * a) - 3 * math.log(1 - s))
                    y, x, x1, l3 = self.integrand(z, sums, tau)
                    total += self.phase[z] * wa * wb * 3 / (1 - s) * abs(
                        PI * np.exp(x + x1 + 4 * l3)) ** 2 * y
        return total


def on_shell(torus, source, z, area, steps=14):
    """Point with l = 0 next to cusp(z, area): Newton in the three moduli other than the area."""
    b = th.cusp(z, area) @ torus.turn.T
    w = torus.free @ (b[:, 0] - 1j * b[:, 1])                      # coordinates in the free moduli
    side = np.linalg.svd((w / np.linalg.norm(w)).conj()[None])[2][1:].conj().T

    def move(m, x):
        return m @ boost(cc.boost(torus.free.T @ side @ x))
    m, h, path = boost(b), 1e-3, 0.
    for _ in range(steps):
        v = source.value(m)
        if abs(v) < 1.5e-3:
            break
        g = np.array([(source.value(move(m, h * k * x)) - v) / h for k in (1, 1j)
                      for x in np.eye(3)])
        s = -np.linalg.lstsq(np.array([g.real, g.imag]), np.array([v.real, v.imag]), rcond=None)[0]
        x = s[:3] + 1j * s[3:]
        x = x * min(1, .3 / np.linalg.norm(x))
        while abs(source.value(move(m, x))) > abs(v) and np.linalg.norm(x) > 1e-3:
            x = x / 2
        m, path = move(m, x), path + np.linalg.norm(x)
    return m, path


def ratios(entries, vevs):
    """Singular values (over the largest) of the up matrix; vevs: s35, s36, s86."""
    a, b, c, d, e, f = entries
    s35, s36, s86 = vevs
    s = np.linalg.svd(np.array([[a * s36, 0, b * s86], [c * s35, d * s86, 0],
                                [0, e * s36, f * s35]]))[1]
    return s / s[0]


def alpha3(torus, point):
    d = torus.thresholds(point)[0]
    return d, {k: v and {x: v[x] for x in ("m_S", "g_st", "alpha_3(M_Z)")}
               for k, v in th.compare(*d, th.CASES).items()}


def potential(torus, z, areas, power=1 / 3):
    """Hidden threshold Delta_h(A) (theta^2 sector) and V ~ |W|^2 e^K ((d ln|W|^2 e^K / d ln A)^2
    - 3), |W|^2 e^K ~ exp(-power Delta_h), with the dilaton fixed by something else."""
    from scipy.interpolate import CubicSpline
    d = [torus.thresholds(torus.cusp(z, a))[3] for a in areas]
    f, x = CubicSpline(np.log(areas), d), np.linspace(*np.log(areas)[[0, -1]], 400)
    v = np.exp(-power * f(x)) * ((power * f(x, 1)) ** 2 - 3)
    turns = [math.exp(x[i]) for i in range(1, 399) if (v[i] - v[i - 1]) * (v[i + 1] - v[i]) < 0]
    return {"A, Delta_h": np.array([areas, d]).T.tolist(), "V": np.interp(
        np.log(areas), x, v).tolist(), "A of the turning points of V": turns,
        "Delta_h rises with A": bool((np.diff(d) > 0).all())}


def slopes(torus, z, area, power=1 / 3, h=.02):
    """Sum of |F|^2 / (|W|^2 e^K) over the plane-3 moduli, and the part of the area. V is
    proportional to the first minus 3; only the area part enters in `potential`."""
    m, b = torus.cusp(z, area), th.cusp(z, area) @ torus.turn.T
    f = [[(torus.thresholds(m @ boost(cc.boost(h * k * v)))[3] - torus.thresholds(
        m @ boost(cc.boost(-h * k * v)))[3]) / 2 / h for k in (1, 1j)] for v in torus.free]
    f = np.array(f) @ [1, 1j]
    w = torus.free @ (b[:, 0] - 1j * b[:, 1])
    along = (w.conj() @ f).real / np.linalg.norm(w)
    return power**2 / 4 * np.linalg.norm(f) ** 2, power**2 / 4 * along**2


def main(args):
    save = "--save" in args
    t = Torus(args)
    rng = np.random.default_rng(5)
    g = (rng.normal(size=4) + 1j * rng.normal(size=4)) @ t.free
    t.generic = boost(cc.boost(.15 * g / np.linalg.norm(g)))
    out = {"determinant of the turn between right frames": np.linalg.det(t.turn)}

    def note(key, x):
        out[key] = json.loads(json.dumps(x, default=float), parse_float=lambda y: float(
            f"{float(y):.4g}"))
        print(key, json.dumps(out[key]), flush=True)
        if save:
            DATA.write_text(json.dumps(out, indent=1) + "\n")
    up = [Five(t, (q, u, 107, s, 137), k) for q, u, s, k in UP]
    source = Four(t, cc.FOUR["source of V"])
    small = cc.boost(.1 * g / np.linalg.norm(g))
    old = [cc.Config(t.lat, t.e, up[i].f, up[i].kind, 8.1, 8.).boost(small) for i in (2, 5)]
    note("check: |I| of the two entries at |z| = 0.1, here and e6_charm_s5c", [
        [abs(up[i].value(boost(small))[0]), abs(cc.integral(c, (4, 14, 12, 10)))]
        for i, c in zip((2, 5), old, strict=True)])

    def entries(m, which=range(6)):
        return [abs(up[i].value(m)[0]) for i in which]
    planes = {k: [(c, z) for b, c, z in t.planes if np.allclose(b[1:3], v)]
              for k, v in CLASSES.items()}
    # every plane of the three classes; the area is fitted to alpha_3 along the line
    fit = {"(0, -3x)": .69, "(-0.4x, -x)": 1.7, "(+1.6x, -2x)": 1.15}
    from scipy.optimize import brentq
    rows, start = [], {}
    for name, ps in planes.items():
        kinds = {}
        for i, (c, z) in enumerate(ps):
            light = sorted(k for k, m in t.light(t.cusp(z, 5.)).items() if m < 1e-6)
            sign = (round(c, 2), str(light), round(abs(source.value(t.cusp(z, fit[name] * c))), 2),
                    round(abs(up[2].value(t.cusp(z, fit[name] * c), (2, 8, 8, 6))[0]), 1))
            kinds.setdefault(sign, []).append(i)
        for (c, light, _, _), ids in kinds.items():
            z = ps[ids[0]][1]
            if light != "[]":                        # extra charged matter on the whole line: out
                rows.append({"class": name, "covolume": c, "planes": len(ids), "first": ids[0],
                             "charged states massless on the line": light})
                print(rows[-1], flush=True)
                continue

            def gap(x, z=z):
                r = th.compare(*t.thresholds(t.cusp(z, math.exp(x)))[0], th.CASES[1:])
                r = r[th.CASES[1]]
                return (r["alpha_3(M_Z)"] if r else .2) - .118
            key = name, c
            if key not in start:
                start[key] = math.exp(brentq(gap, math.log(.3 * c), math.log(3 * c), xtol=.02))
            area = start[key]
            m = t.cusp(z, area)
            y = entries(m, (2, 5))
            rows.append({"class": name, "covolume": c, "planes": len(ids), "first": ids[0], "A":
                         area, "|l|": abs(source.value(m)), "I of Q124 u147, Q195 u159": y,
                         "ratio": min(y) / max(y)})
            print(rows[-1], flush=True)
    note("planes, A fitted to alpha_3 = 0.118 (exotics equal at M_s)", rows)
    # class (0, -3x), the plane where l vanishes
    z = next(planes["(0, -3x)"][r["first"]][1] for r in rows
             if r["class"] == "(0, -3x)" and r["|l|"] < .01 and r["covolume"] < 7)
    note("(0, -3x), l = 0: A, |l|, six entries", [
        [a, abs(source.value(m := t.cusp(z, a))), entries(m)] for a in (4.6, 5.5, 8.)])
    note("(0, -3x), l = 0: four-field terms at A = 4.6, 8", {
        k: [abs(x.value(t.cusp(z, a))) for a in (4.6, 8.)] for k, x in (
            (k, Four(t, v)) for k, v in cc.FOUR.items())})
    note("(0, -3x), hidden condensate", potential(t, z, np.geomspace(1.05, 14, 12)))
    # class (-0.4x, -x)
    z = planes["(-0.4x, -x)"][0][1]
    note("(-0.4x, -x), hidden condensate", potential(t, z, np.geomspace(9, 42, 19)))
    note("(-0.4x, -x), slopes of ln |W|^2 e^K at A = 18: squared, all moduli and the area alone",
         slopes(t, z, 18.))
    rows = []
    for a in (22.6, 25., 29.5):
        m, path = on_shell(t, source, z, a)
        d, x = alpha3(t, m)
        y = entries(m)
        rows.append({"A": a, "path": path, "|l|": abs(source.value(m)), "delta": d, "couplings": x,
                     "six entries": y, "V: ratio": y[2] / y[5],
                     "lightest lifted charged states": t.light(m),
                     "random vevs, second/first: 5, 50, 95 %": np.quantile([ratios(
                         y, np.exp(rng.uniform(-3, 0, 3)))[1] for _ in range(2000)],
                         (.05, .5, .95)).tolist()})
        print(rows[-1], flush=True)
    note("(-0.4x, -x), points with l = 0", rows)
    note("the last entries at A = 25, finer grid", [abs(up[i].value(
        on_shell(t, source, z, 25.)[0], (4, 32, 28, 20))[0]) for i in (2, 5)])


if __name__ == "__main__":
    main(sys.argv[1:])
