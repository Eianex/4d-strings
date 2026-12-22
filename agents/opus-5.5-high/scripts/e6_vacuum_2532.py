"""One-loop vacuum energy of model 2532 (orbit 0, eps = -1) and its tachyon-free region.

Notation of e6_vacuum_moduli.py: Z = C(tau) + sum_c F_c(tau) Theta_(N+c), V = -(M^4/2) I. In model
610 C = 0. Here it is not: C holds the traces with an odd power of theta, blind to the torus.
The zero vector of N carries 6 tachyons in F_0 and -6 in C (theta = -1 on them, eps = -1), so only
F_0 + C has a meaning: `Energy` integrates it once and `Moduli.vectors` leaves the zero vector out.

`Energy`    I(point) with exact gradient and Hessian in the 16 torus moduli.
`null`      A null vector w != 0 of N gives, with -w, 6 tachyons when w_R^2 < 1/3: the projection
            removes one combination of w = 0 only. So w_R^2 >= 1/3 for all of them in the whole
            tachyon-free region, and no cusp of the moduli space (some w_R -> 0) can be reached.
`neutral`   A gravitino needs p_L = 0, so a vector of Gamma + delta orthogonal to I. It exists only
            if delta is in I*. Here delta.I contains 1/2: no gravitino gets light for any torus.
PLANE       a rational point inside the region; its eight sectors agree between the exact engine
            and the Hamiltonian enumeration (--engine, 10 min).
Without --cache only the stored points and the exact statements are printed. Run (11 min, then the
potential is kept in DIR): PYTHONPATH=src:agents/opus-5.5-high/scripts python
    .../e6_vacuum_2532.py --cache DIR [--rays] [--descend N] [--stationary N] [--engine]
(DIR/orb0.pkl = pickle with orb, gi, simple of orbit 0.)
"""

import argparse
import itertools
import json
import math
import pickle
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import e6_charge_rule as cr
import e6_no_susy as ns
import e6_vacuum_energy as ve
import e6_vacuum_moduli as vm
import numpy as np
from scipy.special import expn

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_vacuum_2532.json"
PLANE = [[0, 0, 0, 0, 0, 0, 0, 0, 1, 0], [.5, 0, .5, .5, -.5, .5, .5, 0, 0, 1]]
UNIT = -1 / (2 * (2 * math.pi) ** 4)                               # V/M_s^4 = UNIT * I


class Moduli(vm.Moduli):
    def vectors(self, point, bound):
        x, y, c = super().vectors(point, bound)
        on = (x**2).sum(1) + (y**2).sum(1) > 1e-9
        return x[on], y[on], c[on]


class Energy(vm.Potential):
    def __init__(self, vac, **opts):
        super().__init__(Moduli(vac), **opts)
        self.zero = int(self.mod.classes(np.zeros((1, 10), int))[0])
        c = np.array([self.mod.constant(t) for t, _ in self.nodes])
        levels = ve.degeneracies(self.mod.constant, np.arange(1.5, 3.3, .2))
        self.constant_levels = np.array([levels[j] for j in range(-3, 6)])
        self.n0 = self.levels[0][self.zero] + self.constant_levels
        assert abs(self.n0[:3]).max() < 1e-3                        # no tachyon left
        self.i0 = sum(w * z.real for (_, w), z in zip(self.nodes, self.f_nodes[self.zero] + c,
                                                      strict=True))
        self.i0 += sum(n * expn(3, 4 * np.pi * self.cut * e) for n, e in
                       zip(self.n0[3:], self.ENERGY[3:], strict=True)) / self.cut**2

    def __call__(self, point, bound=7., order=2):
        val, *rest = super().__call__(point, bound, order)
        return val + self.i0, *rest

    def massless(self, point):
        return super().massless(point) + self.n0[3]

    def gap(self, point, top=.4):
        """Smallest alpha' m^2 of the states that can be tachyons (inf beyond 4 top)."""
        return 4 * float(self.tachyonic(point, top)[3].min(initial=np.inf))

    def null(self, point, bound=6.):
        """Smallest w_R^2 of the null vectors w != 0 of N."""
        x, y, c = self.mod.vectors(point, bound)
        x2, y2 = (x**2).sum(1), (y**2).sum(1)
        return float(y2[(c == self.zero) & (abs(x2 - y2) < 1e-6)].min(initial=np.inf))


def energy(cache):
    path = Path(cache) / "energy2532.pkl"
    if not path.exists():
        x = model()
        orb = pickle.loads((Path(cache) / "orb0.pkl").read_bytes())["orb"]
        vac = ve.Vacuum(ns.Split(orb, x["representative"], x["eps"]))
        pot = Energy(vac)
        deg = ve.degeneracies(vac.total, np.arange(1.5, 3.3, .2))
        pot.direct = [ve.integral(vac.total, deg, 8, 12, cut)[0] for cut in (2., 2.5)]
        z = .137 + 1.21j
        pot.checks = {"without h": abs(sum(vac.value(r, ve.act(w, z)) for p, (r, w) in
                                           vac.table.items() if p[1] == p[3] == 0) / 6),
                      "T": abs(vac.total(z + 1) - vac.total(z)),
                      "S": abs(vac.total(-1 / z) - vac.total(z)), "levels": deg}
        pot.mod.vac = pot.mod.s = None
        path.write_bytes(pickle.dumps(pot))
    return pickle.loads(path.read_bytes())


def from_grams(pot, gl, gr):
    """Point of the potential for the Gram matrices of the left and right movers."""
    b = pot.mod.b
    return tuple(pot.mod._frame(b @ m @ b.T) for m in (gl, gr))


def safe(pot):
    """Orthonormal rows (4, 16): boosts of the rational point without first-order tachyon."""
    x, y, n, _ = pot.tachyonic(pot.mod.rational)
    return cr.safe_space(np.einsum("ni,na->nia", x, y).reshape(len(x), -1)), int(n.sum())


def rays(pot, point, dirs, top=3., step=.02):
    """Distance to the first tachyon along each boost direction (inf beyond top)."""
    out = []
    for k in dirs:
        k = k.reshape(8, 2) / np.linalg.norm(k)
        t = step
        while t < top and pot.gap(pot.mod.boost(point, t * k), .02) > 0:
            t += step
        lo, hi = t - step, t
        if t >= top:
            out.append(math.inf)
            continue
        for _ in range(8):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if pot.gap(pot.mod.boost(point, mid * k), .02) > 0 else (lo, mid)
        out.append(lo)
    return np.array(out)


def climb(pot, point, u, steps=60, bound=5.5, wall=2e-3):
    """Lower V (raise I) with boosts in the span of the rows of u (r x 16), staying tachyon free.

    Newton with the sign of the Hessian corrected; stops at a stationary point or at the wall."""
    val, g, h, _ = pot(point, bound, 2)
    for _ in range(steps):
        gu = u @ g.ravel()
        w, v = np.linalg.eigh(u @ h.reshape(16, 16) @ u.T)
        if np.linalg.norm(gu) < 1e-4 * max(1, abs(w).max()):
            return val, point, "stationary", w
        s = v @ (v.T @ gu / np.maximum(abs(w), 1.))
        s *= min(1, .3 / np.linalg.norm(s))
        while True:
            new = pot.mod.boost(point, (s @ u).reshape(8, 2))
            if pot.gap(new, .02) > wall:
                now = pot(new, bound, 2)
                if now[0] > val:
                    break
            s = s / 2
            if np.linalg.norm(s) < 1e-4:
                return val, point, "wall" if pot.gap(point, .02) < .05 else "stuck", w
        point, (val, g, h, _) = new, now
    return val, point, "steps exhausted", w


def newton(pot, point, u, steps=14, bound=5.5):
    """Plain Newton steps for a stationary point of V in the span of the rows of u."""
    for _ in range(steps):
        val, g, h, _ = pot(point, bound, 2)
        gu, hu = u @ g.ravel(), u @ h.reshape(16, 16) @ u.T
        if np.linalg.norm(gu) < 1e-4:
            return val, point, "stationary", np.linalg.eigvalsh(hu)
        s = -np.linalg.solve(hu, gu)
        s *= min(1, .15 / np.linalg.norm(s))
        while pot.gap(new := pot.mod.boost(point, (s @ u).reshape(8, 2)), .02) < 1e-3:
            s = s / 2
            if np.linalg.norm(s) < 1e-4:
                return val, point, "wall", np.linalg.eigvalsh(hu)
        point = new
    return val, point, "steps exhausted", np.linalg.eigvalsh(hu)


def model():
    return next(x for x in json.loads(cr.eo.DATA.with_name("e6_charge_rule.json").read_text())
                if x["index"] == 2532)


def neutral():
    """delta.I mod 1 for the basis of I (exact); a gravitino would need all of them to be 0."""
    import verify_2532 as v
    _, g, _ = v.metric()
    return [v.dot(r, model()["d"]) / 2 % 1 for r in g]


def plane_point(mod, w):
    """Point whose right plane is spanned by the rows of w (coordinates of N)."""
    gram, w = vm.num(mod.gram), np.array(w, float)
    s, u = np.linalg.eigh(-w @ gram @ w.T)
    return vm.point_from(mod, gram @ w.T @ u / np.sqrt(s))


def keep(pot, point, vectors):
    """Orthonormal rows (r, 16): boosts at `point` that keep the given roots massless."""
    if not vectors:
        return np.eye(16)
    _, s, w = np.linalg.svd(np.array(vectors) @ pot.mod.gi @ point[0])
    return np.array([np.outer(a, b).ravel() for a in w[(s > 1e-6).sum():] for b in np.eye(2)])


def random_point(pot, point, u, rng, low, high):
    while True:
        k = rng.normal(size=len(u))
        k *= rng.uniform(low, high) / np.linalg.norm(k)
        new = pot.mod.boost(point, (k @ u).reshape(8, 2))
        if pot.gap(new, .02) > .02:
            return new


def engine(orb):
    """(tachyons, sectors where the exact engine and the Hamiltonian enumeration differ, Weyl)."""
    import e6_region_610 as rg
    import verify_610_hamiltonian as vh
    import verify_2532 as v
    x = model()
    ref = orb.gram_l - orb.gram_r                                  # basis of N as in vm.Moduli
    _, u, r = vm.fa._int_row_reduce((orb.A + vm.sp.eye(28)).tolist())
    basis = vm.sp.Matrix(u[r:])
    basis = vm.sp.Matrix(vm.fa._lll(vm.num(basis * (orb.gram_l + orb.gram_r) * basis.T)).tolist()
                         ) * basis
    assert (basis * ref * basis.T).tolist() == load()["gram"]
    orb = rg.moved(orb, basis, PLANE)
    m, split = vh.Model(orb, np.array(x["representative"]), x["eps"]), ns.Split(
        orb, x["representative"], x["eps"])
    m.seen, low, bad, ferm = Counter(), 0, [], Counter()
    for key in itertools.product(range(4), (0, 1)):
        low += sum(ns.sector(split, *key, below=True).values())
        one, two = Counter(), Counter()
        for (q, _, r), n in ns.sector(split, *key).items():
            one[tuple(int(6 * Fr(y)) for y in q), tuple(-int(6 * Fr(y)) for y in r)] += n
        for (q, r), n in m.states(*key).items():
            two[tuple(map(int, q)), tuple(map(int, r))] += n
        split.vecs.clear()
        v.left_handed(key[0], m.states(*key), ferm)
        bad += [key] * (one != two)
        print(key, sum(one.values()), one == two, flush=True)
    return low, bad, sum(ferm.values())


def load():
    return json.loads(DATA.read_text())


def report(cache, args):
    raw = load()
    print("delta.I mod 1:", [str(x) for x in neutral()])
    if not cache:
        for p in raw["points"]:
            print({k: v for k, v in p.items() if k != "y"})
        return
    pot = energy(cache)
    mod, rng = pot.mod, np.random.default_rng(0)
    assert mod.gram.tolist() == raw["gram"]
    print("checks", pot.checks, "direct integral at the rational point", pot.direct)
    points = {p["name"]: vm.point_from(mod, p["y"]) if p["y"] else mod.rational
              for p in raw["points"]}
    for p in raw["points"]:
        q = points[p["name"]]
        val, grad, hess, _ = pot(q, 7.5, 2 if p["y"] else 0)
        print(p["name"], f"I = {val:.4f}, V/M_s^4 = {val * UNIT:.6f}, N_b - N_f = "
              f"{pot.massless(q):.1f}, lightest alpha' m^2 = {pot.gap(q):.4f}, smallest null "
              f"w_R^2 = {pot.null(q):.3f}", flush=True)
        if p["y"]:
            print("    gradient of V", f"{abs(UNIT) * np.linalg.norm(grad):.1e}", "Hessian of V",
                  (UNIT * np.linalg.eigvalsh(hess.reshape(16, 16))).round(4).tolist(), flush=True)
    sm, inner, (four, _) = raw["colour_weak"], points["inner"], safe(pot)
    if args.rays:
        for name, q, u in (("rational point, 4 safe directions", mod.rational, four),
                           ("inner point, 16 directions", inner, np.eye(16))):
            d = rays(pot, q, rng.normal(size=(40, len(u))) @ u, step=.01)
            print(name, "distance to the first tachyon: min, median, max", d.min(), np.median(d),
                  d.max(), flush=True)
    for n, kind in ((args.descend, "descent of V"), (args.stationary, "Newton")):
        for i in range(n or 0):
            q = random_point(pot, inner, keep(pot, inner, sm), rng, .05, .6)
            u = keep(pot, q, sm)
            val, q, why, w = climb(pot, q, u) if kind[0] == "d" else newton(pot, q, u)
            print(kind, i, why, f"I = {val:.4f}, V/M_s^4 = {val * UNIT:.6f}", "Hessian of I",
                  w.round(1).tolist(), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache")
    ap.add_argument("--rays", action="store_true")
    ap.add_argument("--descend", type=int)
    ap.add_argument("--stationary", type=int)
    ap.add_argument("--engine", action="store_true")
    args = ap.parse_args()
    report(args.cache, args)
    if args.engine:
        print("exact engine at PLANE (tachyons, different sectors, Weyl):", engine(
            pickle.loads((Path(args.cache) / "orb0.pkl").read_bytes())["orb"]))
