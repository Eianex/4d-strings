"""The tachyon-free region of model 610 is the neighbourhood of a supersymmetric boundary.

Notation of e6_vacuum_moduli.py: N = {p in Gamma : theta p = -p}, signature (8, 2); a point of the
moduli space is a negative plane in N (x) R; x, y = left and right parts of a vector of N*.

`Cusp`       N*/N has one class c* of order 2 with F_{c + c*} = -F_c for every class c with integer
             c.c*, and all the classes with a tachyon have c.c* = 1/2 mod 1. If n in N + c* is null
             and |y_n| -> 0, the sum over n Z cancels: supersymmetry comes back, and the lightest
             gravitino has alpha' m^2 = 2 y_n^2.
Bound        A tachyon has |x| + |y| < 2 (sector h: x^2 = y^2 < 1) or < 1.58 (sector theta^2 h),
             and |x| |x_n| + |y| |y_n| >= |p.n| >= 1/2. So |y_n| < 1/4 excludes every tachyon. A
             boost of size s changes |y_n| by a factor between exp(-s) and exp(s).
`moved`      the exact orbifold at a rational plane. Its eight sectors are computed with the engine
             of e6_no_susy.py (`--spectrum`, 6 min each, result in ../data/e6_region_610.json).
`lead`       V = -(M^4/2) I with I = 19.54 (N_b - N_f) y_n^4 near the boundary.
`newton`     stationary points of V in the six directions that keep the whole gauge group.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/\
e6_region_610.py --cache DIR [--spectrum NAME] [--stationary STARTS] [--path] [--pocket] [--refine]
"""

import argparse
import itertools
import json
import math
import pickle
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import e6_no_susy as ns
import e6_no_susy_orbits as no
import e6_vacuum_energy as ve
import e6_vacuum_moduli as vm
import numpy as np
import sympy as sp
from scipy.special import zeta

from strings4d import front_a3 as fa

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_region_610.json"
Y6 = np.array([0, 0, 0, 0, -3, -4, 1, -2, 5, -1, -6, 0, 0, 0])
UNIT = -1 / (2 * (2 * math.pi) ** 4)                               # V/M_s^4 = UNIT * I
# coordinates of N: two null vectors with n.m = -2 (n in the class c*) and an orthogonal frame
CUSP = np.array([1, 0, 0, 0, 1, 1, 0, -1, 0, -1]) / 2
OPPOSITE = np.array([-1, 0, 0, 0, -1, -1, 0, 1, 0, -1]) / 2
THIRD = np.array([0, 0, 0, 0, 0, 0, 0, 0, 2, -1])                  # norm -12
GAUGE = np.array([[-1, -1, 0, 0, 0, 1, 0, 0, 0, 0], [1, -1, 1, -1, 1, -1, 1, -1, 0, 0]])
COLOUR_WEAK = np.array([[0, 1, 0, 0, -1, 0, 0, 1, 0, 0], [0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
                        [0, -1, 1, 0, 0, 0, 1, 0, 0, 0], [-1, -1, 0, 1, 0, 1, 0, 0, 0, 0]])
PLANES = {"gauge": np.array([OPPOSITE + 20 * CUSP + GAUGE[0] / 2, THIRD + GAUGE[1] / 2]),
          "sm": np.array([OPPOSITE + 20 * CUSP + COLOUR_WEAK[3] / 2, THIRD + COLOUR_WEAK[1] / 2])}


# ------------------------------------------------------------------ the class c*

class Cusp:
    def __init__(self, pot):
        self.pot, m = pot, pot.mod
        self.gram = vm.num(m.gram)
        self.n = np.round(CUSP @ self.gram).astype(int)               # dual coordinates
        self.star = int(m.classes(self.n[None])[0])
        h = fa._int_row_reduce(m.gram.tolist())[0]
        reps = np.array(list(itertools.product(*(range(abs(int(h[i][i]))) for i in range(10)))),
                        np.int64)
        inv = np.zeros_like(reps)
        inv[m.classes(reps)] = reps
        self.pair = (inv @ m.adj @ self.n) % m.den / m.den            # c.c* mod 1
        self.plus = m.classes(inv + self.n)                           # c -> c + c*

    def check(self):
        """(relative violation of F_{c+c*} = -F_c, classes with a tachyon, their c.c*)."""
        f, even = self.pot.f_nodes, self.pair < 1e-9
        size = abs(f).max()
        low = [np.flatnonzero((np.round(self.pot.levels[0][:, j]) > 0)
                              & (self.pot.mod.norm > -1e-9)) for j in (0, 2)]
        return (abs(f + f[self.plus])[even].max() / size, [len(x) for x in low],
                set(np.concatenate([self.pair[x] for x in low]).tolist()))

    def unique(self):
        """Classes c with F_c = -F_0."""
        f = self.pot.f_nodes
        z = int(self.pot.mod.classes(np.zeros((1, 10), int))[0])
        return np.flatnonzero(abs(f + f[z]).max(1) < 1e-6 * abs(f[z]).max()).tolist()

    def sharpen(self):
        """Impose the relation on the potential: the massless towers then cancel exactly."""
        even = self.pair < 1e-9
        for f in (self.pot.f_nodes, *self.pot.levels.values()):
            f[even] = (f[even] - f[self.plus[even]]) / 2

    def plane(self, w):
        g = w @ self.gram @ w.T
        s, u = np.linalg.eigh(-g)
        assert (s > 0).all()
        return vm.point_from(self.pot.mod, self.gram @ w.T @ u / np.sqrt(s))

    def light(self, point, bound=4.):
        """Smallest y_n^2 among the null vectors of N + c* with x^2 + y^2 <= bound."""
        x, y, c = self.pot.mod.vectors(point, bound)
        x2, y2 = (x**2).sum(1), (y**2).sum(1)
        return float(y2[(c == self.star) & (abs(x2 - y2) < 1e-6)].min(initial=np.inf))

    def gap(self, point, top=.6):
        """Smallest alpha' m^2 of the scalars of the classes with a tachyon (inf if > 4 top)."""
        return 4 * float(self.pot.tachyonic(point, top)[3].min(initial=np.inf))


def lead(net, y2):
    """Leading I at small y_n^2: sum over n Z with alternating signs, all of the strip."""
    return net * 2 * (2 * y2) ** 2 * math.gamma(2.5) * math.pi**-2.5 * 31 * zeta(5)


def origin(pot, cache):
    """(n - delta in the Narain lattice, delta^2): n is a neutral momentum of the sector h."""
    orb = no.setup(5, cache)["orb"]
    d = next(x for x in json.loads(no.DATA.read_text())["models"] if x["index"] == 610)["d"]
    delta = sp.Matrix([d]) / 2 * orb.I.basis
    n = sp.Matrix([(2 * CUSP).astype(int).tolist()]) / 2 * pot.mod.basis
    norm = (delta * (orb.gram_l - orb.gram_r) * delta.T)[0]
    return all(x.is_integer for x in n - delta), int(norm)


def fixed(pot, point):
    """Number of vectors with y = 0 that carry massless states: the same at generic points."""
    x, y, c = pot.mod.vectors(point, 2.6)
    on = (y**2).sum(1) < 1e-9
    s, out = (x[on]**2).sum(1) - pot.mod.norm[c[on]], 0
    for off, f in pot.levels.items():
        out += int(((abs(s - off) < 1e-6) & (abs(f[c[on], 3]) > .3)).sum())
    return out


def partners(rows):
    """In the sectors of theta and theta^3 the scalars of one h sector have the charges of the
    fermions of the other."""
    c = {}
    for a, al, r, *q, n in rows:
        c.setdefault((a, al, abs(r)), Counter())[tuple(q)] += n
    return all(c[a, al, 0] == c[a, 1 - al, 1] for a in (1, 3) for al in (0, 1))


# ------------------------------------------------------------------ exact spectrum

def moved(orb, basis, w):
    """orb at the point whose negative plane in N is spanned by the rational rows w."""
    form = orb.gram_l - orb.gram_r
    w = sp.Matrix([[sp.Rational(Fr(float(x)).limit_denominator(1000)) for x in r] for r in w])
    w = w * basis
    proj = sum((sp.Integer(-1) ** k * orb.A**k for k in range(6)), sp.zeros(28)) / 6
    neg = -(w * form * w.T)
    assert neg.is_positive_definite
    right = (orb.gram_r - proj * orb.gram_r * proj.T + form * w.T * neg.inv() * w * form)
    out = fa.Orbifold(6, form + right, right, orb.A, orb.h, orb.phiL, orb.phiR, orb.v)
    assert out.I.basis == orb.I.basis and out._D == orb._D and not orb.lift_z
    return out


def spectrum(name, pot, cache):
    """(massless states, number of tachyons, tachyon candidates before the projection)."""
    model = {x["index"]: x for x in json.loads(no.DATA.read_text())["models"]}[610]
    orb = moved(no.setup(5, cache)["orb"], pot.mod.basis, PLANES[name])
    split, low, out = ns.Split(orb, model["d"], model["eps"]), 0, {}
    for a, al in itertools.product(range(4), (0, 1)):
        low += sum(ns.sector(split, a, al, below=True).values())
        out[a, al] = ns.sector(split, a, al)
        split.vecs.clear()
        print((a, al), sum(out[a, al].values()), "tachyons", low, flush=True)
    return out, low, dict(no.tachyons(orb, model["d"]))


def compact(states):
    """[[a, al, helicity * 2, 6 q..., number]]; H-momenta with the same helicity are added."""
    out = Counter()
    for (a, al), s in states.items():
        for (q, _, r), n in s.items():
            out[(a, al, int(2 * r[0]), *(int(6 * x) for x in q))] += n
    return [[*k, n] for k, n in sorted(out.items())]


def counts(rows):
    """Weyl fermions, real scalars, vectors, N_b - N_f."""
    n = Counter()
    for a, _, r, *_, m in rows:
        n[abs(r)] += m * (1 if a in (0, 3) else 2)
    return n[1] // 2, n[0], n[2] // 2, 4 + n[0] + n[2] - n[1]


def multiplets(rows, spin):
    """{(l1, l2, lw, 6 Y): number} for left-handed fermions (1) or real scalars (0)."""
    raw = json.loads(no.DATA.read_text())
    gi, simple = np.array(raw["ginv"]), [np.array(f, float) for f in raw["simple"]]
    root = next(x for x in no.root_system(simple[1], gi)
                if no.even(x, next(m for m in raw["models"] if m["index"] == 610)["d"]))
    dyn = np.array([2 * gi @ s / (s @ gi @ s) for s in (*simple[2], root)])
    wt = Counter()
    for a, _, r, *q, n in rows:
        if abs(r) != spin or (spin and a in (0, 3) and r < 0):
            continue
        s = -1 if r < 0 else 1
        k = s * np.array(q) / 6
        lab = (*np.round(dyn @ k).astype(int).tolist(), round(float(Y6 @ k)))
        wt[lab] += n
        if not spin and a in (1, 2):
            wt[tuple(-x for x in lab)] += n
    out = Counter()
    for lab in wt:
        if min(lab[:3]) >= 0:
            m = sum(e * (wt[lab[0] + u, lab[1] + v, lab[2], lab[3]]
                         - wt[lab[0] + u, lab[1] + v, lab[2] + 2, lab[3]]) for (u, v), e in ns.RHO)
            if m:
                out[lab] = m
    return dict(sorted(out.items()))


def table(rows):
    ferm, scal = multiplets(rows, 1), multiplets(rows, 0)
    pairs = {}
    for name, k in (("Q", (1, 0, 1, 1)), ("u", (0, 1, 0, -4)), ("d", (0, 1, 0, 2)),
                    ("L", (0, 0, 1, -3)), ("e", (0, 0, 0, 6)), ("(3,2)_-5", (1, 0, 1, -5)),
                    ("singlet", (0, 0, 0, 0)), ("triplet", (0, 0, 2, 0)), ("octet", (1, 1, 0, 0))):
        bar = (k[1], k[0], k[2], -k[3])
        pairs[name] = (ferm.get(k, 0), ferm.get(bar, 0) if bar != k else 0)
    return {"fermions": pairs, "Higgs doublets (complex)": scal.get((0, 0, 1, 3), 0),
            "colour triplets (complex)": {y: scal.get((0, 1, 0, y), 0) for y in (2, -4)},
            "neutral real scalars": scal.get((0, 0, 0, 0), 0)}


# ------------------------------------------------------------------ the potential in the region

def frame(point, vectors, gi):
    """Orthonormal left directions orthogonal to the given vectors of N*."""
    _, s, w = np.linalg.svd(np.array(vectors) @ (gi @ point[0]))
    return w[(s > 1e-6).sum():].T


def newton(cusp, starts, seed=0, only=None):
    """Stationary points of V with the whole gauge group. Random starts near the boundary.

    only: numbers of the starts to run (the random planes do not depend on it)."""
    pot, rng = cusp.pot, np.random.default_rng(seed)
    vec, out = json.loads(vm.DATA.read_text())["gauge_x"], []
    for i in range(starts):
        a, b = rng.uniform(-.5, .5, (2, 2))
        w = np.array([OPPOSITE + rng.uniform(10, 30) * CUSP + a @ GAUGE,
                      THIRD + 2 * b @ GAUGE + rng.uniform(-1, 1) * CUSP])
        if np.linalg.eigvalsh(w @ cusp.gram @ w.T).max() > -1.5 or only and i not in only:
            continue
        point = cusp.plane(w)
        if cusp.gap(point, .02) < .05:
            continue
        why, val, g, h = "steps exhausted", np.nan, np.zeros(6), np.zeros((6, 6))
        for _ in range(16):
            if cusp.light(point, 1.) < .012:
                why = "supersymmetric boundary"
                break
            u = frame(point, vec, pot.mod.gi)
            val, g, h, _ = pot(point, 5.5, 2)
            g, h = (u.T @ g).ravel(), np.einsum("ip,iajb,jq->paqb", u, h, u).reshape(6, 6)
            if np.linalg.norm(g) < 1e-5 * max(1, abs(h).max()):
                why = "stationary"
                break
            s = -np.linalg.lstsq(h, g, rcond=1e-9)[0]
            s *= min(1, .25 / np.linalg.norm(s))
            while cusp.gap(new := pot.mod.boost(point, u @ s.reshape(3, 2)), .01) < 1e-3:
                s /= 2
                if np.linalg.norm(s) < 1e-4:
                    why = "tachyon boundary"
                    break
            else:
                point = new
                continue
            break
        rec = {"why": why, "I": float(val), "gradient": float(np.linalg.norm(g)),
               "hessian": np.linalg.eigvalsh(h).round(4).tolist(), "y_n^2": cusp.light(point),
               "gap": cusp.gap(point), "y": point[1].tolist()}
        out.append(rec)
        print(i, {k: (round(v, 6) if isinstance(v, float) else v) for k, v in rec.items()
                  if k != "y"}, flush=True)
    return out


def refine(cache):
    """The stored stationary points again with a finer independent integration (6 min once)."""
    path_ = Path(cache) / "fine610.pkl"
    if not path_.exists():
        path_.write_bytes(pickle.dumps(vm.Potential(vm.Moduli(ve.model(610, cache)), 10, 15)))
    pot = pickle.loads(path_.read_bytes())
    cusp = Cusp(pot)
    cusp.sharpen()
    vec = json.loads(vm.DATA.read_text())["gauge_x"]
    for x in json.loads(DATA.read_text())["stationary"]:
        point, moved_by = vm.point_from(pot.mod, x["y"]), []
        for _ in range(3):
            u = frame(point, vec, pot.mod.gi)
            val, g, h, _ = pot(point, 6.5, 2)
            h = np.einsum("ip,iajb,jq->paqb", u, h, u).reshape(6, 6)
            s = -np.linalg.solve(h, (u.T @ g).ravel())
            moved_by.append(float(np.linalg.norm(s)))
            point = pot.mod.boost(point, u @ s.reshape(3, 2))
        print(f"I = {val:.4f} (stored {x['I']:.4f}), Newton steps", np.round(moved_by, 5).tolist(),
              "Hessian of I", np.linalg.eigvalsh(h).round(2).tolist(), flush=True)


def path(cusp, steps=24):
    """Geodesic from the rational point to PLANES["gauge"]: (length, [(s, y_n^2, lowest m^2)])."""
    mod = cusp.pot.mod
    end = cusp.plane(PLANES["gauge"])
    x0, y0 = mod.rational
    # end in the frame of the rational point: Lorentz matrix, polar part = boost
    lam = np.vstack([np.c_[x0.T @ mod.gi @ end[0], -x0.T @ mod.gi @ end[1]],
                     np.c_[-y0.T @ mod.gi @ end[0], y0.T @ mod.gi @ end[1]]])
    u, s, vt = np.linalg.svd(lam[:8, 8:], full_matrices=False)
    rot = lam[8:, 8:]
    q, _, r = np.linalg.svd(rot)
    k = -u @ np.diag(np.arcsinh(s)) @ vt @ (q @ r).T
    size = np.linalg.norm(np.arcsinh(s))
    if np.linalg.norm(gauge_gap(mod.boost((x0, y0), k), end, mod.gi)) > 1e-6:
        k = -k
    assert np.linalg.norm(gauge_gap(mod.boost((x0, y0), k), end, mod.gi)) < 1e-6
    rows = []
    for t in np.linspace(0, 1, steps + 1):
        p = mod.boost((x0, y0), t * k)
        rows.append((float(t * size), cusp.light(p, 3.), cusp.gap(p)))
    return float(size), rows


def pocket(cusp):
    """The stored point with V = +0.0236: can the lightest h scalar be raised from there?"""
    pot, raw = cusp.pot, json.loads(vm.DATA.read_text())
    for p in raw["points"]:
        point = vm.point_from(pot.mod, p["y"])
        print(p["name"], f"y_n^2 = {cusp.light(point):.4f}, alpha' m^2 >= {cusp.gap(point):.4f}")
    point = vm.point_from(pot.mod, raw["points"][3]["y"])
    for name, u in (("ten directions that keep the SM group",
                     frame(point, raw["colour_weak_x"], pot.mod.gi)), ("all sixteen", np.eye(8))):
        new, best = vm.climb(pot, point, u, top=.1)
        print(f"   {name}: alpha' m^2 raised to {4 * best:.4f}, y_n^2 = {cusp.light(new):.4f}, "
              f"I = {pot(new, 6.5, 0)[0]:.3f}", flush=True)
    rng, reach = np.random.default_rng(0), []
    for _ in range(200):
        k, t = rng.normal(size=(8, 2)), 0.
        k /= np.linalg.norm(k)
        while t < 1 and cusp.gap(pot.mod.boost(point, (t + .005) * k), .02) > 0:
            t += .005
        reach.append(t)
    print("   distance to the tachyon in 200 random directions:", min(reach), max(reach))


def gauge_gap(p, q, gi):
    """Zero when two points have the same negative plane."""
    return p[1] @ p[1].T - q[1] @ q[1].T


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache")
    ap.add_argument("--spectrum", choices=PLANES)
    ap.add_argument("--stationary", type=int, metavar="STARTS")
    ap.add_argument("--path", action="store_true")
    ap.add_argument("--pocket", action="store_true")
    ap.add_argument("--refine", action="store_true")
    args = ap.parse_args()
    if args.refine:
        refine(args.cache)
        return
    raw = json.loads(DATA.read_text()) if DATA.exists() else {"points": {}}
    pot = vm.potential(610, args.cache)
    cusp = Cusp(pot)
    if args.spectrum:
        states, low, cand = spectrum(args.spectrum, pot, args.cache)
        raw["points"][args.spectrum] = {"plane": (2 * PLANES[args.spectrum]).astype(int).tolist(),
                                        "tachyons": low, "candidates": len(cand),
                                        "states6": compact(states)}
        DATA.write_text(json.dumps(raw, separators=(",", ":")) + "\n")
        return
    print("violation of F_{c+c*} = -F_c, tachyonic classes, their c.c*:", cusp.check(),
          "classes with F_c = -F_0:", len(cusp.unique()), flush=True)
    print("n - delta in the Narain lattice, delta^2:", origin(pot, args.cache))
    cusp.sharpen()
    if args.path:
        size, rows = path(cusp)
        print(f"geodesic of length {size:.4f}: (s, y_n^2, lowest alpha' m^2 of the h scalars)")
        for r in rows:
            print("  ", np.round(r, 4).tolist())
        return
    if args.pocket:
        pocket(cusp)
        return
    if args.stationary:
        found = newton(cusp, args.stationary)
        raw["starts"] = dict(Counter(x["why"] for x in found))
        raw["stationary"] = [x for x in found if x["why"] == "stationary"]
        DATA.write_text(json.dumps(raw, separators=(",", ":")) + "\n")
        return
    for name, p in raw["points"].items():
        print(name, "Weyl fermions, scalars, vectors, N_b - N_f:", counts(p["states6"]),
              "tachyons", p["tachyons"], "candidates", p["candidates"],
              "twisted partners", partners(p["states6"]))
        print("  ", table(p["states6"]))
    vec = json.loads(vm.DATA.read_text())
    for p in vec["points"]:
        print(p["name"], "vectors with y = 0:", fixed(pot, vm.point_from(pot.mod, p["y"])))
    for name, w in PLANES.items():
        point = cusp.plane(w)
        val, g, _, _ = pot(point, 7.5, 1)
        y2 = cusp.light(point)
        u = frame(point, vec["gauge_x" if name == "gauge" else "colour_weak_x"], pot.mod.gi)
        print(f"{name}: I = {val:.4f}, V/M_s^4 = {val * UNIT:.6f}, |dV| = "
              f"{abs(UNIT) * np.linalg.norm(g):.5f}, outside the invariant directions "
              f"{abs(UNIT) * np.linalg.norm(g - u @ (u.T @ g)):.1e}, y_n^2 = {y2:.5f}, "
              f"gravitino alpha' m^2 = {2 * y2:.4f}, "
              f"h scalars alpha' m^2 >= {cusp.gap(point):.3f}, vectors with y = 0: "
              f"{fixed(pot, point)}, "
              f"safe radius {math.log(.25 / math.sqrt(y2)):.4f}")
    print("Newton searches:", raw["starts"])
    for x in raw["stationary"]:
        point = vm.point_from(pot.mod, x["y"])
        val, g, _, _ = pot(point, 7.5, 1)
        print(f"stationary: I = {val:.5f}, V/M_s^4 = {val * UNIT:.3e}, gradient of I "
              f"{np.linalg.norm(g):.1e}, Hessian of I {x['hessian']}, y_n^2 = {x['y_n^2']:.4f}")
    for k in (20, 40, 80, 160):
        point = cusp.plane(np.array([OPPOSITE + k * CUSP, THIRD]))
        y2 = cusp.light(point, 2.)
        val = pot(point, 7., 0)[0]
        print(f"towards the boundary: y_n^2 = {y2:.5f}, I = {val:.5f}, leading "
              f"{lead(pot.massless(point), y2):.5f}")


if __name__ == "__main__":
    main()
