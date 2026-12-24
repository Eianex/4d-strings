"""S5c, point 3: masses of the leftovers by mechanism of supersymmetry breaking, and the forces.

Units: m = m_3/2. Two kinds of leftovers (e6_v21_fields.json):
  U  octet 1, triplet 1: untwisted, H-momentum (0, 0, -1). Kahler metric 1 / Y and the holomorphic
     term of SO(2, n): hep-ph/9508258, eqs. (55)-(59). Fermion mass mu, scalars 0 and 2 (m^2+mu^2).
  X  octet 2, triplet 2, (3,2) pair: sector theta^3, H-momentum (-1/2, 0, -1/2), metric Y^(-1/2).
     No holomorphic term without vevs, so mu / m is an unknown number, drawn in RANGE.
`check`   formulas against the supergravity potential, derived with numbers.
`orders`  lowest order of the masses in W and in the Kahler potential on the 17 vevs; size of the
          terms of order 18 and of the residual V; charges of the leftovers under broken U(1).
`draws`   the mechanisms of the report, tests A and B.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE JOINT.json
"""

import json
import math
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "data" / "e6_s5c_soft_masses.json"
RANGE, BMAX, N = (.01, 1.), 3., 20000
EX = ("octet 1", "octet 2", "triplet 1", "triplet 2", "(3,2) pair")
NAMES = ("dilaton", "moduli", "mixture", "condensate", "anomalous U(1)")
CAS = {"octet 1": (0, 0, 3), "octet 2": (0, 0, 3), "triplet 1": (0, 2, 0), "triplet 2": (0, 2, 0),
       "(3,2) pair": (5 / 12, 3 / 4, 4 / 3), "Q": (1 / 60, 3 / 4, 4 / 3), "u": (4 / 15, 0, 4 / 3),
       "d": (1 / 15, 0, 4 / 3), "L": (3 / 20, 3 / 4, 0), "e": (3 / 5, 0, 0)}
SCALAR = {"Q": (1 / 10, 3 / 2, 1), "u": (4 / 5, 0, 1 / 2), "d": (1 / 5, 0, 1 / 2),
          "L": (3 / 10, 1 / 2, 0), "e": (3 / 5, 0, 0)}                  # three families


# ------------------------------------------------------------------ supergravity with numbers
def potential(w, x):
    """V of S, T, U, C1, C2 (metric of SO(2, 4)) and a pair of theta^3; w: W and dW/dS, dT, dU."""
    s, t, u, a, b, p, q = x

    def kahler(v, c):
        y = (v[1] + c[1]) * (v[2] + c[2]) - (v[3] + c[4]) * (c[3] + v[4])
        return -np.log(v[0] + c[0]) - np.log(y) + (v[5] * c[5] + v[6] * c[6]) / np.sqrt(y)
    h, n, e = 1e-3, 7, np.eye(7)
    c = x.conj()

    def d(f, i):
        return (f(h * e[i]) - f(-h * e[i])) / 2 / h
    k = np.array([d(lambda y: kahler(x + y, c), i) for i in range(n)])
    m = np.array([[d(lambda y, i=i: d(lambda z: kahler(x + z, c + y), i), j) for j in range(n)]
                  for i in range(n)])
    ww = w[0] + w[1] * (s - 1) + w[2] * (t - 1) + w[3] * (u - 1)
    dw = np.r_[w[1:4], 0, 0, 0, 0] + k * ww
    return (np.exp(kahler(x, c)) * (dw @ np.linalg.solve(m.T, dw.conj()) - 3 * abs(ww)**2)).real


def check(seed=1):
    """V = 0 at the origin with random F: masses of C1, C2 and of the theta^3 scalar."""
    rng = np.random.default_rng(seed)
    f = rng.normal(size=3) + 1j * rng.normal(size=3)                    # F_i / (sqrt(3) m), units
    f /= np.linalg.norm(f)
    # canonical F^i = e^(K/2) (S + S*) conj(D_i W); D_i W = W_i - W / 2 for S = T = U = 1
    dw = math.sqrt(3) * f / 2
    w, x0 = np.r_[1, dw + .5], np.array([1, 1, 1, 0, 0, 0, 0], complex)
    v0, m2, h = potential(w, x0), 1 / 8, 2e-2

    def second(vec):
        v = np.array(vec, complex) * h
        return (potential(w, x0 + v) + potential(w, x0 - v) - 2 * v0) / 2 / h**2
    # canonical C = field / 2 (metric 1 / 4) and 1 / 2 for the theta^3 one (metric 1 / sqrt 4)
    got = [second([0, 0, 0, 1, 0, 0, 0]) * 4 / m2, second([0, 0, 0, 1, 1, 0, 0]) * 2 / m2,
           second([0, 0, 0, 1, -1, 0, 0]) * 2 / m2, second([0, 0, 0, 0, 0, 1, 0]) * 2 / m2]
    cos2 = abs(f[1])**2 + abs(f[2])**2
    mu = 1 + math.sqrt(3) * (f[1] + f[2])
    both = 1 - 3 * cos2 + abs(mu)**2
    want = [both, 2 * both, 0, 1 - 1.5 * cos2]
    return {"V0": v0 / m2, "potential": got, "formulas": want}


# ------------------------------------------------------------------ masses
class Run:
    """One loop from M_s to m_S, equal couplings at M_s."""

    def __init__(self, g_st, ratio, b):
        self.a0, self.t, self.b = 8 * math.pi / g_st**2, math.log(ratio), np.array(b)
        self.a = self.a0 + self.b * self.t / 2 / math.pi                 # 1 / alpha at m_S
        u = np.linspace(0, self.t, 400)[:, None]
        al = 1 / (self.a0 + self.b * u / 2 / math.pi)
        r = al * self.a0                                                 # M_a / M_a(M_s)
        self.grow = np.trapezoid(al, u, axis=0) / math.pi                # d ln mu per Casimir
        self.square = 2 * np.trapezoid(al * r**2, u, axis=0) / math.pi     # 8 g^2 M^2 / 16 pi^2
        self.lin = 2 * np.trapezoid(al * r, u, axis=0) / math.pi

    def fermion(self, k, mu):
        return mu * math.exp(np.dot(CAS[k], self.grow))

    def soft(self, k, m2, gaugino):
        return m2 + abs(gaugino)**2 @ (self.square * CAS[k])

    def b_term(self, k, b, gaugino):
        return b - gaugino @ (self.lin * CAS[k])


def effective(run, k, mu, m2, bterm, gaugino):
    """ln of the effective mass; nan if a scalar is tachyonic at m_S."""
    f = run.fermion(k, abs(mu))
    s, b = run.soft(k, m2, gaugino) + f**2, abs(run.b_term(k, bterm, gaugino)) * f
    with np.errstate(invalid="ignore"):
        lo = np.where(s - b > 0, s - b, np.nan)
        return 2 / 3 * np.log(f) + (np.log(lo) + np.log(s + b)) / 12


def mechanism(name, rng, run, big, n=N, top=RANGE[1], lam=None):
    """ln(mass / m) of the leftovers and of the rest. lam: {leftover: complex mass / m} of part 2,
    added to mu for the untwisted ones and in place of mu for the theta^3 ones."""
    c2 = {"dilaton": np.zeros(n), "moduli": np.ones(n)}.get(name, rng.random(n))
    c, s = np.sqrt(c2), np.sqrt(1 - c2)
    ang, ph = rng.random(n) * math.pi / 2, np.exp(2j * math.pi * rng.random((2, n)))
    f = math.sqrt(3) * c * (ph[0] * np.cos(ang) + ph[1] * np.sin(ang))
    gaugino = np.outer(np.full(n, big) if "condensate" in name else math.sqrt(3) * s,
                       np.ones(3)) + run.b / 4 / math.pi / run.a0
    out, mu = {}, 1 + f
    v0 = big**2 + 3 * c2 - 3 if name == "condensate, V > 0" else 0.       # sum |F|^2 - 3
    both = 1 - 3 * c2 + abs(mu)**2 + v0
    tree = {"U scalar": both, "theta^3 scalar": 1 - 1.5 * c2 + v0, "U fermion": abs(mu)}
    for k in ("octet 1", "triplet 1"):
        m1 = mu + lam[k] if lam else mu
        two = both - abs(mu)**2 + abs(m1)**2
        out[k] = effective(run, k, m1, 1 - 3 * c2 + v0, two / abs(m1), gaugino)

    def unknown():
        size = np.exp(rng.uniform(math.log(RANGE[0]), math.log(top), n))
        return size, rng.random(n) * BMAX * np.exp(2j * math.pi * rng.random(n))
    for k in ("octet 2", "triplet 2", "(3,2) pair"):
        mu2, b = unknown()
        mu2 = abs(lam[k]) if lam else mu2
        out[k] = effective(run, k, mu2, 1 - 1.5 * c2 + v0, b, gaugino)
        out["mu " + k] = np.log(mu2)
    rest = {}
    for k, a in (("gluino", 2), ("wino", 1)):
        rest[k] = np.log(abs(gaugino[:, a]) * run.a0 / run.a[a])
    mh = unknown()[0]
    rest["higgsino"] = np.log(run.fermion("L", mh))
    rest["second doublet"] = np.log(2 * (run.soft("L", 1. + v0, gaugino) + mh**2)) / 2
    shift = 3 * rng.uniform(-1, 1, (5, n)) if name == "anomalous U(1)" else np.zeros((5, n))
    for (k, v), x in zip(SECTOR.items(), shift, strict=True):
        m2 = run.soft(k, 1 - 1.5 * c2 * v + v0, gaugino) + x
        rest["s" + k] = np.log(np.where(m2 > 0, m2, np.nan)) / 2
    return out, rest, tree


# share of the light families in sectors that turn plane 3 (theta, theta^3, theta^5); from `orders`
SECTOR = {"Q": 1., "u": 1., "d": 1., "L": 1., "e": 1.}


def shift_of(masses):
    from e6_high_scale import PART
    part = PART | {"s" + k: np.array(v) for k, v in SCALAR.items()}
    return sum(np.outer(v, part[k]) for k, v in masses.items() if k in part) / 2 / math.pi


def judge(forces, c):
    r = forces(np.nan_to_num(c, nan=99.))                               # (draws, n, 3)
    ok = (abs(r[..., :2]) < 2).all(-1)
    return ok, r


def draws(forces, run, big, seed=5, names=NAMES, top=RANGE[1], lam=None):
    out = {}
    for name in names:
        rng = np.random.default_rng(seed)
        left, rest, tree = mechanism(name, rng, run, big, top=top, lam=lam)
        lv = {k: left[k] for k in EX}
        bad = np.isnan(np.array(list(lv.values()))).any(0)
        badb = bad | np.isnan(np.array(list(rest.values()))).any(0)
        row = {"tachyons, A": bad.mean(), "tachyons, B": badb.mean()}
        for test, c, b in (("A", shift_of(lv), bad), ("B", shift_of(lv | rest), badb)):
            ok, r = judge(forces, c)
            good = ~b
            row[test] = {"pass, by draw of the pairs": (ok & good).mean(1),
                         "outside the grid (extrapolated)": (np.array([(c[:, i] < g[0]) | (
                             c[:, i] > g[-1]) for i, g in enumerate(forces.grid)]).any(
                                 0) & good).mean(),
                         "miss 1/alpha_1 (5, 50, 95 %)": np.nanquantile(
                             r[:, good, 0], (.05, .5, .95)) if good.any() else None,
                         "miss 1/alpha_3 (5, 50, 95 %)": np.nanquantile(
                             r[:, good, 1], (.05, .5, .95)) if good.any() else None,
                         "in the passing draws: mu (3,2), mu triplet 2, their ratio (5, 50, 95 %)":
                         [np.exp(np.quantile(y[ok[0] & good], (.05, .5, .95))) for y in (
                             left["mu (3,2) pair"], left["mu triplet 2"],
                             left["mu (3,2) pair"] - left["mu triplet 2"])] if (
                                 ok[0] & good).any() else None,
                         "best miss 1/alpha_1": np.nanmax(r[:, good, 0]) if good.any() else None}
        # added after the rule: octet 1 and triplet 1 at the best place of the box
        free, ok = np.isnan(np.array([lv[k] for k in ("octet 2", "triplet 2", "(3,2) pair")])).any(
            0), False
        for a in (-1, 0, 1):
            c = shift_of(lv | {"octet 1": np.full(N, a * math.log(3)),
                               "triplet 1": np.full(N, -math.log(3))})
            ok = ok | (judge(forces, c)[0] & ~free)
        row["A with octet 1, triplet 1 at their best"] = ok.mean(1)
        row["median mass / m"] = {k: float(np.exp(np.nanmedian(v))) for k, v in (
            lv | rest).items()} if not badb.all() else None
        t = (lv["triplet 1"] + lv["triplet 2"]) / 2 - lv["(3,2) pair"]
        row["triplets / (3,2) pair (5, 50, 95 %)"] = np.exp(np.nanquantile(
            t, (.05, .5, .95))) if not bad.all() else None
        row["tree level"] = {k: np.quantile(v, (.05, .5, .95)) for k, v in tree.items()}
        out[name] = row
    return out


# ------------------------------------------------------------------ orders, residual, charges
def orders(c3):
    from e6_s5c_decision import OUT as DEC
    from e6_v18_family import S, Signed, T, low
    v3 = c3["verdict"]
    on, vev = v3["supports"], np.array(v3["vevs"])
    s, out = Signed(on, 3), {}
    for k, p in {"W itself": (), "octet 1": (1, 9), "octet 2": (183, 185), "triplet 1": (0, 7),
                 "triplet 2": (186, 182), "(3,2) pair": (163, 112), "octet 1 - octet 2": (1, 185),
                 "triplet 1 - triplet 2": (0, 182), "H_u H_d": (104, 204)}.items():
        out[k] = {"W": low(p, on), "Kahler": s.order(p, 6) if p else None}
    from e6_s5c_decision import W_VEC
    from e6_v21 import MOD, vector
    from scipy.optimize import Bounds, LinearConstraint, milp
    k = len(on)
    a = np.zeros((24, k + 10))
    a[:23, :k] = np.array([vector(T, S[i]) for i in on], float).T
    a[14, k] = a[15, k + 1] = 6
    a[22, k + 9] = 3
    for i, x in enumerate(MOD):
        a[16 + i, k + 2 + i] = -x
    a[23, :k] = 1
    lo, hi = np.zeros(k + 10), np.r_[np.full(k, 60.), np.full(9, 999.), 1]
    lo[k + 2:k + 9] = -999
    z = milp(np.r_[-np.log(vev), np.zeros(10)], integrality=np.ones(k + 10), bounds=Bounds(lo, hi),
             constraints=LinearConstraint(a, np.r_[W_VEC, 1], np.r_[W_VEC, np.inf]))
    n = np.round(z.x[:k]).astype(int)
    out["largest term of W"] = {"powers": dict(zip(on, n.tolist(), strict=True)),
                                "order": int(n.sum()), "product of vevs": math.exp(-z.fun),
                                "sum n^2 / v^2": float((n**2 / vev**2).sum())}
    known = json.loads(DEC.read_text())["exact"]["all"]
    bits = {i: 1 << j for j, i in enumerate([3, 5, 6, 7, 8, 9, 10, 11, 20, 21, 22, 23, 24, 25, 26,
                                             27, 28, 29, 31, 33, 35, 38, 39, 40])}
    mask = sum(bits[i] for i in on)
    out["minimal terms of W inside the 17 vevs"] = sum(b & mask == b for b in known)
    # charge outside colour, weak and Y
    roots = []
    for r in np.array(T.roots, float):
        w = r - sum(((r @ T.gi @ x) / (x @ T.gi @ x) * x for x in roots), np.zeros(14))
        if w @ T.gi @ w > 1e-9:
            roots.append(w)
    y = np.linalg.solve(T.gi, np.array(T.hyper([S[i] for i in on])[0], float))
    norm = {}
    for f in (163, 112, 1, 183, 0, 186):
        q = T.q[f].astype(float)
        q -= sum((q @ T.gi @ x) / (x @ T.gi @ x) * x for x in [*roots, y])
        norm[f] = float(q @ T.gi @ q)
    out["norm^2 of the charge under the broken U(1)"] = norm
    out["sectors a of Q, u, e, d, L"] = {k: [int(T.a[i]) for i in v] for k, v in {
        "Q": (128, 132, 198), "u": (146, 155, 157), "e": (193, 200, 201),
        "d": (49, 52, 55, 66, 69, 72, 80, 88, 91, 171),
        "L": (16, 24, 26, 29, 31, 33, 40, 42, 44, 118, 204)}.items()}
    return out


def main(path):
    import e6_high_scale as hs
    import e6_v18_forces as vf
    from e6_s5c_soft_forces import Forces
    c3 = json.loads(Path(path).read_text())["candidate 3"]
    out = {"check": [check(i) for i in (1, 2, 3)], "orders": orders(c3)}
    print(json.dumps(out, default=lambda y: np.asarray(y).tolist(), indent=1), flush=True)
    for k, v in out["orders"]["sectors a of Q, u, e, d, L"].items():
        SECTOR[k] = float(np.mean(np.array(v) % 2))
    vf.content(0)
    d = c3["verdict"]["draws"][0]
    run = Run(d["g_st"], 5.27e17 * d["g_st"] / d["m_S"], hs.FULL[0])
    big = 1 + 4 * math.pi / 3 * vf.lam(run.a0, 1., *c3["thresholds"][2:])[1]
    out |= {"1/alpha at M_s, m_S": [run.a0, run.a], "F of the dilaton from the condensate": big,
            "mechanisms": draws(Forces(), run, big)}
    out["added after the rule: |mu| / m up to another ceiling, pass in A and B"] = {
        f"{top}": {k: [v[x]["pass, by draw of the pairs"] for x in "AB"] for k, v in draws(
            Forces(), run, big, top=top).items()} for top in (.1, .34, 3.)}
    out["added after the rule"] = draws(Forces(), run, big, names=("condensate, V > 0",))
    w = out["orders"]["largest term of W"]
    unit, mp = 1.22e18 * d["g_st"], 2.435e18
    out["order 18: coefficient, W / M_P^2, leftover mass, sqrt F (GeV), V / (m M_P)^2"] = [
        [c, c * w["product of vevs"] * unit**3 / mp**2, c * w["product of vevs"] * unit,
         math.sqrt(x := c * w["product of vevs"] * math.sqrt(w["sum n^2 / v^2"])) * unit,
         (x * unit**2 / d["m_S"] / mp)**2] for c in (1., 1.3**15, (1.41 * 1.38)**15)]
    f, c0 = Forces(), np.zeros((1, 3))
    step = np.array([(f(.3 * e[None]) - f(c0))[:, 0, :2] for e in np.eye(3)]) / .3
    from e6_high_scale import PART
    part = np.array([PART["octet 1"], PART["triplet 1"], PART["(3,2) pair"]]) / 2 / math.pi
    out["misses with equal masses; change per e-fold of one octet, one triplet, the pair"] = [
        f(c0)[:, 0, :2], np.einsum("kc,cdj->dkj", part, step)]
    need = {}
    for tri in (1 / 3, 1., 2.):
        x = np.linspace(-3, 3, 601)
        c = 2 * math.log(tri) * part[1] + x[:, None] * part[2]
        r = f(c)[..., 0]
        need[f"triplets at {tri:.2f} m: least pair mass / m for miss 1/alpha_1 > -2"] = [
            float(np.exp(x[np.argmax(y > -2)])) if (y > -2).any() else None for y in r]
    out["thresholds of the pass region"] = need
    print(json.dumps({k: out[k] for k in list(out)[2:]}, default=lambda y: np.asarray(
        y).tolist(), indent=1), flush=True)
    OUT.write_text(json.dumps(out, default=lambda y: np.asarray(y).tolist()) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
