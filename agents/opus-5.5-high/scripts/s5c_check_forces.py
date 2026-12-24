"""Three forces of S5c with m_S = gravitino mass, second code (claimed miss: -2.9..-2.2).

Own two-loop running (gauge couplings and top Yukawa), beta coefficients from the charges of the
206 fields. Taken from the repository, not recomputed: string thresholds along the plane (-0.4x, -x)
and at the rational point, and the pair masses of the 17 solutions with random quintic couplings.
Run: python FILE decision.json v18_forces.json [--save]
"""

import json
import math
import sys

import numpy as np
from s5c_check_pairs import T3, C, orient
from s5c_check_rules import DATA, FIELDS, D, Q
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

MP, MZ, MS0, UNIT = 2.435e18, 91.19, 5.27e17, 1.22e18
RATIONAL = (-.1433, -.0952, -.1383 - .89694, -.1383 + .59814)
GI, N = np.array(D["gi"]), np.array([x[2] for x in FIELDS])

# multiplets as (dim SU(3), dim SU(2), y^2), left-handed
SM_F = [(3, 2, 1 / 36), (3, 1, 4 / 9), (3, 1, 1 / 9), (1, 2, 1 / 4), (1, 1, 1.)] * 3
DOUBLET = (1, 2, 1 / 4)
EXTRA = [(8, 1, 0)] * 2 + [(1, 3, 0)] * 2 + [(3, 2, 25 / 36)] * 2


def index(rep):
    d3, d2, y2 = rep
    t = np.array([.6 * y2 * d3 * d2, {1: 0, 2: .5, 3: 2}[d2] * d3, {1: 0, 3: .5, 8: 3}[d3] * d2])
    c = np.array([.6 * y2, {1: 0, 2: .75, 3: 2}[d2], {1: 0, 3: 4 / 3, 8: 3}[d3]])
    return t, c


def betas(chiral, scalars=(), susy=True):
    """b_i and b_ij of d g_i/dt = g_i^3 (b_i + b_ij g_j^2 / 16 pi^2) / 16 pi^2 (Machacek-Vaughn)."""
    g = np.array([0, 2, 3])
    if susy:
        b, bb = -3. * g, np.diag(-6. * g**2)
        for x in chiral:
            t, c = index(x)
            b, bb = b + t, bb + np.diag(2 * g * t) + 4 * np.outer(t, c)
        return b, bb
    b, bb = -11 / 3 * g, np.diag(-34 / 3 * g**2.)
    for x in chiral:
        t, c = index(x)
        b, bb = b + 2 / 3 * t, bb + np.diag(10 / 3 * g * t) + 2 * np.outer(t, c)
    for x in scalars:
        t, c = index(x)
        b, bb = b + t / 3, bb + np.diag(2 / 3 * g * t) + 4 * np.outer(t, c)
    return b, bb


LOW = betas(SM_F, [DOUBLET], False)
HIGH = betas([*SM_F, DOUBLET, DOUBLET, *EXTRA])
PAIR = {"D": np.array([.4, 0, 1]), "H": np.array([.6, 1, 0])}


def from_table():
    """b_i of all the massless fields at the light-Higgs locus, and k_Y / k_2."""
    for _, y in orient():
        col = np.array(D["colour roots"])[0]
        k = 2 * Q @ GI @ col / (col @ GI @ col)
        b = [N @ (y / 6) ** 2 * .6, N @ (T3 / 2.) ** 2 - 6, N @ (k / 2) ** 2 - 9]
        w = np.linalg.lstsq(Q.astype(float), y, rcond=None)[0]         # y = w . Q
        norm = 2 * w @ np.linalg.inv(GI) @ w
        yield [float(round(x, 6)) for x in b], norm
    assert C.shape[1] == 2


def rhs(t, z, b, bb, susy):
    a, y2 = 1 / z[:3], z[3] ** 2
    g = 4 * math.pi * a
    top = np.array([5.2, 6, 4] if susy else [1.7, 1.5, 2])
    dy = 6 * y2 - 16 / 3 * g[2] - 3 * g[1] - 13 / 15 * g[0] if susy else (
        4.5 * y2 - 8 * g[2] - 9 / 4 * g[1] - 17 / 20 * g[0])
    if not susy:                                     # leading two-loop terms of y_t
        dy += (-12 * y2**2 + 36 * g[2] * y2 - 108 * g[2] ** 2) / (16 * math.pi**2)
    return [*(-b / (2 * math.pi) - bb @ a / (8 * math.pi**2) + top * y2 / (32 * math.pi**3)),
            z[3] * dy / (16 * math.pi**2)]


START = [.6 * (1 - .23121) * 127.95, .23121 * 127.95, 1 / .118, .965]
SM = solve_ivp(rhs, (math.log(MZ), math.log(1e17)), START, args=(*LOW, False), rtol=1e-8,
               atol=1e-10, dense_output=True).sol


def run(ms, masses, light=()):
    """1/alpha at the string scale, or None; pairs decouple below their mass (one loop)."""
    z = SM(math.log(ms))
    z[3] *= math.sqrt(1 + 1 / 1.3**2)                                   # tan(beta) = 1.3
    off = -sum((PAIR[k[0]] * math.log(max(MS0 / UNIT / m, 1.)) for k, v in masses.items()
                for m in v if m), np.zeros(3)) / (2 * math.pi)
    z[:3] += off
    for rep, f in light:                                  # multiplets at f m_S instead of m_S
        z[:3] += index(rep)[0] * math.log(f) / (2 * math.pi)

    def hit(t, z):
        return t - math.log(MS0 * math.sqrt(8 * math.pi / max(z[1], .1)))

    def strong(t, z):
        return min(z[:3]) - 1.5
    hit.terminal = strong.terminal = True
    s = solve_ivp(lambda t, z: rhs(t, z, *HIGH, True), (math.log(ms), math.log(4e18)), z,
                  rtol=1e-7, atol=1e-9, events=(hit, strong))
    if not len(s.t_events[0]):
        return None
    a = s.y_events[0][0]
    return a, math.exp(s.t_events[0][0]), math.sqrt(8 * math.pi / a[1])


def gravitino(r, quark, dh, dw):
    a, ms, g = r
    inv = a[1] / 2 + ((-4.2734 - 4.1819 + dh) - (-3.2538 - 3.6378 + dw)) / (4 * math.pi)
    lam = ms * math.exp(-2 * math.pi * inv / 8)
    return 3 * (lam**8 * quark * g * UNIT) ** (1 / 3) / MP**2


def miss(masses, quark, d, light=()):
    def f(x):
        r = run(math.exp(x), masses, light)
        return 50. if r is None else math.log(gravitino(r, quark, *d[2:])) - x
    x = brentq(f, math.log(1e9), math.log(1e15), xtol=1e-4)
    r = run(math.exp(x), masses, light)
    return math.exp(x), r[2], r[0][0] - r[0][1] - d[0], r[0][2] - r[0][1] - d[1]


def main(args):
    print("b from the table of fields (all massless), level k_Y:", list(from_table()))
    print("b used above m_S without the 14 pairs:", HIGH[0], "+ 7 D + 7 H:",
          HIGH[0] + 7 * PAIR["D"] + 7 * PAIR["H"])
    sols = json.loads(open(args[0], encoding="utf8").read())
    old, sols = sols["forces"], sols["star"]["solutions"]
    tab = json.loads(open(args[1], encoding="utf8").read())
    tab = np.array(next(v for k, v in tab.items() if k.startswith("the plane")))
    out = {}
    for name, a in (("rational point", None), ("A = 22.6", 22.6), ("A = 25", 25.),
                    ("A = 29.5", 29.5)):
        d = RATIONAL if a is None else [np.interp(math.log(a), np.log(tab[:, 0]), tab[:, j])
                                        for j in range(1, 5)]
        x = np.array([miss(s["masses"], s["hidden 3 3bar"], d) for s in sols])
        ref = np.array([o[f"{name}, m_S = m_3/2"]["miss of 1/alpha_1, 1/alpha_3"] for o in old])
        out[name] = {"m_S": [x[:, 0].min(), x[:, 0].max()], "g_st": [x[:, 1].min(), x[:, 1].max()],
                     "miss of 1/alpha_1": [x[:, 2].min(), x[:, 2].max()],
                     "miss of 1/alpha_3": [x[:, 3].min(), x[:, 3].max()],
                     "largest difference with the stored misses": float(abs(x[:, 2:] - ref).max())}
        print(name, json.dumps(out[name], default=float), flush=True)
    d = [np.interp(math.log(25), np.log(tab[:, 0]), tab[:, j]) for j in range(1, 5)]
    base = {"D": [.01] * 7, "H": [.01] * 7}
    for name, m, q in (("all pairs at 0.01", base, .003),
                       ("all pairs at M_s", {"D": [1.] * 7, "H": [1.] * 7}, .003),
                       ("one D at 1e-6", {"D": [.01] * 6 + [1e-6], "H": [.01] * 7}, .003),
                       ("one H at 1e-6", {"D": [.01] * 7, "H": [.01] * 6 + [1e-6]}, .003),
                       ("hidden pair 1e-4", base, 1e-4)):
        out[name] = miss(m, q, d)
        print(name, [float(f"{t:.4g}") for t in out[name]])
    tri, xy = [((1, 3, 0), 1 / 3)] * 2, [((3, 2, 25 / 36), 3.)] * 2
    for name, light in (("triplets at m_S / 3", tri), ("(3,2) pair at 3 m_S", xy),
                        ("both", tri + xy), ("the opposite of both", [
                            (r, 1 / f) for r, f in tri + xy])):
        x = np.array([miss(s["masses"], s["hidden 3 3bar"], d, light) for s in sols])[:, 2:]
        out[f"A = 25, {name}"] = x = [x[:, 0].min(), x[:, 0].max(), x[:, 1].min(), x[:, 1].max()]
        print(name, "miss of 1/alpha_1 (min, max), 1/alpha_3 (min, max)", np.round(x, 2))
    if "--save" in args:
        (DATA / "s5c_check_forces.json").write_text(json.dumps(out, indent=1, default=float) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
