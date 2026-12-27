"""Independent recheck of R6121: the integral I in y_t = g_st^3 alpha' |s s'| I / 4 pi^2.

Nothing is imported from e6_top_s5c.py. Differences:
* one ordering of the fields over the whole x and w planes, by Monte Carlo (there: six orderings,
  tau in the fundamental domain of SL(2, Z), fixed nodes). tau and the point t of the torus are
  computed from x and w: tau = i K(1 - x) / K(x) by the arithmetic-geometric mean and
  u = R_F(w, w - 1, w - x), a Carlson integral, because w = 1 / sn(u)^2.
* the momenta of N = E8(2) are explicit vectors of E8: the sum over the lattice is a finite sum
  of products of eight one-dimensional sums, exact at any tau (there: a list cut at n^2/2 = 9).
* the image factor of the theta^2 field is reduced by hand to theta_1(t)^-2.
* the exponents of the right side are rebuilt from the H-momenta and the D4 momenta, with one
  root of height 3 for each picture change; the coefficients of the currents come from
  8 x 8 matrices of so(8).
Taken from the data of the other script: charges (left exponents), H-momenta, p, and the classes of
the momenta of N (three E8 vectors that reproduce its list; `main` checks all entries up to 4.5).
Normalisation by hand (report high-scale-susy.md, section 6): g_st sqrt(alpha') / 2 pi per vertex.
Run: OPENBLAS_NUM_THREADS=1 python FILE [samples] [--save]
"""

import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.special import elliprf

HERE = Path(__file__).resolve().parents[1] / "data"
OUT = HERE / "e6_top_recheck.json"
PI = np.pi
KMAX = 24


# ------------------------------------------------------------------ right side
CARTAN = np.array([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])
SIMPLE = np.array([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])
# simple roots 1, 3, 4 are the ends of the diagram: in the labels of the model the centre is 2


def so8(root):
    """8 x 8 matrix of a root +-e_i +- e_j (indices 0..3 and 4..7 = minus), tr E E^+ = 2."""
    at = [i if x > 0 else i + 4 for i, x in enumerate(root) if x]
    i, j = at
    m = np.zeros((8, 8))
    m[i, (j + 4) % 8], m[j, (i + 4) % 8] = 1, -1
    return m


def currents():
    """|coefficients| of the two currents: the cyclic element J1 and the null vectors of height 3
    (mod 6) that commute with it."""
    roots = [r for r in itertools.product((-1, 0, 1), repeat=4) if sum(map(abs, r)) == 2]
    height = {r: round(sum(np.linalg.solve(SIMPLE.T.astype(float), r))) for r in roots}
    top = max(roots, key=height.get)
    mark = dict(zip([*map(tuple, SIMPLE.tolist()), tuple(-x for x in top)], (1, 2, 1, 1, 1),
                    strict=True))
    j1 = sum(np.sqrt(m / 6) * so8(r) for r, m in mark.items())
    # signs of the simple generators are free: the marks make J1 semisimple with J1^6 ~ constant
    three = [r for r in roots if (height[r] - 3) % 6 == 0]
    com = np.array([(j1 @ so8(r) - so8(r) @ j1).ravel() for r in three]).T
    _, s, v = np.linalg.svd(com)
    null = v[(s > 1e-9).sum():]
    # invariant form tr(A B): isotropic lines
    mats = [sum(c * so8(r) for c, r in zip(x, three, strict=True)) for x in null]
    g = np.array([[np.trace(a @ b) for b in mats] for a in mats])
    line = [z * null[0] + null[1] for z in np.roots([g[0, 0], 2 * g[0, 1], g[1, 1]])]
    line = [x / np.linalg.norm(x) for x in line]
    return sorted(mark.values()), len(three), len(null), [np.abs(x) for x in line]


def right(fields, pictures=(3, 4)):
    """Exponents of the right side: every possible choice of the two currents."""
    metric = np.linalg.inv(CARTAN)
    r = np.array([[float(Fr(x)) for x in f["H-momentum"]] for f in fields])
    p = np.array([[float(Fr(x)) for x in f["p"]] for f in fields])
    # weights: A2 part of p (2 numbers) and D4 part (4 numbers)
    a2 = np.array([[2, 1], [1, 2]]) / 3
    roots = [c for c in itertools.product(range(-2, 3), repeat=4)
             if np.array(c) @ CARTAN @ np.array(c) == 2]
    one = [c for c in roots if (sum(c) - 1) % 6 == 0]
    three = [c for c in roots if (sum(c) - 3) % 6 == 0]
    found = {}
    i, j = pictures
    for swap, a, b in itertools.product((0, 1), one, three):
        planes = {i: (0, a), j: (2, b)} if not swap else {i: (2, b), j: (0, a)}
        h, q = r.copy(), p.copy()
        h[:2] += .5
        good = True
        for k, (plane, root) in planes.items():
            w = np.array(root) @ CARTAN
            good &= abs(1 + r[k, plane] + w @ metric @ p[k, 2:]) < 1e-9     # simple contraction
            h[k, plane] += 1
            q[k, 2:] += w
        if not good or abs(h.sum(0)).max() > 1e-9 or abs(q.sum(0)).max() > 1e-9:
            continue
        ghost = np.array([0. if k in pictures else -.5 if k < 2 else -1. for k in range(5)])
        m = (q[:, :2] @ a2 @ q[:, :2].T + q[:, 2:] @ metric @ q[:, 2:].T + h @ h.T
             - np.outer(ghost, ghost))
        assert np.allclose(np.diag(m) / 2 - ghost + np.where(np.arange(5) < 2, .25, 0), 1)
        m[0, 1] -= .5                                                 # the spin fields of 4D
        m[1, 0] -= .5
        np.fill_diagonal(m, 0)
        assert np.allclose(m.sum(1), -2)
        root = planes[i][1] if not swap else planes[j][1]
        mark = 2 if root == (0, 1, 0, 0) else 1                       # the centre of the diagram
        found.setdefault(tuple((m + 0.).round(9).ravel().tolist()), []).append(np.sqrt(mark / 6))
    return found


# ------------------------------------------------------------------ lattice sum with E8 vectors
def e8_roots():
    out = [r for r in itertools.product((-1, 0, 1), repeat=8) if sum(map(abs, r)) == 2]
    out += [tuple(np.array(s) / 2) for s in itertools.product((-1, 1), repeat=8)
            if np.prod(s) == 1]
    return np.array(out, float)


def lattice(g, p, m, tau, t):
    """sum over E in E8 + g/2 of (-1)^(E.m) exp(i pi tau E^2 + 2 pi i t E.p)."""
    k = np.arange(-KMAX, KMAX + 1)
    total = 0
    for c, eps in itertools.product((0, .5), (0, 1)):
        prod = 1
        for i in range(8):
            x = k + g[i] / 2 + c
            y = (1j * PI * tau[:, None] * x**2 + 2j * PI * t[:, None] * x * p[i]
                 + 1j * PI * x * m[i] + 1j * PI * eps * k)
            prod = prod * np.exp(y).sum(1)
        total = total + prod / 2
    return total


def lattice_list(g, p, m, cut):
    """{(E^2, E.p): sum of signs} relative to the first vector, by enumeration of E8."""
    near = np.vstack([np.zeros((1, 8)), e8_roots()])
    vec = near
    for _ in range(3):
        vec = np.unique((vec[:, None] + near[None]).reshape(-1, 8), axis=0)
        vec = vec[((vec + g / 2) ** 2).sum(1) <= cut + 1e-9 + 3]
    e = vec + g / 2
    n = (e**2).sum(1)
    e, n = e[n <= cut + 1e-9], n[n <= cut + 1e-9]
    phase = np.exp(1j * PI * e @ m)
    phase = (phase / phase[0]).real.round()
    out = {}
    for a, b, s in zip(n, e @ p, phase, strict=True):
        key = (round(float(a), 3), round(float(b), 3) + 0.)
        out[key] = out.get(key, 0) + int(s)
    return {k: v for k, v in out.items() if v}


# ------------------------------------------------------------------ the integrand
def agm(a, b):
    for _ in range(40):
        a, c = (a + b) / 2, np.sqrt(a) * np.sqrt(b)
        b = np.where((c / a).real < 0, -c, c)
    return a


def geometry(x, w):
    """tau, t, theta_3^2, theta_1(t) with the fields at 0, x, 1, infinity and w = 1/sn^2(2 K t)."""
    k = PI / 2 / agm(np.ones_like(x), np.sqrt(1 - x))
    kp = PI / 2 / agm(np.ones_like(x), np.sqrt(x))
    tau = 1j * kp / k
    t = elliprf(w, w - 1, w - x) / (2 * k)
    n = np.arange(-KMAX, KMAX) + .5
    th1 = (np.exp(1j * PI * tau[:, None] * n**2 + 2j * PI * n * t[:, None])
           * (-1) ** np.arange(2 * KMAX)).sum(1) * 1j
    return tau, t, 2 * k / PI, th1


def integrand(x, w, left, right_, vectors):
    """Order (a, b, c, d) of the twist fields at 0, x, 1, infinity; e at w; all in this order.
    Left N part: E8 sum / (theta_3^8 x (1 - x)) sqrt(2) Y^(-1/2), Y = 4 theta_1(t)^4 w (w - 1)
    (w - x) / (theta_3^4 x (1 - x)): the invariant combination of e^(ipX) and e^(-ipX), p^2 = 1."""
    tau, t, th32, th1 = geometry(x, w)
    s = lattice(*vectors, tau, t)

    def power(m, z=1):
        logs = [np.log(x), np.log(1 - x), np.log(w), np.log(w - x), np.log(w - 1)]
        return sum(m[i, j] * v for (i, j), v in zip(((0, 1), (1, 2), (0, 4), (1, 4), (2, 4)), logs,
                                                    strict=True))
    root = np.exp(-(np.log(w) + np.log(w - 1) + np.log(w - x) + np.log(x) + np.log(1 - x)) / 2)
    return (np.sqrt(2) / 2 * s * root / (th32**3 * th1**2)
            * np.exp(power(left) + np.conj(power(right_))))


def jumps(args):
    """Largest |f(+)/f(-) - 1| across the cuts of x and w: the integrand must be single-valued."""
    e = 1e-9j
    pts = [(-.7 + 0j, .4 + .9j), (-3.1 + 0j, -.6 - .8j), (1.8 + 0j, .3 - .7j), (5. + 0j, 2 + 3j)]
    worst = 0
    for x, w in pts:
        f = [integrand(np.array([x + d]), np.array([w]), *args)[0] for d in (e, -e)]
        worst = max(worst, abs(f[0] / f[1] - 1))
    for x, w in ((.4 + .6j, -1.3 + 0j), (.4 + .6j, .55 + 0j), (.4 + .6j, .2 + 0j),
                 (.4 + .6j, -.5 + .6j), (.4 + .6j, .1 + .6j), (.4 - .9j, -2 - .9j)):
        f = [integrand(np.array([x]), np.array([w + d]), *args)[0] for d in (e, -e)]
        worst = max(worst, abs(f[0] / f[1] - 1))
    return worst


# ------------------------------------------------------------------ Monte Carlo
POW = (.25, .6, 1.2)


def draw(rng, centres):
    """One point per row, from an equal mixture of densities a/pi r^(2a-2)/(1+r^2a)^2 about
    the centres (all of them integrable at the centre and at infinity); returns the density."""
    n = centres.shape[0]
    pick, a = rng.integers(centres.shape[1], size=n), np.array(POW)[rng.integers(len(POW), size=n)]
    u = rng.random(n)
    r = (u / (1 - u)) ** (1 / (2 * a))
    z = centres[np.arange(n), pick] + r * np.exp(2j * PI * rng.random(n))
    dens = 0
    for c in centres.T:
        d = abs(z - c)
        for b in POW:
            dens = dens + b / PI * d ** (2 * b - 2) / (1 + d ** (2 * b)) ** 2
    return z, dens / len(POW) / centres.shape[1]


def integrate(args, samples, seed=1, chunk=10000):
    rng = np.random.default_rng(seed)
    parts = []
    for _ in range(samples // chunk):
        x, p = draw(rng, np.tile([0j, 1.], (chunk, 1)))
        w, q = draw(rng, np.c_[np.zeros(chunk, complex), np.ones(chunk), x])
        with np.errstate(all="ignore"):
            f = integrand(x, w, *args) / (p * q)
        bad = ~np.isfinite(f)
        parts.append((np.where(bad, 0, f).mean(), bad.sum()))
    z = np.array([a for a, _ in parts])
    err = np.sqrt((z.real.var() + z.imag.var()) / len(z))
    return z.mean(), err, int(sum(b for _, b in parts))


VECTORS = (np.array([-1., 0, -1, 0, 0, 0, 0, 0]), np.array([-.5, .5, .5, -.5, -.5, -.5, -.5, -.5]),
           np.array([-1., 0, -1, 1, 0, 1, 0, 0]))
ORDER = [3, 4, 0, 1, 2]                                               # s, s', Q, u^c; H_u at w


def setup(check=False):
    old = json.loads((HERE / "e6_top_s5c.json").read_text())
    fields = [old["fields"][str(i)] for i in old["couplings"][0]["fields"]]
    exps = [right(fields, p) for p in ((3, 4), (2, 4), (2, 3))]
    (m, c), = exps[0].items()                                         # one term only
    assert all(list(x.items()) == [(m, c)] and len(c) == 1 for x in exps)
    lines = currents()[3]
    assert np.allclose(lines, 1 / np.sqrt(6))
    if check:
        want = {(a, b + 0.): s for a, b, s in old["tables"][0]["theta"]["3 4 0 1"] if a <= 4.6}
        got = lattice_list(*VECTORS, 4.6)
        sign = np.sign(got[.5, 0.] * want[.5, 0.])
        assert {k: sign * v for k, v in got.items()} == want
    left, at = np.array(old["tables"][0]["left"]), np.ix_(ORDER, ORDER)
    return (left[at], np.array(m).reshape(5, 5)[at], VECTORS), c[0] / np.sqrt(6)


def main(argv):
    n = [int(float(x)) for x in argv if x[0] != "-"]
    args, c = setup(True)
    print("right coefficient", c, 1 / np.sqrt(18), "cuts", jumps(args), flush=True)
    z, err, bad = integrate(args, n[0] if n else 200000)
    out = {"samples": n[0] if n else 200000, "discarded": bad, "right coefficient": c,
           "I": abs(z) * c, "error (1 sigma)": err * c, "y_t / (g_st^3 alpha' s s')":
           [abs(z) * c / 4 / PI**2, err * c / 4 / PI**2], "R6121": [78.29, 1.983]}
    print(json.dumps(out, indent=1))
    if "--save" in argv:
        OUT.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
