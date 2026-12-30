# ruff: noqa: B007, B023, E501, E731, E741
"""core-leftover: is a leftover push of W good enough, or even useful, as the breaking of supersymmetry in M1 (551D40AD725A)?  (report core-leftover.md, R13980 to R13999)

units : push in string units <-> gravitino, for zero vacuum energy;  gaugino masses by anomaly and by thresholds
sizes : leftover of the stored points against the push that m_S asks, and fields that a product needs
slope : is the leftover at rest?  V(X) = min over the off fields of |dW|^2 on the surface F = 0, D = 0 (tree level, canonical metric): slope of ln |push| along the flat directions
slide : follow -grad V on that surface with F and D kept; does it stop at a push that is not zero?
forced: products made only of the values that D = 0 does not let vanish (3, 48, 59; R13620): the one kind of push that cannot slide to zero
hold  : the known pattern that stays (O'Raifeartaigh): one-loop mass of the field that carries the push, and how far gravity moves it
Tree level; coefficients of the leftover products are 0.3 x 2.5^(fields - 3) / symmetry (B: 0.22) with the relative signs of the hidden invariants.
Folders and variables as in core_review104.py (WORK holds core_dpair.json and four.pkl).
Run: SCRATCH=/tmp/m1-joint LABELS=/tmp/m1-joint/L.pkl WORK=.. PYTHONPATH=<repo>/src:<repo>/agents/opus-5.5-high/scripts python core_leftover.py <command>   (under two minutes each)
"""
import json
import sys
import time
from collections import Counter
from functools import lru_cache
from math import factorial
from pathlib import Path

import numpy as np

MS, MP, G = 1.36e18, 2.435e18, 2.5035                       # string mass unit and coupling per field of the repository; reduced Planck mass
M1TEN = Path(__file__).resolve().parents[1] / "data" / "core_m1ten.json"
grav = lambda f: f * MS**2 / 3**.5 / MP                     # gravitino mass in GeV of a push f (string units) if V = 0
W14 = ("2.0 3.0 3.0 27.0 35.1 48.0 52.0 59.1 60.0 61.1 80.0 101.2 109.0 111.0", "2.0 3.0 3.0 48.0 48.0 52.0 52.0 60.0 61.1 61.1 80.0 80.0 95.0 109.0", "3.0 10.1 27.0 35.1 48.0 52.0 59.1 60.0 80.0 101.2 109.0 111.0 118.0 119.0",
       "3.0 10.1 27.0 35.1 48.0 52.0 59.1 60.0 80.0 101.2 109.0 112.0 118.0 118.0", "3.0 10.1 48.0 48.0 52.0 52.0 60.0 61.1 80.0 80.0 95.0 109.0 118.0 119.0")
GROUPS = {"B": ["3.0 35.1 48.0 56.0 59.1 60.0 115.1 118.0 123.0 131.0", "3.0 35.1 48.0 56.0 59.2 60.0 115.0 118.0 123.0 131.0"],
          "eleven a": ["2.0 3.0 10.1 28.0 48.0 52.0 60.0 61.1 80.0 109.0 131.0"], "eleven b": ["2.0 3.0 48.0 52.0 60.0 61.1 69.0 80.0 101.2 109.0 131.0", "2.0 3.0 48.0 52.0 60.0 61.1 69.1 80.0 101.1 109.0 131.0"],
          "twelve a": ["2.0 3.0 28.0 48.0 48.0 52.0 60.0 61.1 101.1 109.0 115.1 131.0", "2.0 3.0 28.0 48.0 48.0 52.0 60.0 61.1 101.2 109.0 115.0 131.0"], "twelve, 104": ["3.0 3.0 48.0 48.0 52.0 52.0 61.1 61.1 109.0 109.0 104.0 104.0"]}
SETS = {"B alone": ["B"], "square of 104 alone": ["twelve, 104"], "all, eleven not cancelling": list(GROUPS), "all, eleven cancelling": ["B", "twelve, 104"]}


class Surface:
    """values X = exp(y), equations F of off fields, D, and the products U made only of values"""

    def __init__(self, names, raw, y, eqs, U):
        import core_review1 as c1
        self.names, self.n, self.y, self.F = names, len(names), np.array(y, float), []
        at = {r: i for i, r in enumerate(raw)}
        for rows in eqs:
            self.F.append((np.array([c for c, _ in rows]), np.array([np.bincount([names.index(w) for w in ws], minlength=self.n) for _, ws in rows], float)))
        A = [np.diag(c1.Q[raw, b] / 432.) for b in range(22)]
        for _, gen in c1.Q4["generators"]:
            N = np.zeros((self.n, self.n))
            for g in gen:
                if g[0] in at and g[1] in at:
                    N[at[g[0]], at[g[1]]] += g[2]
            if N.any():
                A.append(N)
        self.A, self.tr = np.array(A), np.r_[c1.Q.sum(0) / 432 / (48 * np.pi**2), np.zeros(len(A) - 22)]
        self.c, self.e = np.array([c for c, _ in U]), np.array([np.bincount([names.index(w) for w in ws], minlength=self.n) for _, ws in U], float)

    def x(self, y):
        return np.exp(y[:self.n] + 1j * y[self.n:])

    def cons(self, y):
        z, o = y[:self.n] + 1j * y[self.n:], []
        for c, e in self.F:
            w = c * np.exp(e @ z)
            o.append(w.sum() / abs(w).max())
        x = np.exp(z)
        D = 30 * (np.einsum("i,aij,j->a", x.conj(), self.A, x) + self.tr)
        o = np.array(o)
        return np.r_[o.real, o.imag, D.real, D[22:].imag]

    def push(self, y, take=True):
        """d U / d X, and what is left after the off fields take what they can; TAKE a number: only with values under it"""
        z = y[:self.n] + 1j * y[self.n:]
        x = np.exp(z)
        p = (self.c * np.exp(self.e @ z)) @ self.e / x
        J = np.array([(c * np.exp(e @ z)) @ e / x for c, e in self.F])
        _, s, w = np.linalg.svd(J, full_matrices=False)
        a = w.conj() @ p
        use = np.ones(len(s), bool) if take is True else abs(a) / s < take
        self.taken, self.s = np.linalg.norm(a[use] / s[use]) if use.any() else 0., s
        return p, p - w[use].T @ a[use]

    def jac(self, y):
        """exact derivative of cons in y = (log size, phase)"""
        z, rows = y[:self.n] + 1j * y[self.n:], []
        for c, e in self.F:
            w = c * np.exp(e @ z)
            k = int(abs(w).argmax())
            rows.append((w @ e, w.sum(), abs(w[k]), e[k]))
        a = np.array([r[0] / r[2] for r in rows])
        f = np.array([r[1] / r[2] for r in rows])[:, None] * np.array([r[3] for r in rows])
        x = np.exp(z)
        l, r = 30 * x.conj()[None, :] * (self.A @ x), 30 * (x.conj() @ self.A) * x          # derivatives of x*_i A_ij x_j on the left and on the right factor
        size, turn = l + r, 1j * (r - l)
        return np.block([[a.real - f.real, -a.imag], [a.imag - f.imag, a.real], [size.real, turn.real], [size.imag[22:], turn.imag[22:]]])

    def flat(self, y):
        """orthonormal basis (canonical metric) of the directions that keep F and D, gauge turns included; steps are d x = |x| d y"""
        r = np.tile(abs(self.x(y)), 2)
        C = self.jac(y) / r
        _, s, v = np.linalg.svd(C)
        k = int((s > 1e-7 * s[0]).sum())
        return v[k:], r, C, k

    def back(self, y, steps=12):
        for _ in range(steps):
            c = self.cons(y)
            if abs(c).max() < 1e-12:
                break
            y = y - np.linalg.pinv(self.jac(y), rcond=1e-7) @ c
        return y, abs(self.cons(y)).max()

    def grad(self, y):
        """slope of ln |left| along the flat directions; the values of the off fields may be held fixed, since V is at its minimum in them"""
        N, r, _, k = self.flat(y)
        z = y[:self.n] + 1j * y[self.n:]
        x = np.exp(z)
        p, q = self.push(y)
        J = np.array([(c * np.exp(e @ z)) @ e / x for c, e in self.F])
        a = np.linalg.lstsq(J.T, q - p, rcond=1e-13)[0]
        h = np.zeros(self.n, complex)
        for m, c, e in ((1., self.c, self.e), *((t, c, e) for t, (c, e) in zip(a, self.F, strict=True))):
            w, u = m * c * np.exp(e @ z), e * (q.conj() / x)
            h += w * u.sum(1) @ e - w @ u
        g = np.r_[h.real, -h.imag] / np.linalg.norm(q)**2
        return N @ (g / r), N, r, k


def coefficient(w, c=.3):
    return c * G**(len(w) - 3) / np.prod([factorial(v) for v in Counter(w).values()])


@lru_cache(1)
def equations():
    import core_review104 as h
    return h.system()[0]


def turned(U, seed):
    """SEED: every number that nobody has computed drawn again (complex, usual size); B keeps its own"""
    if seed is None:
        return U
    r = np.random.default_rng([13980, int(seed)])
    return [(c if "56.0" in w else c * complex(*r.normal(size=2)) / 2**.5, w) for c, w in U]


def points(which, seed=None):
    """the two points with 104.0 (equations to eight fields) with a set of leftovers, or the point with 131.0 off (equations to twelve fields) with its five products of fourteen"""
    if which == "131 off":
        z = json.loads(M1TEN.read_text())["points"]["131.0 off, to 12 fields"]
        eq = [[(complex(float(a), float(b)), w) for (a, b), w in rows] for g, rows in z["equations"].items() if len(rows) > 1]
        return Surface(z["names"], z["raw"], [float(v) for v in z["log values, phases"]], eq, turned([(coefficient(w.split()), w.split()) for w in W14], seed))
    import core_review1_terms as ct
    import core_review104 as h
    tag, groups = which
    eq = equations()
    z, x = h.stored(tag)
    names = [*h.N37, "104.0"]
    U = []
    for g in SETS[groups]:
        for q in GROUPS[g]:
            w = q.split()
            U.append((float(np.sign(ct.tensor([ct.NAME.index(n) for n in w], 0)[0])) * coefficient(w, .22 if g == "B" else .3), w))
    y = np.r_[[np.log(abs(x[n])) for n in names], [np.angle(x[n]) for n in names]]
    return Surface(names, [ct.RAW[ct.NAME.index(n)][0] for n in names], y, [[(c, [names[i] for i in r]) for _, c, r in rows] for g, rows in eq.items() if g not in ("87.1", "124.0")], turned(U, seed))


CASES = [*((t, g) for t in ("P1+0.05", "P2+0.2,56=0.01") for g in SETS), "131 off"]


def units():
    print(f"push f = F / M_s^2, M_s = {MS:.2e} GeV, V = 0: gravitino = f M_s^2 / (sqrt 3 M_P)")
    for m in (1e6, 1e7, 1.5e7, 1e8, 1e9):
        f = m / grav(1.)
        print(f"  {m:.1e} GeV: f = {f:.1e} | sqrt F = {f**.5 * MS:.1e} GeV | W0 = {m / MP * (MP / MS)**3:.1e} string units | products alone, 0.3 x 2.5^(n - 3) x n^(1/2) x v^(n - 1) = f:",
              {v: next(n for n in range(3, 99) if .3 * G**(n - 3) * n**.5 * v**(n - 1) < f) for v in (.05, .1, .15, .2, .3)})
    print("gauginos in units of the gravitino, one loop: b alpha / 4 pi at 1e6 GeV (anomaly):", {n: f"{abs(b) * a / 4 / np.pi:.1e}" for n, b, a in (("gluino", -3, 1 / 15.), ("wino", 1, 1 / 30.), ("bino", 6.6, 1 / 57.))})
    for v in (.03, .1, .3):
        r = 3**.5 * MP / (v * MS)
        print(f"  F sits in a value of {v}: F / value = {r:.0f} gravitinos; one heavy pair whose mass holds that value once gives a gaugino alpha / 4 pi x that = {r * .04 / 4 / np.pi:.2f} gravitinos")


def sizes():
    for c in CASES:
        s = points(c)
        p, q = s.push(s.y)
        t, (_, k) = s.taken, s.push(s.y, .05)
        a, b = np.linalg.norm(q), np.linalg.norm(k)
        x = abs(s.x(s.y))
        print(c, f"| constraint error {abs(s.cons(s.y)).max():.0e} | push {np.linalg.norm(p):.1e} | left {a:.1e} if every off field may move (largest shift {t:.1e}), {b:.1e} with shifts under 0.05"
              f" | gravitino {grav(a):.0e}, {grav(b):.0e} GeV | too large for 1e8 GeV by {grav(a) / 1e8:.0e}, {grav(b) / 1e8:.0e}; for 1e7 by ten more | mostly on {s.names[int(abs(k).argmax())]} | values {x.min():.0e} to {x.max():.2f}", flush=True)


def slope():
    print(f"at rest needs a slope of ln|push| of about 1 / M_P = {MS / MP:.2f} per string unit, the size of what gravity can balance")
    for c in CASES:
        s = points(c)
        y, err = s.back(s.y)
        g, N, r, k = s.grad(y)
        d = N.T @ g / r
        o = np.argsort(-abs(d[:s.n]))[:4]
        L = [np.log(np.linalg.norm(s.push(y + t * d / np.linalg.norm(g) * 1e-6)[1])) for t in (1, -1)]
        print(c, f"| constraint error {err:.0e} | conditions {k} of {2 * s.n}, directions kept (gauge turns included) {len(N)} | slope {np.linalg.norm(g):.1f} per string unit (by differences {(L[0] - L[1]) / 2e-6:.1f}) | the push falls fastest by moving", {s.names[i]: "down" if d[i] > 0 else "up" for i in o}, flush=True)


def slide(steps="120", draws="2"):
    """the fixed coefficients first, then DRAWS other draws of the numbers nobody has computed"""
    for c, seed in ((c, q) for c in CASES for q in (None, *range(int(draws))) if q is None or c[1] != "B alone" and c[1] != "square of 104 alone"):
        s, t0 = points(c, seed), time.time()
        y, _ = s.back(s.y)
        size = lambda q: np.linalg.norm(s.push(q)[1])
        y0, start, h, mid = y.copy(), size(y), .1, ""
        for k in range(int(steps)):
            g, N, r, _ = s.grad(y)
            f, last = size(y), np.linalg.norm(g)
            if not mid and grav(f) < 1e8:
                m = np.exp((y - y0)[:s.n])
                mid = f"when it passes 1e8 GeV the slope is {last:.0f} and the values that fell most are {[(s.names[i], float(f'{m[i]:.1e}')) for i in np.argsort(m)[:3]]}"
            if last < 1e-3 or f < 1e-13:
                break
            _, a, v = np.linalg.svd(s.jac(y))                       # the way down in the logarithms of the values: a value that goes to zero does not hold the others back
            v = v[int((a > 1e-9 * a[0]).sum()):]
            d = -v.T @ (v @ (N.T @ g * r))
            d = d / abs(d).max()
            while h > 1e-7:
                q, err = s.back(y + h * d)
                if err < 1e-9 and size(q) < f:
                    break
                h /= 2
            else:
                break
            y, h = q, min(1., 1.6 * h)
        f, x = size(y), abs(s.x(y))
        m = np.exp((y - y0)[:s.n])
        o = np.argsort(m)
        print(c, "" if seed is None else f"draw {seed}", f"| {k + 1} steps, {time.time() - t0:.0f} s | push {start:.1e} -> {f:.1e} (gravitino {grav(start):.0e} -> {grav(f):.0e} GeV) | slope there {last:.0f} | error of F and D {abs(s.cons(y)).max():.0e} | largest value {x.max():.2f}"
              f" | fell most {[(s.names[i], float(f'{m[i]:.1e}')) for i in o[:4]]} | grew most {[(s.names[i], float(f'{m[i]:.1e}')) for i in o[::-1][:2]]} | {mid}", flush=True)


def forced(top="24"):
    import core_review104 as h
    lab, on, res = h.Labels(), ["3.0", "48.0", "59.1", "59.2"], {}
    for k in range(2, int(top)):
        z = h.listing(lab, on, lab.name, k) | h.listing(lab, on, [None], k + 1)
        res |= {(k + 1, g): len(v) for g, v in z.items() if v}
    print(f"products to {top} fields of", on, "with one more neutral field, or none (charges and linear rules of the 128 neutral fields):", res or "none")


def hold():
    """W = f X + h X a^2 / 2 + m a b, h = 1: V stays at f^2 and only a loop moves X"""
    def V(X, f, m):
        F = np.array([[X, m], [m, 0.]])
        S, B = F @ F, np.diag([f, 0.])
        t = lambda M: float((lambda e: (e**2 * np.log(e)).sum())(np.linalg.eigvalsh(M)))
        return (t(S + B) + t(S - B) - 2 * t(S)) / 64 / np.pi**2
    f, h = .03, .02
    curve = 2 * (V(h, f, 1.) - V(0., f, 1.)) / h**2 / 2                        # V = f^2 + (mass of X)^2 |X|^2, m = 1
    c = f**2 / curve
    print(f"one loop: (mass of X)^2 = h^4 f^2 / ({c:.0f} m^2), 48 pi^2 = {48 * np.pi**2:.0f}, positive")
    for m in (1e-3, 1e-2, .03, .1):
        L2, r = 4 * c * m**2, MP / MS
        print(f"  pair of mass {m * MS:.1e} GeV: gravity moves X by {L2 / (2 * 3**.5 * r):.1e} string units | mass of X {3**.5 * r / m / c**.5:.0f} gravitinos | push must be under m^2 = {m * m:.0e}")


if __name__ == "__main__":
    {"units": units, "sizes": sizes, "slope": slope, "slide": slide, "hold": hold, "forced": forced}[sys.argv[1]](*sys.argv[2:])
