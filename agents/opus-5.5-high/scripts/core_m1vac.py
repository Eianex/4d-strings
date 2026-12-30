# ruff: noqa: E501, E731, E741
r"""core-m1vac: to which order is the 37-value point of M1 (551D40AD725A, set 63) a vacuum?  (report core-m1vac.md, R13200 to R13219)

three SEED SECS  : the three coefficients that decide the equation of 87.1 (six and seven fields), several arrangements of the points, and the number that must vanish
closed SEED SECS : the seven-field one again, two of its four integrals in closed form (hypergeometric functions), the other two sampled
rest FIRST SECS  : every other coefficient of five to eight fields with two order-two twist fields that enters F = 0 at the point (SECS for each)
eight SEED SECS  : the eight-field W: the two coefficients, and the identity of their integrands with opposite sign
list             : products of nine to eleven values with every field on
solve DRAWS      : the point solved with those coefficients, the coefficients with four twist fields drawn; 94.1 put at the value that cancels W8; the 12 forces; what is left
masses SEEDS     : the light masses at the new point (list of `core_review1_terms.py masses 11`); then the hard test: every group of products of one entry
                   that the two-term equations F = 0 tie to one another is taken as cancelled
small            : where the four small values enter F = 0 to nine fields (EXTRA="79.0 87.1 94.1 124.0", own WORK folder, after `core_review1_terms.py four 7`)
scaling          : the same with all values made smaller together: power with which the remainder falls, with and without 94.1
Numbers go to ../data/core_m1vac.json.  mu = d^N W in units g^(N-3) Lambda^(N-3), Lambda = 2.2353, one factor 1/n! for equal fields.
SCRATCH = LABELS' folder: data/core_octet_inputs.tar.gz unpacked.  WORK = folder with four.pkl of `core_review1_terms.py four 8`.
Run: SCRATCH=.. LABELS=../L.pkl WORK=.. CORE_DATA=.. PYTHONPATH=../../../src:. python core_m1vac.py <command>      (each about a minute or less)
"""
import json
import pickle
import sys
import time
from collections import Counter
from math import factorial
from pathlib import Path

import core_octet as co
import core_review1 as c1
import core_review1_terms as ct
import higher_couplings_mc as mc
import numpy as np
from scipy.special import beta, hyp2f1

OUT, LAM, GST = Path(__file__).resolve().parents[1] / "data" / "core_m1vac.json", 2.235260532105804, 1.12
A6, B6 = "87.1 10.1 28.0 48.0 80.0 118.0", "87.1 48.0 69.0 80.0 101.2 118.0"
C7 = "87.1 28.0 48.0 48.0 101.1 115.1 118.0"
W8 = ("3.0 35.1 48.0 60.0 59.1 115.1 111.0 119.0", "3.0 35.1 48.0 60.0 59.1 115.1 112.0 118.0")
_M = []


def M1():
    if not _M:
        _M.append(co.M1())
    return _M[0]


def store(**new):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    for k, v in new.items():
        d[k] = d.get(k, {}) | v if isinstance(v, dict) else v
    OUT.write_text(json.dumps(d, indent=0) + "\n")


# ---------------------------------------------------------------- integrals
def order(words, shift, flip=0):
    m = M1()
    ids = [m.idx[x] for x in words.split()]
    tw, ev = [i for i in ids if m.amp.al.tw[i]], [i for i in ids if not m.amp.al.tw[i]]
    if not tw:                                    # no twist field: any order of the points
        return list(np.random.default_rng(shift).permutation(ids).tolist())
    assert len(tw) == 2, words
    return [*(tw[::-1] if flip else tw), *ev[shift:], *ev[:shift]]


def table(o):
    return {k: v for k, v in mc.pieces(M1().amp, o)[0].items() if abs(v) > 1e-12}


def twisted(o):
    return bool(M1().amp.al.tw[o[0]])


def margin(o):
    return float(mc.margin(table(o), len(o) - 3, twisted(o))) if table(o) else 9.



def integral(o, secs, seed, size=50000):
    """(mu / Lambda^(N-3), error, samples)"""
    acc, n = table(o), len(o) - 3
    if not acc:
        return 0., 0., 0
    keys, s = list(acc), mc.Sampler(n, (0, 1, -1) if twisted(o) else (0, 1), twisted(o), np.random.default_rng(seed))
    nm, C = [x[0] for x in keys[0]], np.array([acc[k] for k in keys])
    L, R = (np.array([[x[i] for x in k] for k in keys]) for i in (1, 2))
    v, t = [], time.time()
    while time.time() - t < secs or len(v) < 8:
        z, d = s.draw(size)
        lg = np.log(np.array([co.factor([np.ones(size, complex), *z, np.zeros(size, complex)], x) for x in nm]) + 0j)
        f = (C[:, None] * np.exp(L @ lg + R @ np.conj(lg))).sum(0) / d
        v.append(np.where(np.isfinite(f), f, 0).real.mean())
    v = np.array(v) / (2 * np.pi * LAM)**n
    return float(v.mean()), float(v.std() / np.sqrt(len(v) - 1)), len(v) * size


def mean(rows):
    w = np.array([1 / e**2 for _, e, *_ in rows])
    a = np.array([x for x, *_ in rows])
    m = float(a @ w / w.sum())
    return m, float(w.sum()**-.5), float(((a - m)**2 * w).sum())


def three(seed=1, secs=6):
    for tag, w in (("a", A6), ("b", B6), ("c", C7)):
        for sh in range(len(w.split()) - 2):
            o = order(w, sh, sh % 2)
            if margin(o) < .3:
                continue
            r = integral(o, float(secs), int(seed) + sh)
            store(three={f"{tag} order {sh} seed {seed}": r})
            print(tag, w, "arrangement", sh, "pieces", len(table(o)), "margin", round(margin(o), 2), f"mu = {r[0]:.4f} +- {r[1]:.4f}", flush=True)
    verdict()


def verdict():
    d = json.loads(OUT.read_text())
    a, b, c = (mean([v for k, v in d["three"].items() if k[0] == t]) for t in "abc")
    k = [v for v in d.get("closed", {}).values()]
    both = mean([v for q, v in d["three"].items() if q[0] == "c"] + k)
    q = 1.98702 / GST / LAM                       # exact four-field coefficient of 79.0 48.0 101.1 115.1 (mu / Lambda), 1.98702 = GST x it
    s, e = a[0] + b[0], np.hypot(a[1], b[1])
    z, ez = both[0] / 2 / q, both[1] / 2 / q
    print("a, b, c (mean, error, chi2):", *(np.round(x, 4) for x in (a, b, c)), "| c with the closed form", np.round(both, 4))
    print(f"number in front of the single product left: a + b - c / (2 x {q:.4f}) = {s:.4f} +- {e:.4f} - ({z:.4f} +- {ez:.4f}) = {s - z:.4f} +- {np.hypot(e, ez):.4f}, of size {s:.3f} each half")
    store(verdict={"a": a, "b": b, "c": both, "sum": [s - z, float(np.hypot(e, ez))]})


# closed form of the points of 101.1 and 87.1, with 28.0 at w = 1, 48.0 at 0 and oo; the points of 115.1 (w) and 118.0 (z = w^2) are sampled
def halves(L, R, x):
    """the two parts of int d2z z^a zb^a' (1-z)^b (1-zb)^b' (x-z)^c (xb-zb)^c'"""
    (a, b, c), (A, B, C), s, y = L, R, lambda t: np.sin(np.pi * t), np.conj(x)
    F = lambda a, b, c, x: beta(-1 - a - b - c, b + 1) * hyp2f1(-c, -1 - a - b - c, -a - c, x)
    G = lambda a, b, c, x: beta(a + 1, c + 1) * hyp2f1(-b, a + 1, a + c + 2, x)
    return s(b) * s(a + b + c) / s(a + c) * F(a, b, c, x) * F(A, B, C, y), s(a) * s(c) / s(a + c) * mc.power(x, 1 + a + c, 1 + A + C) * G(a, b, c, x) * G(A, B, C, y)


def inner87(z, e=1e-5):
    """1/2 int d2z' |z'|^(-2/3) |1-z'|^(-4/3) |z-z'|^(-4/3); the exponents are degenerate, limit from both sides"""
    return sum(sum(halves((x, -2 / 3, -2 / 3), (x, -2 / 3, -2 / 3), z)).real for x in (-1 / 3 + e, -1 / 3 - e)) / 4


def inner101(w):
    o = []
    for A in (-5 / 6, 1 / 6):
        p = halves((-5 / 6, 1 / 3, -2 / 3), (A, -2 / 3, -2 / 3), w * w)
        o.append(p[1] - p[0])
    return np.conj(w) * o[0] + o[1]


def closed(seed=1, secs=40, size=20000):
    # control of both closed forms by direct sampling at two points
    r = np.random.default_rng(int(seed))
    for x in (.4 + .3j, -1.2 + .7j):
        (z,), d = mc.Sampler(1, (0, 1, x), False, r).draw(600000)
        for tag, L, R, sg in (("87.1", (-1 / 3 + 1e-5, -2 / 3, -2 / 3), (-1 / 3 + 1e-5, -2 / 3, -2 / 3), 1), ("101.1", (-5 / 6, 1 / 3, -2 / 3), (1 / 6, -2 / 3, -2 / 3), -1)):
            f = mc.power(z, L[0], R[0]) * mc.power(1 - z, L[1], R[1]) * mc.power(x - z, L[2], R[2]) / d
            f, p = np.where(np.isfinite(f), f, 0), halves(L, R, np.array([x]))
            print("   control, point of", tag, "at", x, "| sampled", np.round(f.mean(), 3), "+-", round(float(f.std() / 600000**.5), 3), "| closed", np.round((sg * p[0] + p[1])[0], 3))
    C = [v for v in table(order(C7, 1)).values()]
    assert len(C) == 2 and abs(C[0] - C[1]) < 1e-9
    g = lambda r, p, q: r**-p * (1 + r * r)**-q / np.pi / beta(1 - p / 2, q - 1 + p / 2)

    def draw(p, q):
        t = r.beta(1 - p / 2, q - 1 + p / 2, size)
        return np.sqrt(t / (1 - t)) * np.exp(2j * np.pi * r.random(size))

    v, t0 = [], time.time()
    while time.time() - t0 < float(secs):
        w = draw(5 / 3, 1 / 3)
        x = w * w
        a, b = 1 + abs(x), abs(x)
        z = np.where(r.random(size) < .5, a * draw(5 / 3, 2 / 3), x + b * draw(4 / 3, .5))
        d = g(abs(w), 5 / 3, 1 / 3) * .5 * (g(abs(z) / a, 5 / 3, 2 / 3) / a**2 + g(abs(z - x) / b, 4 / 3, .5) / b**2)
        y = mc.power(1 - w, 2 / 3, -1 / 3) * inner101(w) * abs(1 - z)**(2 / 3) * abs(x - z)**(-4 / 3) * inner87(z) / abs(z) / 2 / d
        v.append(np.where(np.isfinite(y), y, 0).real.mean())
    v = np.array(v) * C[0].real / (2 * np.pi * LAM)**4
    res = float(v.mean()), float(v.std() / np.sqrt(len(v) - 1)), len(v) * size
    store(closed={f"seed {seed}": res})
    print(f"c, two integrals in closed form: {res[0]:.4f} +- {res[1]:.4f}, samples {res[2]}")
    verdict()


def eight(seed=1, secs=10):
    m, r = M1(), np.random.default_rng(int(seed))
    w = [np.ones(5, complex)] + [r.normal(size=5) + 1j * r.normal(size=5) for _ in range(5)]
    val = lambda o: sum(v * np.prod([mc.power(co.factor(w, x), a, b) for x, a, b in k], 0) for k, v in table(o).items())
    for sh in range(6):
        o = [order(x, sh) for x in W8]
        o[1] = [{m.idx["111.0"]: m.idx["112.0"], m.idx["119.0"]: m.idx["118.0"]}.get(i, i) for i in o[0]]
        print("   arrangement", sh, "| integrand with 112.0 118.0 / integrand with 111.0 119.0 + 1, at 5 random configurations:", f"{abs(val(o[1]) / val(o[0]) + 1).max():.1e}")
    for tag, x in zip("AB", W8, strict=True):
        for sh in (1, 2):
            q = integral(order(x, sh), float(secs), int(seed) + sh)
            store(eight={f"{tag} order {sh} seed {seed}": q})
            print(tag, x, f"mu = {q[0]:.4f} +- {q[1]:.4f}", flush=True)
    for tag in "AB":
        print(tag, "mean", np.round(mean([v for k, v in json.loads(OUT.read_text())["eight"].items() if k[0] == tag]), 4))


def names(j, e):
    return " ".join(ct.NAME[q] for q in [j, *(ct.ON[i] for i in np.repeat(np.arange(len(ct.ON)), np.asarray(e).astype(int)))])


def content(w):
    return tuple(sorted(ct.C[ct.NAME.index(x)][0] for x in w.split()))


def js(w):
    return [ct.NAME.index(x) for x in w.split()]


def equations():
    return pickle.loads((ct.WORK / "four.pkl").read_bytes())


def rest(first=0, secs=5, clock=55):
    """one component of every hidden invariant is computed, the others follow"""
    m, t0, done, todo = M1(), time.time(), json.loads(OUT.read_text()).get("rest", {}), {}
    for j, z in sorted(equations().items()):
        for k, _, e in z:
            w = names(j, e)
            if k > 4 and sum(m.amp.al.tw[m.idx[x]] for x in w.split()) in (0, 2):
                q = content(w)                                  # several invariants: every component is computed, the invariants are fitted
                todo.setdefault(q if len(ct.tensor(js(w), 0)) == 1 else (q, w), w)
    print("products to compute (none or two twist fields):", len(todo), "| already done", sum(w in done for w in todo.values()))
    for w in list(todo.values())[int(first):]:
        if w in done:
            continue
        if time.time() - t0 > clock:
            break
        best = max(((margin(o), sh) for sh in range(len(w.split()) + 6) for o in [order(w, sh)] if table(o)), default=(9., 0))
        q = integral(order(w, best[1]), float(secs), 3)
        store(rest={w: [*q, best[0]]})
        print("  ", w, f"margin {best[0]:.2f} mu = {q[0]:.4f} +- {q[1]:.4f}", flush=True)


def listing():
    for k in (5, 6, 7, 8, 9, 10, 11):
        p = [" ".join(ct.NAME[ct.ON[i]] for i in x) for x in ct.pure(k)]
        print("W of", k, "fields, every field on:", len(p), p if k < 11 else "")


# ---------------------------------------------------------------- the point
class Point:
    """F = 0 of the fields that are off, products to TOP fields; two- and zero-twist coefficients computed, the others drawn"""

    def __init__(self, draw=0, top=8):
        m, d = M1(), json.loads(OUT.read_text())
        rng, a, self.count = {}, {}, Counter()
        fit, (x, y) = {}, (d["verdict"][t][0] for t in "ab")
        z = 2 * (x + y) * 1.98702 / GST / LAM                    # c at the value that makes the sum zero, inside its error
        same = {A6: x, B6: y, B6.replace("69.0", "69.1").replace("101.2", "101.1"): -y, C7: z, C7.replace("101.1", "101.2").replace("115.1", "115.0"): z}
        deep = {content(w) for w in same}
        for w, q in [*((w, q) for w, q in d["rest"].items() if content(w) not in deep), *((w, (q, 1e-3)) for w, q in same.items())]:
            fit.setdefault(content(w), []).append((ct.tensor(js(w), 0), q[0], max(q[1], 1e-3)))
        self.misfit = 0.
        for q, z in fit.items():
            t, v, e = np.array([y[0] for y in z]), np.array([y[1] for y in z]), np.array([y[2] for y in z])
            a[q] = np.linalg.lstsq(t / e[:, None], v / e, rcond=1e-9)[0]
            self.misfit = max(self.misfit, abs((t @ a[q] - v) / e).max())
        zero = json.loads((c1.HERE / "core_review1.json").read_text())["neutral"]
        self.eq = {}
        for j, z in equations().items():
            if j in ct.ON:
                continue
            row = []
            for k, c, e in z:
                w = names(j, e)
                if k > top:
                    continue
                if k > 4:
                    key = " ".join(ct.NAME[q] for q in sorted(js(w)))
                    if zero.get(key) == "zero":
                        self.count["exact zero"] += 1
                        continue
                    q, t = content(w), ct.tensor(js(w), 0)
                    f = np.prod([factorial(v) for v in Counter(w.split()).values()])
                    if q in a:
                        c = float(t @ a[q]) * (GST * LAM)**(k - 3) / f
                        self.count["computed"] += 1
                    else:
                        assert sum(m.amp.al.tw[m.idx[x]] for x in w.split()) > 2, w
                        r = np.random.default_rng([draw, *q])
                        c = t @ rng.setdefault(q, .3 * (r.normal(size=len(t)) + 1j * r.normal(size=len(t)))) / np.linalg.norm(t) * (GST * LAM)**(k - 3) / f      # .3 = typical size of the computed ones
                        self.count["drawn"] += 1
                else:
                    self.count["exact"] += 1
                row.append((k, c, e))
            self.eq[j] = row
        self.k8 = mean([[abs(v[0]), v[1]] for v in d["eight"].values()])[0]
        A = [np.diag(c1.Q[ct.ON_RAW, b] / 432) for b in range(22)]
        at = {r: i for i, r in enumerate(ct.ON_RAW)}
        for _, gen in c1.Q4["generators"]:
            N = np.zeros((len(ct.ON), len(ct.ON)))
            for g in gen:
                if g[0] in at and g[1] in at:
                    N[at[g[0]], at[g[1]]] += g[2]
            if N.any():
                A.append(N)
        self.A, self.tr = np.array(A), np.r_[c1.Q.sum(0) / 432 / (48 * np.pi**2), np.zeros(len(A) - 22)]
        self.v = lambda x, n: x[ct.ON.index(ct.NAME.index(n))]

    def solve(self, eps=1., y0=None):
        from scipy.optimize import least_squares
        n, use = len(ct.ON), [j for j in self.eq if ct.NAME[j] not in ("87.1", "124.0")]          # these two are absorbed by 124.0 and 87.1
        ix = np.array([i for i, j in enumerate(use) for _ in self.eq[j]])
        c, e = np.array([q[1] for j in use for q in self.eq[j]]), np.array([q[2] for j in use for q in self.eq[j]], float)

        def fun(y):
            w = c * np.exp(e @ (y[:n] + 1j * y[n:]))
            x, f = np.exp(y[:n] + 1j * y[n:]), np.zeros(len(use), complex)
            np.add.at(f, ix, w)
            f /= np.bincount(ix, abs(w), len(use))
            D = np.einsum("i,aij,j->a", x.conj(), self.A, x).real / eps**2 + self.tr
            return np.r_[f.real, f.imag, 30 * D]

        y0 = np.r_[np.log(abs(ct.X)) + np.log(eps), np.angle(ct.X)] if y0 is None else y0
        o = least_squares(fun, y0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
        return np.exp(o.x[:n] + 1j * o.x[n:]), 2 * o.cost, o.x

    def F(self, j, x, low=0):
        w = [c * np.prod(x**e) for k, c, e in self.eq[ct.NAME.index(j)] if k >= low]
        return sum(w), sum(map(abs, w))

    def on_field(self, x):
        """F of the fields that are on: W = 94.1 x F(94.1) + W8, without 94.1 and with 94.1 = - kappa T"""
        v, n = lambda s: self.v(x, s), len(ct.ON)
        s8 = self.k8 * (GST * LAM)**5
        words = {"T": ["3.0 35.1 48.0 60.0 59.1 115.1", "3.0 35.1 48.0 60.0 59.2 115.0"]}
        q, sg = [], []
        for w in words["T"]:
            for p, s in (("111.0 119.0", 1), ("112.0 118.0", -1)):
                q.append(np.bincount([ct.ON.index(ct.NAME.index(z)) for z in (w + " " + p).split()], minlength=n))
                sg.append(s * s8)
        T = s8 * sum(np.prod([v(z) for z in w.split()]) for w in words["T"])
        d8 = sum(s * np.prod(x**e) * e for s, e in zip(sg, q, strict=True)) / x
        d94 = sum(c * np.prod(x**e) * e for _, c, e in self.eq[ct.NAME.index("94.1")]) / x
        return T, d8, d8 - T * d94


def solve(draws=3):
    H = None
    for s in range(int(draws)):
        t0, p = time.time(), Point(s)
        x, cost, _ = p.solve()
        T, a, b = p.on_field(x)
        S = c1.moved(dict(zip(ct.ON_RAW, x, strict=True)))
        g = np.linalg.svd(S, compute_uv=False)
        f = p.F("87.1", x)
        print(f"draw {s} coefficients {dict(p.count)}, largest misfit of the hidden invariants {p.misfit:.1f} errors | F and D of the off fields after solving {cost:.0e} | values / old {abs(x / ct.X).min():.2f} to {abs(x / ct.X).max():.2f}, smallest {abs(x).min():.3f} largest {abs(x).max():.2f} | 94.1 = {-abs(T):.4f} | 124.0 = {abs(f[0] / p.v(x, '111.0')):.1e} | 87.1 = {abs(p.F('124.0', x)[0] / p.v(x, '111.0')):.1e}")
        print(f"    F of the fields that are on, largest: without 94.1 {abs(a).max():.1e}, with it {abs(b).max():.1e} | broken generators {int((g > 1e-9 * g[0]).sum())} of 34, smallest {g[21]:.0e}, next {g[22]:.0e}", round(time.time() - t0), "s", flush=True)
        H = H or p
        store(point={f"draw {s}": {"values": {ct.NAME[j]: [z.real, z.imag] for j, z in zip(ct.ON, x, strict=True)}, "94.1": [-T.real, -T.imag], "F on without 94.1": float(abs(a).max()), "with": float(abs(b).max())}})
    # forces with the small values too: their charges lie in the span of the 37
    small = [ct.NAME.index(n) for n in ("94.1", "79.0", "87.1", "124.0")]
    q37 = c1.Q[ct.ON_RAW]
    print("exact rank of the charges: 37 values", c1.rank(q37), "| with 94.1, 79.0, 87.1, 124.0", c1.rank(np.r_[q37, c1.Q[[ct.RAW[j][0] for j in small]]]))
    r = np.random.default_rng(0)
    z = dict(zip(ct.ON_RAW, x, strict=True)) | {ct.RAW[j][0]: .01 * complex(r.normal(), r.normal()) for j in small}
    g = np.linalg.svd(c1.moved(z), compute_uv=False)
    print("generators broken with the four small ones at random values", int((g > 1e-9 * g[0]).sum()), f"smallest {g[21]:.0e} next {g[22]:.0e}", "| forces left", 34 - int((g > 1e-9 * g[0]).sum()))


def scaling(draw=0):
    p, y, old = Point(int(draw)), None, None
    for eps in (1., .8, .64, .512, .41, .328):
        x, cost, y = p.solve(eps, None if y is None else y + np.r_[np.full(len(ct.ON), np.log(.8)), np.zeros(len(ct.ON))])
        _, a, b = p.on_field(x)
        now = np.log([abs(a).max(), abs(b).max()])
        print(f"values x {eps:.3f}: solved {cost:.0e} | F of the fields on without 94.1 {np.exp(now[0]):.1e}, with it {np.exp(now[1]):.1e}", "" if old is None else f"| powers {(old - now)[0] / np.log(1 / .8):.1f} {(old - now)[1] / np.log(1 / .8):.1f}", flush=True)
        old = now


TIES = ("111.0 119.0 | 112.0 118.0", "10.1 28.0 | 69.0 101.2", "10.1 28.0 | 69.1 101.1", "10.1 80.0 | 48.0 101.1 115.1", "10.1 80.0 | 48.0 101.2 115.0", "48.0 63.0 | 35.1 67.0", "70.1 112.0 | 52.0 56.0 120.0",
        "65.0 118.0 | 35.1 40.0 111.0", "67.0 115.1 | 69.1 112.0", "67.0 115.0 | 69.0 112.0")


def tied():
    """products of the mass list that share their entry with another one equal to it, up to a number, when the ten leading equations of the point hold"""
    import sympy as sp
    n, at = len(ct.ON), {ct.NAME[j]: i for i, j in enumerate(ct.ON)}
    vec = lambda w: np.bincount([at[x] for x in w.split()], minlength=n)
    R = sp.Matrix([(vec(a) - vec(b)).tolist() for a, b in (t.split(" | ") for t in TIES)])
    N = np.array(sp.Matrix.hstack(*R.nullspace()).T.tolist(), dtype=float)       # what the equations leave measurable of a product
    out, entry = set(), {}
    for (b, _), v in pickle.loads((ct.WORK / "list.pkl").read_bytes()).items():
        for f, p in v:
            entry.setdefault((b, f), {}).setdefault(tuple(np.round(N @ np.bincount(p, minlength=n), 6) + 0.), []).append(p)
    for (b, f), g in entry.items():
        for v in g.values():
            if len(v) > 1:
                out |= {f"{b} {' '.join(ct.NAME[j] for j in f)} | {' '.join(ct.NAME[ct.ON[i]] for i in p)}" for p in v}
    return out, sum(len(v) for g in entry.values() for v in g.values())


def masses(seeds=3):
    z = json.loads(OUT.read_text())["point"]["draw 0"]["values"]
    x = np.array([complex(*z[ct.NAME[j]]) for j in ct.ON])
    t, n = tied()
    print("products of the mass list", n, "| tied to another of the same entry", len(t))
    base = lambda k, v: "zero" not in v or "not zero" in v
    old = ct.c1.json.loads
    for tag, dead in (("at the new point", set()), ("tied groups of more than four fields taken as cancelled", t)):
        R = []
        for s in range(int(seeds)):
            ct.c1.json.loads = lambda q, dead=dead: (lambda d: d | {"rule": {**d["rule"], **{k: "zero" for k in dead if d["rule"].get(k) != "computed, not zero"}}} if "rule" in d else d)(old(q))
            try:
                R.append(ct.light(ct.matrices(s, base, x)))
            finally:
                ct.c1.json.loads = old
        print("*", tag)
        for k in ("d", "L", "8", "W", "up", "down", "lepton"):
            a = np.array([ct.sv(r[k]) for r in R])
            print("   ", k, "|", "  ".join(f"{u:.0e}..{w:.0e}" for u, w in zip(a.min(0), a.max(0), strict=True)), flush=True)


def small(top=8):
    """each small value counted with the number of fields of the product that fixes it; all entries of degree <= TOP in the equations F = 0"""
    w = {"94.1": 6, "87.1": 6, "79.0": 7, "124.0": 7}
    for j, z in equations().items():
        for _, _, e in z:
            f = names(j, e).split()
            deg = sum(w.get(x, 1) for x in f[1:])
            if set(f[1:]) & set(w) and deg <= int(top):
                print("F of", f[0], "| degree", deg, "|", " ".join(f[1:]))


if __name__ == "__main__":
    np.seterr(all="ignore")
    {"three": three, "closed": closed, "rest": rest, "eight": eight, "list": listing, "solve": solve, "scaling": scaling, "small": small, "masses": masses, "verdict": verdict}[sys.argv[1]](*sys.argv[2:])
