# ruff: noqa: E501
r"""core-octet: is the mass of the colour octet (and of the weak triplet) of M1 (551D40AD725A) zero at its two leading products?  (report core-octet.md, R12880 to R12899)

hand     : what octet and triplet are, and which neutral fields tell one from the other
largest  : integer programme by charges: largest (g Lambda)^(n-1) x product of values in the octet mass, up to 18 values, one after another
covered  : does the exact zero rule (R7972) apply to these products?  (it is skipped when an exponent of the two images does not match)
fit NAME : exact closed form of the right-moving side of NAME (9a, 9b, 10), stored in core_octet_forms.json.gz     (10 takes 2.5 minutes)
check    : closed form against the general program (higher_couplings_mc.pieces) at random points; octet against triplet; exchange of fields; signs of the F equation of 10.0
integrate NAME SEED BLOCKS SIZE INNER : the integral, r = coefficient / Lambda^(number of fields - 3)
mass     : mass with the stored values, and the miss of the three forces with it
sets     : first product of values in the octet and in the triplet mass, for the 80 field sets of M1; exact coefficient of the two-value one
The input files of task m1-joint are packed in data/core_octet_inputs.tar.gz (unpack them in SCRATCH).  CORE_DATA = folder with the old data files.
Run: SCRATCH=... CORE_DATA=... PYTHONPATH=../../../src:. python core_octet.py <command>        (each about a minute unless said)

How the integral is done.  Two twist fields at oo and 0, the others at w_i (z = w^2), one of them at w = 1.  The left-moving side is a single product of powers.  The right-moving side is a sum
of 200 to 560 products; divided by a common product of powers it is a polynomial with coefficients integer x one number.  The untwisted fields 0.4, 1.0, 2.0, 3.0 (points U) do not touch one
another and enter the polynomial to degree at most one in z_u: their four integrals are done inside, for every position of the other points.  With nine values each of the four is a norm, > 0.
"""
import gzip
import itertools
import json
import math
import sys
import time
import warnings
from collections import Counter

import core_forces1 as cf
import higher_couplings_mc as mc
import numpy as np

LAM, GST = 2.2352613092955557, 1.12
W9 = ["0.3", "0.4", "1.0", "2.0", "3.0", "4.1", "31.0", "65.0", "86.0"]
W10 = ["0.4", "1.0", "2.0", "3.0", "31.0", "65.0", "86.0", "92.2", "111.1", "121.0"]
OCT, TRI = (29, 25), (42, 38)                                        # amplitude numbers of two charged components with opposite charges
UID = (5, 0, 7, 8)                                                   # 0.4, 1.0, 2.0, 3.0
ORDER = {"9a": (82, 184, 4, 29, 25, 5, 0, 7, 8, 10, 139), "9b": (82, 184, 29, 25, 4, 5, 0, 7, 8, 10, 139), "10": (82, 184, 232, 29, 25, 5, 0, 7, 8, 139, 188, 245)}
FORMS, OUT = cf.HERE / "core_octet_forms.json.gz", cf.HERE / "core_octet.json"


def store(**new):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    OUT.write_text(json.dumps(d | new) + "\n")


class M1:
    def __init__(self):
        _, ez, p, y, _ = cf.point()
        self.rule, q = ez.RULE["r"]
        self.p, self.y, self.amp, self.name, self.m = p, y, self.rule.amp, p.t.c.name, p.ct.m
        self.idx = {n: self.rule.at[tuple(q[j].tolist())][0] for j, n in enumerate(self.name) if self.rule.at.get(tuple(q[j].tolist()))}
        n = p.t.n
        self.on = [self.name[j] for j in p.t.on]
        self.v = dict(zip(self.on, np.exp(y[:n] + 1j * y[n:]), strict=True))


def factor(w, nm):
    return w[nm[0]] if nm[1] == "0" else w[nm[0]] - w[nm[1]] if nm[2] == "-" else w[nm[0]] + w[nm[1]]


def esym(t):
    e = [np.ones_like(t[0])] + [0 * t[0]] * 4
    for x in t:
        for k in range(4, 0, -1):
            e[k] = e[k] + x * e[k - 1]
    return e


# ---------------------------------------------------------------- the general program as a table
class Table:
    def __init__(self, amp, o):
        acc = {k: w for k, w in mc.pieces(amp, list(o))[0].items() if abs(w) > 1e-12}
        keys = list(acc)
        self.o, self.n, self.nm = o, len(o) - 3, [nm for nm, _, _ in keys[0]]
        self.C = np.array([acc[k] for k in keys])
        self.L = np.array([a for _, a, _ in keys[0]])
        d = [{nm: b for nm, _, b in k} for k in keys]
        self.R = np.array([[x[nm] for nm in self.nm] for x in d])
        assert all(np.allclose([a for _, a, _ in k], self.L) for k in keys), "more than one left form"
        self.U = [o.index(i) - 2 for i in UID]
        self.X = [i for i in range(1, self.n + 1) if i not in self.U]
        u = self.U[0]                                                # powers of the right form of one point U, without its polynomial
        self.ell = {("0" if nm[1] == "0" else next(x for x in nm[:2] if x != u)): a for nm, a in zip(self.nm, self.L, strict=True) if u in nm[:2] and nm[-1] != "+" and not (len(nm) == 3 and set(nm[:2]) <= set(self.U))}
        self.pole = {}
        if 188 in o:                                                 # left form of U = right form x (z_u - z_pole): 92.2 for three of them, 121.0 for the field 1.0
            a, b = o.index(188) - 2, o.index(245) - 2
            self.ell[a] -= 1
            self.pole = {u: b if o[u + 2] == 0 else a for u in self.U}
        ix = dict(zip(self.nm, self.L, strict=True))
        for u in self.U:
            for k, e in self.ell.items():
                assert abs(ix[(u, "0") if k == "0" else (*sorted((u, k)), "-")] - e - (self.pole.get(u) == k)) < 1e-6

    def logs(self, w):
        return np.array([np.log(factor(w, nm) + 0j) for nm in self.nm])

    def value(self, w):
        lg = self.logs(w)
        return (self.C[:, None] * np.exp(self.R @ np.conj(lg) + (self.L @ lg)[None])).sum(0)


# ---------------------------------------------------------------- closed form of the right-moving side
class Fit(Table):
    def __init__(self, amp, o):
        super().__init__(amp, o)
        rng = np.random.default_rng(99)
        k = 5 if self.pole else 1
        self.conf = [q / np.abs(q) * (1 + 0.1 * i) for i, q in enumerate(rng.normal(size=4) + 1j * rng.normal(size=4) for _ in range(k))]
        self.base = {nm: b for nm, b in zip(self.nm, self.R.min(0), strict=True) if not set(nm[:2]) & set(self.U)}

    def polys(self, w):
        """P_k of the right form = base x prod_u omega(u) x sum_k P_k e_k(z_u), from five choices of the points U"""
        w, ix, vals, es = list(w), {nm: i for i, nm in enumerate(self.nm)}, [], []
        for cfg in self.conf:
            for i, v in zip(self.U, cfg, strict=True):
                w[i] = np.full(len(w[0]), v)
            lg = self.logs(w)
            d = sum(b * lg[ix[nm]] for nm, b in self.base.items())
            for u in self.U:
                for k, e in self.ell.items():
                    d = d + e * (lg[ix[u, "0"]] if k == "0" else sum(lg[ix[*sorted((u, k)), s]] for s in "-+"))
            vals.append((self.C[:, None] * np.exp(self.R @ lg)).sum(0) * np.exp(-d))
            es.append(esym([w[u] ** 2 for u in self.U]))
        if len(vals) == 1:
            return np.array(vals)
        return np.linalg.solve(np.array(es).transpose(2, 0, 1), np.array(vals).T[..., None])[..., 0].T

    def reduce(self):
        """takes out of the polynomials the factors common to all of them"""
        for nm in list(self.base):
            v = []
            for eps in (2e-2, 1e-2):
                r = np.random.default_rng(8)
                w = [r.normal(size=6) + 1j * r.normal(size=6) for _ in range(self.n + 1)]
                w[nm[0] if nm[1] == "0" else nm[1]] = np.full(6, eps + 0j) if nm[1] == "0" else w[nm[0]] * (1 + eps) * (1 if nm[2] == "-" else -1)
                v.append(np.abs(self.polys(w)))
            self.up = getattr(self, "up", {}) | {nm: round(float(np.median(np.log2(v[0] / v[1]), axis=1).min()))}
        for nm, k in self.up.items():
            self.base[nm] += k

    def run(self):
        self.reduce()
        rng, V = np.random.default_rng(11), [0, *self.X]
        unit = lambda k: [np.exp(2j * np.pi * rng.random(k)) for _ in range(self.n + 1)]  # noqa: E731
        slope = lambda a, b: np.round(np.median(np.log2(np.abs(b / a)), axis=1)).astype(int)  # noqa: E731
        w, deg = unit(4), []
        for i in V:
            deg.append(slope(*(self.polys([x * (t if j == i else 1) for j, x in enumerate(w)]) for t in (20.0, 40.0))))
        p, c = self.polys(w), self.conf
        self.conf = [2 * q for q in c]
        tot = slope(p, self.polys([2 * x for x in w]))
        self.conf = c
        step = [1 if self.o[i + 2] in OCT + TRI else 2 for i in V]
        ms = [np.array([m for m in itertools.product(*(range(0, d + 1, s) for d, s in zip(dk, step, strict=True))) if sum(m) == t]) for dk, t in zip(np.array(deg).T, tot, strict=True)]
        N = int(1.15 * max(map(len, ms))) + 50
        print("degrees", np.array(deg).T.tolist(), "total", tot.tolist(), "| monomials", [len(m) for m in ms], "points", N, flush=True)
        w = unit(N)
        v = np.concatenate([self.polys([x[s : s + 400] for x in w]) for s in range(0, N, 400)], 1)
        lg, out = np.array([np.log(w[i]) for i in V]), []
        for m, b in zip(ms, v, strict=True):
            a = np.exp(m @ lg).T
            x = np.linalg.lstsq(a, b, rcond=None)[0]
            big = np.abs(x) > 1e-7 * np.abs(x).max()
            print("  relative residual", f"{np.abs(a @ x - b).max() / np.abs(b).max():.1e}", "terms", int(big.sum()), "largest dropped / largest", f"{np.abs(x[~big]).max(initial=0) / np.abs(x).max():.1e}", flush=True)
            out.append((m[big], x[big].real))
        c = min(np.abs(x).min() for _, x in out)
        D = next(d for d in range(1, 40) if all(np.abs(x / c * d - np.round(x / c * d)).max() < 2e-4 for _, x in out))
        print("  every coefficient is an integer x", c / D)
        return {"order": self.o, "V": V, "step": step, "unit": c / D, "base": [[list(nm), round(3 * b)] for nm, b in self.base.items()], "P": [[m.tolist(), np.round(x / c * D).astype(int).tolist()] for m, x in out]}


def forms():
    return json.loads(gzip.decompress(FORMS.read_bytes())) if FORMS.exists() else {}


def fit(name):
    d = forms() | {name: Fit(M1().amp, ORDER[name]).run()}
    FORMS.write_bytes(gzip.compress(json.dumps(d, separators=(",", ":")).encode(), mtime=0))


# ---------------------------------------------------------------- the integral
class Form(Table):
    def __init__(self, amp, name):
        super().__init__(amp, ORDER[name])
        d = forms()[name]
        assert tuple(d["order"]) == tuple(self.o)
        self.V, self.step, self.left = d["V"], d["step"], dict(zip(self.nm, self.L, strict=True))
        self.base = {tuple(nm): b / 3 for nm, b in d["base"]}
        self.T = []
        for m, x in d["P"]:
            e = np.array(m)[:, 1:] // np.array(self.step[1:])         # the point at w = 1 drops out
            t = np.zeros(e.max(0) + 1)
            np.add.at(t, tuple(e.T), np.array(x) * d["unit"])
            self.T.append(t)

    def poly(self, w, size=False):
        """P_k(w); with SIZE the sum of the moduli of their terms"""
        out = []
        for t in self.T:
            sh = t.shape
            v = (np.abs(w[self.V[-1]]) + 0j if size else w[self.V[-1]]) ** self.step[-1]
            pw = v[None] ** np.arange(sh[-1])[:, None]
            t = (np.abs(t) if size else t).reshape(-1, sh[-1])
            t = (t @ pw.real) + 1j * (t @ pw.imag)
            for j in range(len(sh) - 2, -1, -1):
                t = t.reshape(-1, sh[j], len(v))
                x = (np.abs(w[self.V[j + 1]]) + 0j if size else w[self.V[j + 1]]) ** self.step[j + 1]
                r = t[:, -1].copy()
                for q in range(sh[j] - 2, -1, -1):
                    r = r * x + t[:, q]
                t = r
            out.append(t.reshape(-1))
        return out

    def outer(self, w):
        t = np.ones(len(w[0]), complex)
        for nm, b in self.base.items():
            t = t * mc.power(factor(w, nm), self.left[nm], b)
        return t

    def norm(self, w, u):
        x = 1.0
        for k, e in self.ell.items():
            x = x * (np.abs(u) if k == "0" else np.abs(u * u - w[k] ** 2)) ** (2 * e)
        return x

    def lead(self, w, i, z):
        return z - w[self.pole[i]] ** 2 if self.pole else 1.0

    def closed(self, w):
        z, t = [w[u] ** 2 for u in self.U], self.outer(w)
        for i, x in zip(self.U, z, strict=True):
            t = t * self.norm(w, w[i]) * self.lead(w, i, x)
        return t * np.conj(sum(p * e for p, e in zip(self.poly(w), esym(z), strict=False)))

    def inner(self, w, rng, m):
        """four independent estimates, one per point U, of int omega lead conj(omega x {1, z})"""
        N, ks = len(w[0]), [k for k, e in self.ell.items() if k != "0" and e]
        cen = np.array([0 * w[0]] + [g * w[k] for k in ks for g in (1, -1)])
        sc, s, out = np.sqrt(sum(abs(w[k]) ** 2 for k in ks) / len(ks)), mc.Sampler(1, (0,), False, rng), []
        for i in self.U:
            t = rng.beta(s.c, 1 - s.c, size=(m, N))
            u = cen[rng.integers(len(cen), size=(m, N)), np.arange(N)] + sc * (t / (1 - t)) ** (1 / s.k) * np.exp(2j * np.pi * rng.random((m, N)))
            d = sum(s.g(np.maximum(np.abs(u - c) / sc, 1e-300)) for c in cen) / sc**2 / len(cen)
            q = self.norm(w, u) * self.lead(w, i, u * u) / d
            out.append([np.where(np.isfinite(x), x, 0).mean(0) for x in (q, q * np.conj(u * u))])
        return out


def integrate(name, seed, blocks, size, m):
    seed, blocks, size, m = map(int, (seed, blocks, size, m))
    s, rng, t0 = Form(M1().amp, name), np.random.default_rng(seed), time.time()
    cuts, K = (1e2, 1e4, 1e6, 1e8), 5 if s.pole else 1
    vals, lost = {c: [] for c in cuts}, dict.fromkeys(cuts, 0)
    for _ in range(blocks):
        x, d = mc.Sampler(len(s.X), (0, 1, -1), True, rng).draw(size)
        w = [np.ones(size, complex)] + [None] * s.n
        for i, v in zip(s.X, x, strict=True):
            w[i] = v
        e, f = [1, 0, 0, 0, 0], [1, 0, 0, 0, 0]
        for a, b in s.inner(w, rng, m):
            e = [e[k] * a + (e[k - 1] * b if k else 0) for k in range(5)]
            f = [f[k] * abs(a) + (f[k - 1] * abs(b) if k else 0) for k in range(5)]
        tot = sum(np.conj(p) * q for p, q in zip(s.poly(w), e[:K], strict=True))
        err = 1e-16 * sum(p.real * q for p, q in zip(s.poly(w, True), f[:K], strict=True))        # rounding: the terms cancel when points come together
        v, ratio = (s.outer(w) * tot).real / d / (2 * np.pi * LAM) ** s.n, np.abs(tot) / err
        for c in cuts:
            ok = np.isfinite(v) & (ratio > c)
            vals[c].append(float(np.where(ok, v, 0).mean()))
            lost[c] += int((~ok).sum())
    n = blocks * size
    res = {str(c): [float(np.mean(v)), float(np.std(v) / np.sqrt(blocks - 1)), lost[c] / n] for c, v in vals.items()}
    print(name, "seed", seed, "samples", n, "inner", m, f"{time.time() - t0:.0f} s |", " | ".join(f"cut {float(c):.0e}: r = {a:.4f} +- {b:.4f}, left out {q:.3f}" for c, (a, b, q) in res.items()), flush=True)
    old = json.loads(OUT.read_text()).get("r", {}) if OUT.exists() else {}
    store(r=old | {f"{name} seed {seed}": {"samples": n, "inner": m, "cut 1e4": res[str(1e4)], "all cuts": res}})


def average(names):
    v = [x["cut 1e4"] for k, x in json.loads(OUT.read_text())["r"].items() if k.split()[0] in names]
    w = np.array([1 / b**2 for _, b, _ in v])
    a = np.array([a for a, _, _ in v])
    return float(a @ w / w.sum()), float(w.sum() ** -0.5), float(((a - a @ w / w.sum()) ** 2 * w).sum()), len(v)


def check():
    m, rng = M1(), np.random.default_rng(6)
    for name in ORDER:
        s = Form(m.amp, name)
        w = [np.ones(4, complex)] + [rng.normal(size=4) + 1j * rng.normal(size=4) for _ in range(s.n)]
        print(name, "closed form / general program - 1:", f"{np.abs(s.closed(w) / s.value(w) - 1).max():.1e}", "| pieces", len(s.C))
        o = list(ORDER[name])
        for a, b in zip(OCT, TRI, strict=True):
            o[o.index(a)] = b
        t = Table(m.amp, tuple(o))
        print("   weak triplet / octet - 1:", f"{np.abs(t.value(w) / s.value(w) - 1).max():.1e}", end="")
        far = 0
        for i, j in ((1, 2), (1, 3), (2, s.n), (4, 7), (s.n - 1, s.n)):
            o, z = list(ORDER[name]), list(w)
            o[i + 2], o[j + 2], z[i], z[j] = o[j + 2], o[i + 2], z[j], z[i]
            far = max(far, float(np.abs(Table.value(_swap(m.amp, tuple(o)), z) / s.value(w) - 1).max()))
        print(" | exchange of two fields with their points - 1:", f"{far:.1e}", flush=True)
    a = complex(m.amp.cubic([m.idx[x] for x in ("10.0", "0.3", "4.1")]))
    b = complex(m.amp.quartic([m.idx[x] for x in ("10.0", "92.2", "111.1", "121.0")], 1e-9, 1.7e-9)[0]) / 2 / np.pi
    x, y = m.v["0.3"] * m.v["4.1"], m.v["92.2"] * m.v["111.1"] * m.v["121.0"]
    print("F of 10.0:", round(a.real, 6), "x 0.3 4.1 +", round(GST * b.real, 6), "x 92.2 111.1 121.0 =", f"{abs(a * x + GST * b * y) / abs(x):.1e} of the first term")


def _swap(amp, o):
    t = Table.__new__(Table)
    acc = {k: w for k, w in mc.pieces(amp, list(o))[0].items() if abs(w) > 1e-12}
    keys = list(acc)
    t.nm, t.C, t.L = [nm for nm, _, _ in keys[0]], np.array([acc[k] for k in keys]), np.array([a for _, a, _ in keys[0]])
    d = [{nm: b for nm, _, b in k} for k in keys]
    t.R = np.array([[x[nm] for nm in t.nm] for x in d])
    return t


# ---------------------------------------------------------------- charges
def hand():
    m = M1()
    al = m.amp.al
    odd = lambda i: al.vec(i) - al.e(al.vec(i))  # noqa: E731
    ip = lambda a, b: tuple(abs(round(float(al.ip(a, b, t)), 3)) for t in (al.metl, al.metr))  # noqa: E731
    for t, k in (("octet", OCT), ("triplet", TRI)):
        i = k[0]
        print(t, "| even part squared, odd part squared (left, right):", ip(al.e(al.vec(i)), al.e(al.vec(i))), ip(odd(i), odd(i)))
    c = Counter()
    for j in m.p.ct.neu:
        i = m.idx[m.name[j]]
        assert ip(al.e(al.vec(i)), al.e(al.vec(OCT[0]))) == ip(al.e(al.vec(i)), al.e(al.vec(TRI[0])))
        c["neutral fields without odd part" if np.abs(odd(i)).max() < 1e-9 else "with odd part"] += 1
        a, b = (sorted({ip(odd(i), odd(k)) for k in ks}) for ks in ((*OCT, 27, 24, 31, 32), TRI))
        if a != b:
            c["touch octet" if any(max(x) for x in a) else "touch triplet"] += 1
    split = {n for n, i in m.idx.items() if any(max(ip(odd(i), odd(k))) for k in (*OCT, *TRI)) and m.name.index(n) in m.p.ct.neu}
    print(dict(c), "| even charges: the same for octet and triplet | of the 35 values, these tell them apart:", [n for n in m.on if n in split])
    store(split=sorted(split))


def solve(L, cost, r, n, extra=(), most=None, seconds=10):
    from scipy.optimize import Bounds, LinearConstraint, milp

    k = L.k
    A, lo, hi = L.a, r, r
    if most:
        A, lo, hi = np.vstack([A, np.r_[np.ones(n), np.zeros(k)]]), np.r_[lo, 0], np.r_[hi, most]
    b = sum(int((e > 0).sum()) for e in extra)                      # products already found, and their multiples, are cut off
    con, at = [LinearConstraint(np.hstack([A, np.zeros((len(A), b))]), lo, hi)], n + k
    for e in extra:
        s = np.flatnonzero(e)
        row = np.zeros(n + k + b)
        row[at : at + len(s)] = 1
        con.append(LinearConstraint(row, 1, len(s)))
        for z, i in enumerate(s):
            row = np.zeros(n + k + b)
            row[i], row[at + z] = 1, 80
            con.append(LinearConstraint(row, -np.inf, 80 + e[i] - 1))
        at += len(s)
    s = milp(np.r_[cost, np.zeros(k + b)], constraints=con, integrality=np.ones(n + k + b), bounds=Bounds(np.r_[np.zeros(n), np.full(k, -1e4), np.zeros(b)], np.r_[np.full(n, 80), np.full(k, 1e4), np.ones(b)]), options={"time_limit": seconds})
    return (None, s.status) if s.x is None else (np.rint(s.x[:n]).astype(int), s.status)


def largest(most="18", count="5"):
    import m4_exact_scale as sl

    m = M1()
    n, f = m.p.t.n, m.p.ct.blocks["8"][0] * 2
    size = np.log(GST * LAM * np.abs(np.array(list(m.v.values()))))
    r, L, got = (m.m.t - sum(m.m.x[j] for j in f)).astype(float), sl.Least(m.m, m.p.t.on), []
    for _ in range(int(count)):
        e, st = solve(L, -size, r, n, got, int(most))
        if e is None:
            break
        got.append(e)
        w = np.repeat(np.arange(n), e)
        print(int(e.sum()), "values | (g Lambda)^(n-1) x product", f"{np.exp(size @ e) / GST / LAM:.1e}", [m.on[i] for i in w], "| order-two twist fields", sum(m.amp.al.tw[m.idx[m.on[i]]] for i in w), "| allowed by the rules of the program", bool(m.p.t.ok([*f, *(m.p.t.on[i] for i in w)])), "| proved largest" if st == 0 else "| clock", flush=True)


def covered():
    import coefficient_rule_pictures as cp
    import coefficient_rule_zero as cz

    m = M1()
    for w in (W9, W10):
        ids, c = tuple([*OCT, *(m.idx[x] for x in w)]), Counter()
        for o in cp.assignments(m.amp, ids)[:: 1 if len(w) == 9 else 4]:
            f, _ = cz.forms(m.amp, o)
            c["skipped by the rule" if any(len(k) == 3 or k[1] == cz.ORIGIN for _, x, y in f for k in (*x, *y)) else "tested", "no piece" if not f else "pieces"] += 1
        print(len(w), "values, assignments of pictures:", dict(c), flush=True)


def sets():
    import m4_exact_scale as sl

    m, D = M1(), json.loads((cf.SCR / "cl_parts.json").read_text())
    split, c, first, res = set(json.loads(OUT.read_text())["split"]), Counter(), Counter(), []
    for d in D:
        on = [m.name.index(x) for x in d["names"]]
        L, g = sl.Least(m.m, on), []
        for k in "8W":
            j = m.p.ct.blocks[k][0][0]
            e, st = solve(L, np.ones(len(on)), (m.m.t - 2 * m.m.x[j]).astype(float), len(on), seconds=5)
            assert st == 0
            g.append(e)
        a, b = (int(e.sum()) for e in g)
        c[a, b] += 1
        if a == 2:
            first[tuple(d["names"][i] for i in np.flatnonzero(g[0]))] += 1
        res.append([a, b, set(W9) <= set(d["names"]), not split & set(d["names"])])
    print("values in the first product (octet, triplet): sets", dict(sorted(c.items())), "| products of two values", dict(first))
    print("sets that hold the nine values", sum(x[2] for x in res), "| sets with no field that tells octet from triplet", sum(x[3] for x in res), "of", len(res))
    for t, k in (("octet", OCT), ("triplet", TRI)):
        v, num = m.amp.quartic([*k, m.idx["62.0"], m.idx["91.0"]], 1e-9, 1.7e-9)
        print(t, "coefficient of 62.0 91.0:", np.round(complex(v) / 2 / np.pi, 6), "pieces", num)
    store(sets=[[a, b] for a, b, *_ in res])


def mass():
    m = M1()
    (r9, e9, x9, n9), (r10, e10, x10, n10) = average(("9a", "9b")), average(("10",))
    print(f"r9 = {r9:.3f} +- {e9:.3f} (chi2 {x9:.1f}, {n9} runs) | r10 = {r10:.3f} +- {e10:.3f} (chi2 {x10:.1f}, {n10} runs)")
    a, b = (np.prod([m.v[x] for x in w]) * (GST * LAM) ** (len(w) - 1) for w in (W9, W10))
    print("sizes of the two products", f"{abs(a):.3f} {abs(b):.3f}", "ratio", np.round(b / a, 4))
    import m1_exact_physics as mp

    res = {}
    for t, s in (("sign of the program", 1), ("other relative sign", -1)):
        q = abs(r9 * a + s * r10 * b)
        res[t] = [float(q), float(np.hypot(e9 * abs(a), e10 * abs(b))), float(q * mp.MS)]
        print(t, "| mass", f"{q:.2f} +- {res[t][1]:.2f} string units = {q * mp.MS:.1e} GeV, {q / res[t][1]:.0f} sigma from zero")
    miss = {}
    for ms, mf in cf.SCALES[:4]:
        row = []
        for g in (res["sign of the program"][2], res["other relative sign"][2]):
            z = [cf.best([(k, g if k in "8W" else v) for k, v in p], ms, mf, up=3, down=3)[0] for p in cf.draws()]
            row.append([min(z), max(z)])
        miss[f"{ms:.1e}"] = row
        print(f"m_S {ms:.1e}: miss of the three forces, every mass within a factor 3:", " | ".join(f"{x:.2f} to {y:.2f}" for x, y in row), flush=True)
    store(mass=res, miss=miss, average={"r9": [r9, e9], "r10": [r10, e10]}, values={k: abs(v) for k, v in m.v.items()})
    assert math.isfinite(r9)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])
