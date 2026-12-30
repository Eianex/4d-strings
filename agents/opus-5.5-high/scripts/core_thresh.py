# ruff: noqa: E501, E741
r"""core-thresh: one-loop string thresholds of M56, own partition function, exact lattice sums, integral over the fundamental domain  (report core-thresh.md, R12940 to R12959)

    1/alpha_a(mu) = k_a x + (b_a / 2 pi) ln(M_s / mu) + Delta_a / 4 pi,     Delta_a = int_F d^2 tau / tau_2 (B_a - b_a),     B_a = -2 str r0^2 (Q_a^2 - k_a / (8 pi tau_2))        [hep-th/9205070]
The string is a shift orbifold of one even lattice: left L' (rank 22, det 3) glued to the right E6, times the bosonised right fermions; generator V = (W; rho/6, s), s = (0, 1, 1, -2)/6.  Pair (a, b) of powers:
    e(-a b V^2 / 2) / 6 x  sum over L' + c g + a W of q^(p^2/2) e(b W.p) (1, Q, Q^2) / eta^24  x  conj[ sum over E6 + c + a rho/6 with e(b rho/6 . k), the same for V - S with r0^2, / eta^12 ]
L' = {y in L + j d, y.d whole} with L = N(D4^6) minus an A2 = five D4 and one sqrt2 A2 glued by 64 words, so every left sum is a finite sum of products of six small theta sums (vectors to norm TOP).
Families of pairs, each modular invariant: gcd(a, b, 6) = 1; 2 (the turn of order 3); 3 (the turn of order 2, which leaves the plane of 1/3 still: the only N = 2 one).
Input: core_check56_input.json (R11880).  Nothing of the older threshold programs is imported.

control : the published Z3 string with the standard embedding, by the same class          (2 seconds)
m56 modular | m56 coarse | m56 fine, then table : b, Delta, families, modular errors, two meshes, b against the massless fields   (one after another, 110 seconds in all; parts in CORE_TMP)
forces  : adds Delta to the misses of M1 (R7746) and M56, masses of the points as stored   (20 seconds)
open    : the tower of the open direction of M56 (pair 289 + 297), whole steps only: sign of the change of Delta at large size
Run: CORE_DATA=<data folder> PYTHONPATH=. python core_thresh.py <command>
"""
import itertools
import json
import os
import sys
from functools import lru_cache
from math import gcd
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1] / "data"
DATA, OUT = Path(os.environ.get("CORE_DATA", HERE)), HERE / "core_thresh.json"
TOP = 14.
D4 = np.array([[2, -1, -1, -1], [-1, 2, 0, 0], [-1, 0, 2, 0], [-1, 0, 0, 2]], float)
K = np.array([[4, -2], [-2, 4]], float)
E6 = 2 * np.eye(6)
for _i, _j in ((0, 1), (1, 2), (2, 3), (3, 4), (2, 5)):
    E6[_i, _j] = E6[_j, _i] = -1
RHO = np.linalg.solve(E6, np.ones(6))
CLASS = np.linalg.inv(E6)[0]                                            # a weight of the class 1, norm 4/3
e = lambda x: np.exp(2j * np.pi * x)   # noqa: E731


def store(**new):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    OUT.write_text(json.dumps(d | new, indent=1) + "\n")


def short(G, s, top=TOP):
    """all x in Z^n + s with x G x <= top"""
    n, low = len(G), np.linalg.cholesky(G).T                            # x G x = |low x|^2, low upper triangular
    x, left = np.zeros((1, n)), np.array([top + 1e-9])
    for i in range(n - 1, -1, -1):
        off = x[:, i + 1:] @ low[i, i + 1:] / low[i, i]
        r = np.sqrt(np.maximum(left, 0)) / low[i, i]
        lo, hi = np.ceil(-off - r - s[i] - 1e-9).astype(int), np.floor(-off + r - s[i] + 1e-9).astype(int)
        m = np.maximum(hi - lo + 1, 0)
        k = np.repeat(np.arange(len(x)), m)
        z = lo[k] + np.arange(len(k)) - np.repeat(np.cumsum(m) - m, m)
        x, left = x[k], left[k].copy()
        x[:, i] = z + s[i]
        left -= (low[i, i] * (x[:, i] + off[k]))**2
    return x


def eta(tau):
    q, out = e(tau), e(tau / 24)
    for n in range(1, 40):
        out = out * (1 - q**n)
    return out


def times(a, b):
    """jets [1, Q_1..Q_D, Q_1^2..Q_D^2]"""
    D = len(a) // 2
    o, p, q = slice(0, 1), slice(1, 1 + D), slice(1 + D, None)
    return np.concatenate([a[o] * b[o], a[p] * b[o] + a[o] * b[p], a[q] * b[o] + 2 * a[p] * b[p] + a[o] * b[q]])


class String:
    """grams: components of the left lattice; words: glue (coordinates); W, g: shift and class vector; T: directions [D, n] (coordinates), k = 2 T^2; d: extra shift of order 3 or None"""

    def __init__(self, grams, words, W, g, T, N, x, s, d=None):
        n = [len(G) for G in grams]
        self.sl = [slice(sum(n[:i]), sum(n[:i + 1])) for i in range(len(n))]
        self.G = np.zeros((sum(n), sum(n)))
        for q, G in zip(self.sl, grams, strict=True):
            self.G[q, q] = G
        self.grams, self.words, self.W, self.g, self.N, self.x, self.s, self.d = grams, np.array(words), W, g, N, x, np.array(s), d
        self.T = np.array(T) @ self.G                                   # Q = p . T
        self.k = 2 * np.einsum("ai,ai->a", self.T, np.array(T))
        self.V2 = W @ self.G @ W - x @ E6 @ x - self.s @ self.s
        assert abs(N * self.V2 / 2 - round(N * self.V2 / 2)) < 1e-6, "level"
        self.fam = sorted({gcd(gcd(a, b), N) for a in range(N) for b in range(N)} - {N})

    @lru_cache(None)   # noqa: B019
    def _vec(self, i, s):
        x = short(self.grams[i], np.array(s))
        n = np.einsum("ij,jk,ik->i", x, self.grams[i], x)
        u, inv = np.unique(np.round(n, 10), return_inverse=True)
        q = x @ self.T[:, self.sl[i]].T
        return x, u, inv, np.c_[np.ones(len(x)), q, q * q]

    def left(self, a, b, c, tau):
        """sum over L' + c g + a W of q^(p^2/2) e(b W.p) (1, Q, Q^2)"""
        out = 0
        for j, l in itertools.product(range(3 if self.d is not None else 1), repeat=2):
            d = 0 if self.d is None else self.d
            base, ins = a * self.W + c * self.g + j * d, b * self.W + l * d
            tot = None
            for i, q in enumerate(self.sl):                             # the few different sums of a component, then all words at once
                keys = [tuple(np.round(v % 1, 9) % 1) for v in base[q] + self.words[:, q]]
                uk = sorted(set(keys))
                table = []
                for key in uk:
                    x, u, inv, jets = self._vec(i, key)
                    z = jets * e(x @ self.grams[i] @ (ins[q] if np.ndim(ins) else 0 * x[0]))[:, None]
                    f = np.array([np.bincount(inv, y.real, len(u)) + 1j * np.bincount(inv, y.imag, len(u)) for y in z.T])
                    table.append(f @ np.exp(1j * np.pi * np.outer(u, tau)))
                r = np.array(table).swapaxes(0, 1)[:, [uk.index(y) for y in keys]]                   # [jet, word, tau]
                tot = r if tot is None else times(tot, r)
            tot = tot.sum(1)
            out = out + (tot if self.d is None else tot * e(-l * a * (self.W @ self.G @ d)) / 3)
        return out

    def right(self, a, b, c, tau):
        """complex conjugate still to be taken: the phase e(+b x.k)"""
        k = short(E6, a * self.x + c * CLASS)
        u, inv = np.unique(np.round(np.einsum("ij,jk,ik->i", k, E6, k), 10), return_inverse=True)
        f = e(b * (k @ E6 @ self.x))
        r = (np.bincount(inv, f.real) + 1j * np.bincount(inv, f.imag)) @ np.exp(1j * np.pi * np.outer(u, tau))
        tot, m = 0, np.arange(-9, 10)
        for half, sign in itertools.product((0, .5), (0, .5)):          # V: odd sum; S: even sum
            y = 1
            for i in range(4):
                z = m + half + a * self.s[i]
                y = y * ((e(sign * m + b * self.s[i] * z) * (z * z if i == 0 else 1)) @ np.exp(1j * np.pi * np.outer(z * z, tau)))
            tot = tot + y / 2 * (1 if half == 0 and sign == 0 else -1)
        return r * tot

    def raw(self, tl, tr):
        """[family, 1 + 2 D, points]; left sums only at the different tau_L"""
        ul, il = np.unique(np.round(tl, 12), return_inverse=True)
        out = np.zeros((len(self.fam), 1 + 2 * len(self.k), len(tl)), complex)
        nl, nr = eta(ul)**24, eta(tr)**12
        for a, b in itertools.product(range(self.N), repeat=2):
            f = gcd(gcd(a, b), self.N)
            if f == self.N or (a, b) > (-a % self.N, -b % self.N):       # (-a, -b) gives the same as (a, b): p -> -p
                continue
            two = 1 if (a, b) == (-a % self.N, -b % self.N) else 2
            for c in range(3):
                out[self.fam.index(f)] += -2 * two / self.N * e(-a * b * self.V2 / 2) * (self.left(a, b, c, ul) / nl)[:, il] * (self.right(a, b, c, tr) / nr).conj()
        return out

    def B(self, tau):
        r, D = self.raw(tau, tau), len(self.k)
        return r[:, 1 + D:] - self.k[:, None] / (8 * np.pi * tau.imag) * r[:, :1]

    def modular(self):
        rng = np.random.default_rng(1)
        t = rng.uniform(-.5, .5, 4) + 1j * rng.uniform(.9, 1.2, 4)
        z = [self.B(u) * u.imag for u in (t, t + 1, -1 / t)]
        return [float(abs(w - z[0]).max() / abs(z[0]).max()) for w in z[1:]]

    def integral(self, n=(10, 8, 10, 24), cut=40.):
        """(b, Delta) [family, direction].  Above tau_2 = 1 the mean over tau_1 is taken with tau_L = tau_1 + i, tau_R = tau_1 + i (2 tau_2 - 1): same mean, no large terms that cancel"""
        lg = np.polynomial.legendre.leggauss
        (x, wx), (y, wy), (z, wz) = lg(n[0]), lg(n[1]), lg(n[2])
        u = np.r_[(x + 1) / 4, -(x + 1) / 4]
        lo = np.sqrt(1 - u * u)[:, None]
        p = (u[:, None] + 1j * (lo + (1 - lo) * (y + 1) / 2)).ravel()
        w = (np.r_[wx, wx][:, None] / 4 * wy * (1 - lo) / 2).ravel()
        ed = [1, 1.5, 2.5, 4.5, 9, 18, cut]
        t2 = np.concatenate([(s + t) / 2 + (t - s) / 2 * z for s, t in itertools.pairwise(ed)] + [[80.]])
        wt = np.concatenate([(t - s) / 2 * wz for s, t in itertools.pairwise(ed)])
        t1 = np.arange(n[3]) / n[3]
        m = self.raw(np.tile(t1 + 1j, len(t2)), (t1 + 1j * (2 * t2[:, None] - 1)).ravel())
        m = m.reshape(*m.shape[:2], len(t2), n[3]).mean(-1)
        D = len(self.k)
        c0, b = m[:, :1, -1].real, m[:, 1 + D:, -1].real                # massless part
        hi = m[:, 1 + D:, :-1] - self.k[:, None] / (8 * np.pi * t2[:-1]) * m[:, :1, :-1]
        r = ((self.B(p) - b[..., None]) / p.imag * w).sum(-1) + ((hi - b[..., None]) / t2[:-1] * wt).sum(-1) - self.k / (8 * np.pi * cut) * c0
        assert abs(r.imag).max() < 1e-6, abs(r.imag).max()
        return b, r.real


def show(S, names):
    print("modular errors T, S:", S.modular(), "| levels", S.k.round(6), flush=True)
    b, D = S.integral()
    b2, D2 = S.integral((14, 12, 14, 32), 80.)
    print("change of Delta between two meshes and cuts", abs(D - D2).max(), "of b", abs(b - b2).max())
    for i, f in enumerate(S.fam):
        print(f"family {f}: b/k", (b2[i] / S.k).round(6), "Delta/k", (D2[i] / S.k).round(8))
    print("total:", names, "\n   b", b2.sum(0).round(6), "\n   Delta/k", (D2.sum(0) / S.k).round(8), flush=True)
    return b2, D2, float(abs(D - D2).max())


def control():
    """Z3, standard embedding, E6 point (no moduli dependence without N = 2 sectors): b = 72 for SU(3) and E6, -90 for E8"""
    w4 = np.linalg.inv(D4)
    cl = [np.zeros(4), w4[1], w4[2], w4[3]]
    words = [np.r_[cl[i], cl[i], cl[j], cl[j], np.zeros(6)] for i in range(4) for j in range(4)]     # E8 = two D4 glued
    # D4 simple roots: centre e2 - e3, others e1 - e2, e3 - e4, e3 + e4; the vector (1, 1, -2, 0)/3
    R = np.array([[0, 1, -1, 0], [1, -1, 0, 0], [0, 0, 1, -1], [0, 0, 1, 1]], float)
    assert np.allclose(R @ R.T, D4)
    co = lambda v: np.linalg.solve(R.T, np.array(v, float))             # noqa: E731
    W = np.r_[co([1 / 3, 1 / 3, -2 / 3, 0]), np.zeros(12), RHO / 3]
    z = lambda i, v: np.r_[np.zeros(4 * i), co(v) / 2, np.zeros(18 - 4 * i)]                          # noqa: E731
    S = String([D4] * 4 + [E6], words, W, np.r_[np.zeros(16), CLASS], [z(0, [1, -1, 0, 0]), z(1, [1, -1, 0, 0]), z(2, [1, -1, 0, 0])], 3, RHO / 3, [0, 1 / 3, 1 / 3, -2 / 3])
    b, D, err = show(S, ["SU(3)", "E6", "E8"])
    print("Delta(E6) - Delta(E8) =", D.sum(0)[1] - D.sum(0)[2], "| 0.0680012 b - 9.8875106 (R6581):", .0680012 * b.sum(0) - 9.8875106)
    store(control={"b": b.sum(0).tolist(), "Delta": D.sum(0).tolist(), "mesh": err})


def frame():
    """(String of M56 with its directions, program core_check56, names)"""
    import core_check56 as cc
    cc.DATA = DATA
    M = cc.M56()
    S, C = M.S, np.array(cc.C, float)
    inp = json.loads((DATA / "core_check56_input.json").read_text())
    f = lambda v: np.array([float(x) for x in v])                       # noqa: E731
    Ci = np.linalg.inv(C)
    # one root of every simple factor of the unbroken group
    P = np.array(M.R, float) / 36
    J, left, roots = np.round(P @ Ci @ P.T).astype(int), set(range(len(P))), []
    while left:
        c = [left.pop()]
        for i in c:
            new = [j for j in left if J[i, j]]
            left -= set(new)
            c += new
        roots.append((len(c), P[c[0]]))
    col, weak = np.array(inp["colour"][0], float), np.array(inp["weak"][0], float)
    hid = [(n, r) for n, r in sorted(roots, key=lambda t: t[0]) if not any(abs(r @ Ci @ q) > .1 for q in (col, *np.array(inp["colour"], float), weak))]
    names = ["colour", "weak", "Y"] + [f"hidden, {n} roots" for n, _ in hid]
    Y = np.array([float(y) for y in M.Y])
    T = [Ci @ col / 2, Ci @ weak / 2, Ci @ Y] + [Ci @ r / 2 for _, r in hid]
    gen = [f(x) for x in cc.niemeier()[22:]]                            # the 64 words
    d = f(np.array([cc.Q(x) for x in inp["d"]], dtype=object) @ cc.CI)
    X = String([D4] * 5 + [K], gen, f(S.W), f(S.g), T, 6, RHO / 6, [0, 1 / 6, 1 / 6, -1 / 3], d)
    return X, M, names


def m56(part):
    """part = modular, coarse or fine: three separate runs; `table` joins them"""
    X, M, names = frame()
    if part == "modular":
        n = np.array([m for *_, m in M.P], float)
        q, r = (np.array(v, float) / 36 @ (X.T @ np.linalg.inv(X.G)).T for v in ([p for _, p, _ in M.P], M.R))
        store_part(part, {"names": names, "level": X.k.tolist(), "b, massless fields": (n @ q**2 - 3 * (r**2).sum(0)).tolist(), "modular errors T, S": X.modular()})   # sum of T(R) - 3 C_2
    else:
        b, D = X.integral() if part == "coarse" else X.integral((14, 12, 14, 32), 80.)
        store_part(part, {"b by family (1, 2, 3)": b.tolist(), "Delta by family": D.tolist()})


def store_part(part, d):
    p = Path(os.environ["CORE_TMP"])
    (p / f"core_thresh_{part}.json").write_text(json.dumps(d))


def table():
    m, c, f = (json.loads((Path(os.environ["CORE_TMP"]) / f"core_thresh_{p}.json").read_text()) for p in ("modular", "coarse", "fine"))
    k, b, D = np.array(m["level"]), np.array(f["b by family (1, 2, 3)"]), np.array(f["Delta by family"])
    err = float(abs(D - np.array(c["Delta by family"])).max())
    print("modular errors T, S", m["modular errors T, S"], "| change of Delta between two meshes and cuts", err)
    assert abs(b.sum(0) - m["b, massless fields"]).max() < 1e-6
    t = D.sum(0) / k
    for i, n in enumerate(m["names"]):
        print(f"{n:18s} k {k[i]:.4f} b {b.sum(0)[i]:9.4f} (fields {m['b, massless fields'][i]:9.4f}) | b/k by family", (b[:, i] / k[i]).round(4), "| Delta/k by family", (D[:, i] / k[i]).round(6), f"| Delta/k {t[i]:.6f} | 1/alpha {D.sum(0)[i] / 4 / np.pi:.4f}")
    print("family 2 against half of R6581, 0.0680012 b - 9.8875106 k / 2: largest difference", abs(D[1] - .0680012223 * b[1] + 9.8875106 / 2 * k).max())
    print("Delta/k: colour - weak", t[0] - t[1], "| colour - Y", t[0] - t[2], "| over 4 pi:", (t[0] - t[1]) / 4 / np.pi, (t[0] - t[2]) / 4 / np.pi)
    store(M56={"names": m["names"], "level": k.tolist(), "b by family (1, 2, 3)": b.tolist(), "Delta/k by family": (D / k).tolist(), "Delta/k": t.tolist(), "mesh": err, "modular errors T, S": m["modular errors T, S"]})


M1 = np.array([-6.82010302, -6.27655853, -6.65713273])                  # R7746, Delta/k of Y, weak, colour


def forces():
    """largest error of 1/alpha at M_Z without and with Delta_a / 4 pi, conventions of core_forces1.py; M56: the pairs of core_check70"""
    import core_forces1 as cf
    d = json.loads(OUT.read_text())["M56"]["Delta/k"]
    p6 = [tuple(q) for q in json.loads(OUT.read_text())["M56, 41 pairs and the tuned Higgs, GeV (core_check70)"]]
    p6.remove(("Higgs or L", min(q for k, q in p6 if k == "Higgs or L")))
    high, out = cf.high, {}
    for name, K, sets, D in (("M1", cf.K1, cf.draws(), M1), ("M56", cf.K56, [p6], np.array([d[2], d[1], d[0]]))):
        shift = K * D / 4 / np.pi
        print(name, "shift of 1/alpha (Y, weak, colour)", shift.round(3), "| per level, colour - weak and colour - Y", ((D[2] - D[:2][::-1]) / 4 / np.pi).round(3))
        c = np.linspace(-2, 1, 300001)
        print("   the miss cannot change by more than the smallest over c of max |shift_a - k_a c| =", round(float(np.abs(shift[:, None] - K[:, None] * c).max(0).min()), 3), "(at fixed M_s)")
        for ms, mf in ((2.5e3, 2.5e3), (1e7, 3e3), (1e8, 3e3), (1e9, 3e3), (1e9, 1e9)):
            row = {}
            for f in (1, 3, 10):
                for tag, sg in (("without", 0), ("with", 1)):
                    cf.high = lambda a, b, x, sg=sg, shift=shift: (lambda r: (r[0] - sg * shift, r[1]))(high(a, b, x))   # noqa: E731
                    v = []
                    for q in sets:                                      # coarse grid in x = 1/alpha of the string, then a fine one: the grid alone moves the miss by 0.2
                        z = cf.best(q, ms, mf, np.arange(5, 32, 1.) if name == "M56" else np.arange(6, 20, 1.), K=K, up=f, down=f)
                        v.append(cf.best(q, ms, mf, z[2] + np.arange(-.9, .95, .1), K=K, up=f, down=f)[0])
                    row[f"x{f} {tag}"] = [min(v), max(v)]
            cf.high = high
            out[f"{name} {ms:.1e} {mf:.1e}"] = row
            print(f"  m_S {ms:.1e} m_f {mf:.1e} |", " | ".join(f"{k} {a:.2f}" + (f" to {b:.2f}" if b - a > .005 else "") for k, (a, b) in row.items()), flush=True)
    store(forces=out)


def open_():
    """tower of the open direction of M56 (core-open): every step holds the 48 carriers and the 122 matter multiplets of two hands; b' of one step = 2 (matter - carriers)"""
    from core_hidden56 import m56 as build
    M = build()
    P, X = M.P, np.c_[M.k, M.h]
    p, x, q = P[289], X[289], np.round(P @ P[289], 6)
    cl = np.array([np.allclose(y, x) for y in X]) & (q == 0)
    hyp, vec = P[(q == 0) & ~cl], np.vstack([M.g[np.abs(M.g @ p) < 1e-6], P[cl]])
    assert (len(hyp), len(vec)) == (122, 48)
    out = {}
    for n, t, k in (("colour", M.c[0] / 2, 1), ("weak", M.w[0] / 2, 1), ("Y", M.Y, 5 / 3)):
        out[n] = float(2 * (((hyp @ t)**2).sum() - ((vec @ t)**2).sum()) / k)
        assert abs(2 * t @ t - k) < 1e-3
    print("b' / k of one step of the tower:", out, "| 1/alpha per level moves by + b'/(2 pi k) ln(M_s / m) for every step below M_s")
    store(open=out)


if __name__ == "__main__":
    globals()[sys.argv[1].replace("open", "open_")](*sys.argv[2:])
