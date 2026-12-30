# ruff: noqa: E501, E741, UP031
r"""CORE-69: the ratios charm / top, strange / bottom, muon / tau of M56 at stored set 5, Higgs pair 60, 18 (report core-ratio56.md, R12060 to R12068)

symmetry   the hidden rotation that takes quark to lepton (a broken root of the lattice, lepton as fourth colour): fields, Higgs, values; next monomials of every light entry
exact      the three six-field coefficients: pieces, zero of the charm in the 60 choices of pictures, value of strange and muon in closed form and by Monte Carlo; control: the four-field terms of top, bottom, tau
frames     the zero of the charm for all the copies and three choices of the picture change; the zero is lost only if the three planes stop commuting
exit       the neutral values that tell quark from lepton and the first terms that use them; F equation of 25
sizes      D = 0 at set 5 (two free numbers), sizes of muon / tau and of the third family; measured ratios (arXiv:2510.01312) and one-loop running of equal top, bottom, tau
Amplitude: all vertices are exponentials (engine of m30_quartic); two fermions, one boson in picture -1, the others in picture 0; each integrated point costs 1 / (2 pi).
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python core_ratio56.py <command>      (each under two minutes)
"""
import copy
import itertools
import sys
import warnings
from collections import defaultdict
from functools import lru_cache

import higher_couplings_mc as mc
import numpy as np
from core_charm56 import ETA, G0, Case, Exact
from scipy.integrate import solve_ivp
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.special import gamma

A0 = np.pi * (gamma(1 / 3) / gamma(2 / 3))**3                          # int d^2z |z (1 - z)|^(-4/3)
THIRD = {"top": (221, 132, 60, 268), "bottom": (223, 240, 18, 268), "tau": (233, 234, 18, 268)}
SECOND = {"charm": (270, 140, 60, 268, 2, 26), "strange": (269, 243, 18, 268, 2, 26), "muon": (275, 244, 18, 268, 2, 26)}


class Tree:
    """N-field coefficients of W as sums of free-field integrals."""

    def __init__(self, q):
        self.q, self.n, self.opt = q, q.np, {}

    def zero_picture(self, i):
        q, out = self.q, []
        for a, r, v in q.pc:
            e = -float((v * q.d) @ q.b1[i])                              # power of conj(w - z) between picture change and field
            if e < 1e-6 and abs(q.C[a, r]) > 1e-12:
                assert abs(e) < 1e-6
                out.append((q.b1[i] + v, complex(q.C[a, r]) * q.eps(q.co(v)[0], q.co(q.b1[i])[0])))
        return out

    def pieces(self, f):
        """{(left exponents, right exponents) x 12 of the pairs i < j: weight}; fields: fermion, fermion, boson (-1), bosons (0)."""
        q, n, acc = self.q, len(f), defaultdict(complex)
        for i in f[3:]:
            if i not in self.opt:
                self.opt[i] = self.zero_picture(i)
        for c in itertools.product(*[self.opt[i] for i in f[3:]]):
            V = [q.fp[f[0]], q.fm[f[1]], q.b1[f[2]], *[x[0] for x in c]]
            if np.abs(sum(V)[:-1]).max() > 1e-6:
                continue
            w, K = np.prod([x[1] for x in c]), [q.co(x)[0] for x in V]
            t = K[0]
            for k in K[1:]:
                w, t = w * q.eps(t, k), t + k
            P = list(itertools.combinations(range(n), 2))
            L = tuple(round(12 * float(V[i][:self.n] @ V[j][:self.n])) for i, j in P)
            R = tuple(round(-12 * float((V[i][self.n:] * q.d[self.n:]) @ V[j][self.n:])) for i, j in P)
            acc[L, R] += w
        return {k: w for k, w in acc.items() if abs(w) > 1e-10}

    @staticmethod
    def margin(L, R, n=6):
        """least of (exponent + dimension) over the collisions; positive: the integral converges"""
        P = list(itertools.combinations(range(n), 2))
        return min(sum(a + b for (i, j), a, b in zip(P, L, R, strict=True) if i in s and j in s) / 12 + 2 * (k - 1) for k in range(2, n - 1) for s in itertools.combinations(range(n), k))

    @staticmethod
    def integral(L, R, n, samples=2000000, seed=1):
        """J / (2 pi)^(n - 3): field 0 at infinity, field 1 at 1, the last at 0"""
        s, P, v = mc.Sampler(n - 3, (0, 1), False, np.random.default_rng(seed)), list(itertools.combinations(range(n), 2)), []
        for _ in range(20):
            z, d = s.draw(samples // 20)
            one = np.ones(len(d), complex)
            p, x = [None, one, *z, 0 * one], one
            for (i, j), a, b in zip(P, L, R, strict=True):
                if i and (a or b):
                    x = x * mc.power(p[i] - p[j], a / 12, b / 12)
            v.append((np.where(np.isfinite(x), x, 0) / d).mean())
        v = np.array(v) / (2 * np.pi)**(n - 3)
        return v.mean(), abs(v.std() / 19**.5)

    def mu(self, f, samples=2000000):
        r = [(w, *self.integral(*k, len(f), samples)) for k, w in self.pieces(f).items()]
        return abs(sum(w * x for w, x, _ in r)), sum(abs(w) * e for w, _, e in r)

    def best(self, f, tries=60):
        """order of the fields with the largest margin among some that close (None: none closes)"""
        rng, out = np.random.default_rng(0), None
        for _ in range(tries):
            g = [f[i] for i in rng.permutation(len(f))]
            p = self.pieces(g)
            m = min((self.margin(*k) for k in p), default=None)
            if p and (out is None or m > out[0]):
                out = m, g
        return out


@lru_cache(None)
def setup():
    from core_forces import load
    C = Case()
    S = [s for s in load("core_forces_51.json")["sets"] if s["deg"] == 4 and s["X"]]
    on, o = sorted(map(int, S[5]["X"])), {tuple(z): o for o, z in C.parities()}[tuple(S[5]["z"])]
    P = C.M.P
    return C, Tree(Exact(C.M).q), S, on, o, P[269] - P[275]


def following(C, on, x, lo, top=60):
    """monomial of the values with at least `lo` factors in front of the fields x, least degree"""
    t, A, n = C.goal - C.X[list(x)].sum(0), np.c_[C.X[on].T, C.rows.T], len(on)
    U = np.linalg.svd(np.c_[A, t], full_matrices=False)
    U = U[0][:, U[1] > 1e-8].T
    c = np.r_[np.ones(n), np.zeros(len(C.rows))]
    z = milp(c, constraints=[LinearConstraint(U @ A, U @ t - 1e-6, U @ t + 1e-6), LinearConstraint(c[None], lo, top)], integrality=np.ones(len(c)), bounds=Bounds(0, top))
    return None if z.x is None else {C.c(on[i]): round(z.x[i]) for i in range(n) if z.x[i] > .5}


def symmetry():
    C, _, _, on, o, al = setup()
    P = C.M.P
    turn = lambda i: P[i] - (P[i] @ al) * al                             # noqa: E731
    print("root Q269 - L275: square", round(al @ al, 6), "| carrier of the string:", bool((np.abs(C.M.g - al).max(1) < 1e-6).any()))
    for i, j in ((269, 275), (223, 233), (243, 244), (240, 234)):
        print("   reflection takes", C.c(i), "to", C.c(j), ":", np.abs(turn(i) - P[j]).max() < 1e-6, "; same right side", np.abs(C.X[i, C.w:] - C.X[j, C.w:]).max() < 1e-6)
    ch = lambda L: {C.c(i): round(float(P[i] @ al), 1) for i in L if abs(P[i] @ al) > 1e-6}                 # noqa: E731
    even = [int(i) for i in C.free if not o[i]]
    print("charge under the root | H_d", ch([i for i in C.a["L+"] if not o[i]]), "| values of set 5", ch(on), "| even neutral fields", ch(even), "of", len(even))
    for n, t in (THIRD | SECOND).items():
        lo, out = 0, []
        for _ in range(3):
            m = following(C, on, t[:3], lo)
            if m is None:
                break
            out.append((sum(m.values()), m))
            lo = out[-1][0] + 1
        print(n, "degrees of its first terms", [k for k, _ in out], "; first", out[0][1])
    print("the two mixed entries of every matrix start at", [sum(following(C, on, t, 0).values()) for t in ((221, 140, 60), (270, 132, 60), (223, 243, 18), (269, 240, 18), (233, 244, 18), (275, 234, 18))], "values")


def exact():
    _, T, *_ = setup()
    print("A0 =", A0, "; A0 / sqrt 6 =", A0 / 6**.5, "(the 9.931 of R11961)")
    for n, t in THIRD.items():
        print(n, "mu4 =", "%.4f +- %.4f" % T.mu(t), "; closed form A0 / (2 pi sqrt 6) =", round(A0 / 6**.5 / 2 / np.pi, 5))
    P = list(itertools.combinations(range(6), 2))
    for n, t in SECOND.items():
        c = []
        for a, b, k in ((a, b, k) for a, b in P for k in range(6) if k not in (a, b)):
            p = T.pieces([t[i] for i in (a, b, k, *[i for i in range(6) if i not in (a, b, k)])])
            c.append((min((T.margin(*k) for k in p), default=9.), len(p)))
        print(n, "choices of fermions and picture -1:", len(c), "; with no piece left", sum(not x[1] for x in c))
        if n == "charm":
            continue
        for k, w in T.pieces(t).items():
            print("   one piece, weight", round(abs(w), 6), "= 1 / sqrt 54:", {p: (round(a / 12, 2), round(b / 12, 2)) for p, a, b in zip(P, *k, strict=True) if a or b})
        for g in (t, [t[i] for i in (0, 1, 4, 2, 3, 5)], [t[i] for i in (0, 2, 4, 1, 3, 5)]):
            print("   mu6 = %.3f +- %.3f" % T.mu(g, 8000000))
    print("closed form A0^3 / (2 (2 pi)^3 sqrt 54) =", A0**3 / 2 / (2 * np.pi)**3 / 54**.5, "; mu6 / mu4 = (A0 / 2 pi)^2 / 6 =", (A0 / 2 / np.pi)**2 / 6)


def frames():
    from m30_quartic import Quartic
    _, T, *_ = setup()
    q = T.q
    for seed in (None, 0, 3):
        U = T if seed is None else Tree(Quartic(q.s, seed))
        for n, (A, B, V, R) in {"charm": ((270,), (140, 141), (267, 268), (60, 2, 26)), "strange": ((269,), (243,), (267, 268), (18, 2, 26))}.items():
            v = [U.mu([a, b, c, *R], 400000)[0] for a, b, c in itertools.product(A, B, V)]
            print("frame", seed, n, "|mu6| over the copies", np.round(v, 3), "; root of the sum of squares", round(float(np.linalg.norm(v)), 3))
    k = [r for a, r, _ in q.pc if a == 2 and abs(q.C[2, r]) > 1e-12]
    bad = copy.copy(q)
    bad.C = dict(q.C)
    bad.C[2, k[1]] *= -1
    try:
        bad.check_dz()
        s = "still commute"
    except AssertionError as e:
        s = f"no longer commute ({e})"
    print("relative sign of the two root triangles of plane 3 changed: charm pieces", len(Tree(bad).pieces(SECOND["charm"])), "; planes", s)


def leave():
    C, T, S, _, o, al = setup()
    P, E = C.M.P, [int(i) for i in C.free if not o[i]]
    W = C.terms(o, E, 3)
    ch = lambda m: any(abs(P[i] @ al) > .1 for i in m)                   # noqa: E731
    for q, l, h in (((269, 243), (275, 244), 18), ((269, 243), (275, 244), 212), ((223, 243), (233, 244), 212)):
        mq, ml = (W.coupled((*t, h), top=3).get(3, []) for t in (q, l))
        print("same monomials for quark and lepton:", mq == ml, "|", *[C.c(i) for i in (*q, h)], "terms with three values", len(mq), "with root charge", sum(map(ch, mq)))
        for m in mq:
            r = []
            for t in (q, l):
                b = T.best((*t, h, *m))
                r.append("0 (no piece)" if b is None else "%.3f +- %.3f (margin %.2f, pieces %d)" % (*T.mu(b[1], 4000000), b[0], len(T.pieces(b[1]))))
            if r != ["0 (no piece)"] * 2:
                print("   ", [C.c(i) for i in m], "root charge" if ch(m) else "", "| quark", r[0], "| lepton", r[1], flush=True)
    print("F of 25 to three values:", [[C.c(i) for i in m] for ms in W.coupled((25,), top=3).values() for m in ms], "| stored sets with 295 on:", [n for n, s in enumerate(S) if "295" in s["X"]])
    w = [C.terms({tuple(z): o for o, z in C.parities()}[tuple(S[10]["z"])], sorted(map(int, S[10]["X"])), 3).coupled((270, 141, 60), top=3).get(3)]
    print("set 10, charm with H 60:", [[C.c(i) for i in m] for m in w[0]], "pieces", len(T.pieces([270, 141, 60, *w[0][0]])))


def run(m, g, y0, top=2e16):
    """one-loop supersymmetric running of equal top, bottom, tau from `top` to m; g: couplings at m"""
    b, t = np.array([33 / 5, 1, -3]), np.log(top / m)
    gu = (np.array(g)**-2. - b * t / 8 / np.pi**2)**-.5

    def f(_, v):
        a, y = v[:3]**2, v[3:]**2
        return np.r_[b * v[:3]**3, v[3] * (6 * y[0] + y[1] - 13 / 15 * a[0] - 3 * a[1] - 16 / 3 * a[2]), v[4] * (6 * y[1] + y[0] + y[2] - 7 / 15 * a[0] - 3 * a[1] - 16 / 3 * a[2]), v[5] * (4 * y[2] + 3 * y[1] - 9 / 5 * a[0] - 3 * a[1])] / 16 / np.pi**2
    return solve_ivp(f, (0, -t), np.r_[gu, y0, y0, y0], rtol=1e-9).y[3:, -1]


def sizes():
    C, _, _, on, _, _ = setup()
    H = np.c_[C.M.P[on].T, C.G.anom]
    U = np.linalg.svd(H, full_matrices=False)
    U = U[0][:, U[1] > 1e-6].T
    A, b = U @ C.M.P[on].T, -U @ C.G.anom / 12
    n = np.linalg.svd(A)[2][np.linalg.matrix_rank(A, tol=1e-6):]
    x0, i = np.linalg.lstsq(A, b, rcond=None)[0], [on.index(2), on.index(297)]
    sol = lambda t, s: x0 + n.T @ np.linalg.solve(n[:, i].T, np.array([t, s]) - x0[i])                       # noqa: E731
    o, a, c = sol(0, 0), sol(1, 0) - sol(0, 0), sol(0, 1) - sol(0, 0)
    print("D = 0 at set 5, t = X2, s = X297:", {C.c(f): f"{x:.0f} {y:+.0f} t {z:+.0f} s" for f, x, y, z in zip(on, o, a, c, strict=True)}, "; largest error", f"{np.abs(A @ sol(2, 1) - b).max():.0e}")
    k = (A0 / 2 / np.pi)**2 / 6 * ETA**2
    # MSSM at 2e16 GeV, SUSY scale 3 TeV, tan beta 10, 2022 data (table 5); SM at 1e16 GeV (table 1)
    D = {"MSSM 2e16 GeV": dict(c=1.39e-3, t=.4947, s=.98e-4, b=.550e-2, m=4.2334e-4, l=.7223e-2), "SM 1e16 GeV": dict(c=1.45e-3, t=.4454, s=1.29e-4, b=.606e-2, m=5.6745e-4, l=.9639e-2)}
    for nm, d in D.items():
        r = d["c"] / d["t"], d["s"] / d["b"], d["m"] / d["l"]
        t = ((9 + 4 * (r[2] / k)**2)**.5 - 3) / 2
        print(nm, "charm / top, strange / bottom, muon / tau =", *[f"{x:.5f}" for x in r], "| muon / strange", round(d["m"] / d["s"], 2), "tau / bottom", round(d["l"] / d["b"], 2), "| string: 0, equal, equal; muon / tau =", round(k, 4), "sqrt(X2 X26), measured at X2 =", round(t, 2), "; then the third family y =", *[round(A0 / 6**.5 / 2 / np.pi * ETA * G0 * (4 + t + s)**.5, 3) for s in (0, 3)], "(X297 = 0, 3)")
    # scale of the superpartners, couplings and bottom, tau, top there (tables 3 and 1 of the same reference)
    for m, g, (yb, yl, yt) in ((3e3, (.470536, .63273, 1.0047), (1.308e-2, 1.0161e-2, .8163)), (1e7, (.493977, .59493, .7649), (.961e-2, 1.0264e-2, .6462)), (1e9, (.509051, .57639, .6872), (.844e-2, 1.0201e-2, .5838))):
        for y0 in (.27, .32, .37, .5, .7):
            v = run(m, g, y0)
            c = yl / v[2]
            print(f"superpartners at {m:.0e} GeV, y = {y0}: tan beta {(1 / c**2 - 1)**.5:.0f}, top {v[0] * (1 - c * c)**.5:.2f} (measured {yt:.2f}), bottom / tau {v[1] / v[2]:.2f} (measured {yb / yl:.2f}: threshold {yb / yl * v[2] / v[1] - 1:+.2f})")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    {"symmetry": symmetry, "exact": exact, "frames": frames, "exit": leave, "sizes": sizes}[sys.argv[1]]()
