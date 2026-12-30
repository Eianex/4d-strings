# ruff: noqa: B023, E401, E501, E701, E702, E731, E741
r"""core-ratio11: do the products of eleven and twelve fields of M1 (551D40AD725A) vanish on its own equations F = 0?  (report core-ratio11.md, R13900 to R13919)

relation          : signs and sizes of the equations of 16.0 and 79.0 in the engine's convention, and the condition on the three coefficients of a group
symmetry          : every field without twist is a triple of the nine right-moving N = 2 factors; all exchanges of factors that could carry one product into another (or into itself)
build TAG [ORDER] : pieces of the integrand of TAG with its twist fields in ORDER, saved in WORK
margin TAG        : worst margins of convergence (positive = converges)
ratio SET SECS SEED W3 : random walk over the places with weight sqrt(sum f^2) for all integrals of SET at once (a: first group; B: r9, A and B of core-m1ideal; c: control against an exact number); every run is stored
size TAG SECS SEED: integral of |f| by plain sampling, for the common norm
divisors TOP      : lower equations with a product inside the square, B and the two groups
square            : is the integrand of the square zero, or odd under an exchange of equal fields?
summary           : averages, and the condition of the first group
TAG: a1 a2 a3 (first group: x 80 (10.1 28), x 80 (69.0 101.2), x 28 48 (101.2 115.0)), b1 b2 b3 (second group), sq (square of 3 48 52 61.1 109 104), B of core-m1ideal.  Units and folders as there.
Run: SCRATCH=.. LABELS=../L.pkl WORK=.. CORE_DATA=.. PYTHONPATH=../../../src:. python core_ratio11.py <command>      (each about a minute)
"""
import ctypes
import itertools
import json
import math
import os
import pickle
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import core_m1ideal as k
import core_m1vac as v
import m15_degree78_four_twist as ft
import numpy as np

OUT = k.OUT = Path(__file__).resolve().parents[1] / "data" / "core_ratio11.json"
Y, Z = "2.0 3.0 60.0 61.1 109.0", "10.1 60.0 109.0 118.0 119.0"
T3, T4 = "48.0 52.0 80.0 131.0", "48.0 48.0 52.0 131.0"
TEN = {"a1": (T3, f"{Y} 10.1 28.0"), "a2": (T3, f"{Y} 69.0 101.2"), "a3": (T4, f"{Y} 28.0 101.2 115.0"),
       "b1": (T3, f"{Z} 10.1 28.0"), "b2": (T3, f"{Z} 69.0 101.2"), "b3": (T4, f"{Z} 28.0 101.2 115.0"),
       "c1": ("35.1 33.0 31.2 76.0", ""),                       # control: exact number -0.7937
       "sq": ("48.0 48.0 52.0 52.0", "3.0 3.0 61.1 61.1 109.0 109.0 104.0 104.0")}
k.TEN.update(TEN)
Q79 = 1.98702 / v.GST / v.LAM                      # exact four-field number of 79.0 48.0 (101 115)


def relation():
    m = v.M1()
    for w in ("16.0 10.1 28.0", "16.0 69.0 101.2", "16.0 69.1 101.1", "79.0 10.1 80.0"):
        print(w, "coefficient", round(complex(m.amp.cubic([m.idx[x] for x in w.split()])).real, 4))
    for w in ("79.0 48.0 101.2 115.0", "79.0 48.0 101.1 115.1"):
        print(w, "coefficient", np.round(k.coefficient(w, 2.)[:2], 4), "exact size", round(Q79, 4))
    print(f"so F = 0 says (69 101) = (10.1 28) and 48 (101 115) = -(10.1 80) / {Q79:.4f};  a group X x [c1 80 (10.1 28) + c2 80 (69 101) + c3 / 2 28 48 (101 115)] vanishes if c1 + c2 = c3 / {2 * Q79:.4f}")


def triple(n):
    """x_j = momentum of the field on the nine factors: 1 or 0 without twist (0 = the field is charged under j), other values in the turned planes"""
    m = v.M1(); al = m.amp.al
    return tuple(round(6 * al.ip(al.vec(m.idx[n]), r, al.metr)) for _, r in al.pco)


def symmetry():
    """An exchange pi of the nine factors is a symmetry of the right-moving side if it commutes with the half turn (pairs 0-1 and 3-4, fixed 2 5 6 7 8); the reversed image of a field counts as the same field"""
    al = v.M1().amp.al; R = [r for _, r in al.pco]
    N = [next(j for j in range(9) if abs(R[j] - a @ al.N).max() < 1e-6) for a in R]
    print("the half turn on the nine factors:", N, "| products of the nine vectors (3 and 0 = orthogonal):", sorted({round(al.ip(a, b, al.metr)) + 1 for a in R for b in R}))
    can = lambda x: min(x, tuple(x[j] for j in N))
    G = [p for p in itertools.permutations(range(9)) if all(p[N[i]] == N[p[i]] for i in range(9))]
    print("exchanges that commute with it:", len(G))
    lab = lambda w: Counter(can(triple(n)) for n in w)
    fields = lambda t: " ".join(k.TEN[t]).split()
    B2 = "35.1 56.0 48.0 131.0 3.0 60.0 118.0 123.0 59.2 115.0"
    new = "3.0 35.1 48.0 60.0 59.1 115.1"
    case = {"a1 -> a2": (fields("a1"), fields("a2")), "b1 -> b2": (fields("b1"), fields("b2")), "a1 -> b1": (fields("a1"), fields("b1")), "B -> itself": (fields("B"), fields("B")), "B -> other half": (fields("B"), B2.split()),
            "square -> itself": (fields("sq"), fields("sq")), "bracket of 94.1": (f"{new} 111.0 119.0".split(), f"{new} 112.0 118.0".split()),
            "two halves of 87.1": (v.A6.split(), v.B6.split()), "10.1 28 -> 69 101 alone": ("16.0 10.1 28.0".split(), "16.0 69.0 101.2".split())}
    for t, (a, b) in case.items():
        A, C = lab(a), lab(b)
        ok = [p for p in G if Counter(can(tuple(x[p[i]] for i in range(9))) for x in A.elements()) == C]
        print(f"{t}: exchanges that work {len(ok)}", "" if len(ok) > 6 else ok)
    for n in "2.0 3.0 48.0 52.0 80.0 131.0 60.0 61.1 109.0 10.1 28.0 69.0 101.2 115.0 118.0 119.0 104.0".split():
        print("  ", n, triple(n))


def build(tag, order="0"):
    m, t0 = v.M1(), time.time(); tw, un = (x.split() for x in k.TEN[tag])
    T = list(dict.fromkeys([tuple(tw), *sorted(set(itertools.permutations(tw)))])); q = T[int(order)]
    ts = ft.terms(ft.form_of(m.amp), [m.idx[x] for x in q], [m.idx[x] for x in un])
    if ts is None: print(tag, order, q, "needs an excited twist field"); return
    P = [(w, {o: f.channel(o) for o in ft.ORDERS}) for w, f in ft.merged(ts, len(un))]
    name = tag if order == "0" else f"{tag}o{order}"
    (k.WORK / f"{name}.pkl").write_bytes(pickle.dumps((P, m.amp.al.nodd, len(un))))
    print(name, q, "pieces", len(ts), "different", len(P), "levels", [len(c["co"]) for c in P[0][1].values()] if P else 0, round(time.time() - t0), "s", flush=True)


def margin(name):
    e = Fast(name, 2.); n = e.n; r, worst = np.random.default_rng(3), []
    for c_ in range(1, 4):
        for s in itertools.combinations(range(n + 1), c_):
            for c in (0, 1, "oo", .31 + .43j)[:3 + (c_ > 1)]:
                b = np.exp(r.normal(size=(n + 1, 3)) * .4 + 2j * np.pi * r.random((n + 1, 3))); f = []
                for eps in (1e-3, 1e-4):
                    z = b.copy()
                    for i in s: z[i] = 1 / (eps * b[i]) if c == "oo" else c + eps * b[i]
                    f.append(np.nanmax(abs(e.corr(z[0], list(z[1:])))))
                p, d = np.log10(f[0] / f[1]), 2 * (c_ - (c == .31 + .43j)); worst.append((float(p - d if c == "oo" else p + d), s, str(c)))
    worst.sort(key=lambda t: t[0]); un = ["x", *k.TEN[name.split("o")[0]][1].split()]
    print(name, "worst margins", [(round(a, 2), [un[i] for i in s], c) for a, s, c in worst[:4]], flush=True)


def value(e, z, chunk=4000):
    return np.concatenate([e.corr(z[0, a:a + chunk], list(z[1:, a:a + chunk])) for a in range(0, z.shape[1], chunk)]).real


SUM_C = r"""
#include <complex.h>
typedef double complex z;
/* out[t] = sum_p A[t][p] sum_{e in piece p} c[e] L[t][il[e]] R[t][ir[e]] S[t][is[e]] */
void total(long n, long np, long nl, long nr, long ns, const long *first, const int *il, const int *ir, const int *is, const z *c, const z *A, const z *L, const z *R, const z *S, z *out) {
  for (long t = 0; t < n; t++) { z o = 0; const z *a = A + t * np, *l = L + t * nl, *r = R + t * nr, *s = S + t * ns;
    for (long p = 0; p < np; p++) { z w = 0; for (long e = first[p]; e < first[p + 1]; e++) w += c[e] * l[il[e]] * (r[ir[e]] * s[is[e]]); o += a[p] * w; }
    out[t] = o; } }
"""


def library():
    """the innermost sum in C, compiled into WORK the first time"""
    so = k.WORK / "core_ratio11_sum.so"
    if not so.exists():
        c = k.WORK / f"sum{os.getpid()}.c"; c.write_text(SUM_C); subprocess.run(["gcc", "-O3", "-fcx-limited-range", "-shared", "-fPIC", "-o", f"{so}.{os.getpid()}", str(c)], check=True); os.replace(f"{so}.{os.getpid()}", so)
    f = ctypes.CDLL(str(so)).total; P = ctypes.c_void_p; f.argtypes = [ctypes.c_long] * 5 + [P] * 10; f.restype = None; return f


class Fast(k.Eng):
    """same numbers as Eng.value, with the left and right exponentials of the lattice sum taken apart and only the entries of M that are not zero"""
    def __init__(self, tag, lim=4.):
        super().__init__(tag, lim); self.F = []
        self.sum = library(); uniq = lambda x: np.unique(np.round(x, 6), axis=0, return_inverse=True)
        for U, M, E in self.B:
            h = U.shape[1] // 4; (l, il), (r, ir), (t, it) = uniq(U[:, 0::2]), uniq(U[:, 1::2][:, :h]), uniq(U[:, 1::2][:, h:]); p, c = np.nonzero(M)
            self.F.append((l, r, t, *(np.ascontiguousarray(x.ravel()[c], np.int32) for x in (il, ir, it)), np.ascontiguousarray(M[p, c]), np.r_[np.flatnonzero(np.r_[True, np.diff(p) > 0]), len(p)].astype(np.int64), E))
        self.key = {id(b): f for b, f in zip(self.B, self.F, strict=True)}

    def value(self, b, x, ys):
        out = np.empty(len(x), complex); miss = np.empty(len(x))
        for a in range(0, len(x), 256):
            s = slice(a, a + 256); out[s] = self.part(self.key[id(b)], x[s], [y[s] for y in ys]); miss[s] = self.miss
        self.miss = miss; return out

    def part(self, F, x, ys):
        l, r, u, il, ir, iu, c, first, E = F; m = len(ys); self.miss = np.zeros(len(x)); lq = k.modulus(x); q = np.exp(lq); q14 = np.exp(lq / 4); q2 = q * q; one = np.ones_like(x)
        c3, c4 = k.t4s(one, q, q2); c2 = k.t2(one, q14, q2)
        nu = [np.sqrt(y / x) * ft.rf(1 - y / x, 1 - y, np.ones_like(y), 9) / (np.pi * c3**2) for y in ys]; s = [np.exp(1j * np.pi * a) for a in nu]
        L, th4 = [np.log(x), np.log(1 - x), np.log(c2), np.log(c3), np.log(c4)], []
        for z, y in zip(s, ys, strict=True):
            a, b = k.t4s(z, q, q2); th4.append(b); t1, t2 = k.t1(z, q14, q2), k.t2(z, q14, q2)
            self.miss = np.maximum(self.miss, abs(c2**2 / c3**2 * t1**2 / b**2 / y - 1)); L += [np.log(t1), np.log(t2), np.log(a), np.log(b)]
        for i, j in itertools.combinations(range(m), 2):
            a, b = k.t1(s[i] / s[j], q14, q2), k.t1(s[i] * s[j], q14, q2); pr = (ys[i] - ys[j]) * (th4[i] * th4[j])**2 * (c3 / (c4 * c2))**2
            sm = abs(a) < abs(b); a, b = np.where(sm, pr / b, a), np.where(sm, b, pr / a); L += [np.log(a), np.log(b)]
        L, T = np.array(L), np.array([lq, *(2j * np.pi * a for a in nu)])
        A = np.exp((E[..., 0] + E[..., 1]) @ L.real + 1j * ((E[..., 0] - E[..., 1]) @ L.imag))
        h = r.shape[1]; X = [np.ascontiguousarray(q.T) for q in (A, np.exp(l @ T), np.exp(r @ T[:h].conj()), np.exp(u @ T[h:].conj()))]; out = np.empty(len(x), complex)
        self.sum(len(x), len(A), len(l), len(r), len(u), *(q.ctypes.data for q in (first, il, ir, iu, c, *X, out))); return out


# ---------------------------------------------------------------- random walk: ratios of integrals, the common normalisation drops out
class Walk:
    """N walkers over the places z[0..n-1] with weight g = sqrt(sum_k (w_k Re f_k)^2); f_k = integrand k at its own places, times a normalised density for the places it does not use.
    MEMBERS: (name of the pieces, places in the order of its points, weight w_k).  Moves: one place drawn anew around another; a ball of places scaled, or moved as a whole; two places exchanged"""
    def __init__(self, members, n, N, seed, lim=2.):
        self.M = [(Fast(t, lim) if pl else None, list(pl), w) for t, pl, w in members]; self.n, self.N, self.rng = n, N, np.random.default_rng(seed)
        self.G = [k.mc.Sampler(n, (0, 1), False, self.rng, near=a, far=4 - a) for a in k.NE]; self.tried, self.taken = np.zeros(5), np.zeros(5)

    def mix(self, p, C):
        """density of one place p given the others C (rows)"""
        r = np.maximum(abs(p - C), 1e-300); return sum(G.g(r) for G in self.G).mean(0) / len(self.G)

    def values(self, z):
        C = np.vstack([z, np.zeros(z.shape[1]), np.ones(z.shape[1])]); D = np.maximum(abs(z[:, None] - C[None]), 1e-300); D[range(self.n), range(self.n)] = 1.
        ok = (D[:, self.n + 1].min(0) > 1e-7) & (abs(z).min(0) > 1e-7) & (abs(z).max(0) < 1e7)
        for i in range(self.n):
            for j in range(i): ok &= D[i, j] > 1e-6 * np.minimum(abs(z[i]), 1 + 0 * abs(z[j]))
        out = np.zeros((len(self.M), z.shape[1])); s = np.flatnonzero(ok)
        for a, (e, pl, w) in enumerate(self.M):
            f = e.corr(z[pl[0], s], [z[i, s] for i in pl[1:]]).real / (2 * np.pi * v.LAM)**len(pl) if pl else np.ones(len(s))
            have = [z[i, s] for i in pl] + [np.zeros(len(s)), np.ones(len(s))]
            for i in sorted(set(range(self.n)) - set(pl)): f = f * self.G[0].g(np.maximum(abs(z[i, s] - np.array(have)), 1e-300)).mean(0); have.append(z[i, s])   # soft law only: next to nothing of it lies in the places cut away
            out[a, s] = w * f
        return np.where(np.isfinite(out), out, 0)

    def start(self, sweeps=40):
        s = k.Ada(self.n, self.rng); z, d, ok = s.draw(sweeps * self.N); f = self.values(z); g = np.where(ok, np.sqrt((f**2).sum(0)), 0) / d; g = np.minimum(g, 50 * g.mean())
        q = self.rng.choice(len(g), self.N, p=g / g.sum()); self.z, self.f = z[:, q], f[:, q]; self.g = np.sqrt((self.f**2).sum(0))

    def step(self):
        r, n, N = self.rng, self.n, self.N; z = self.z.copy(); J = np.ones(N); kind = r.choice(5, N, p=[.35, .3, .1, .2, .05]); good = np.ones(N, bool); I = np.arange(N)
        i = r.integers(n, size=N); c = (i + 1 + r.integers(n + 1, size=N)) % (n + 2)                       # a place, and another place or 0 or 1
        ext = lambda y: np.vstack([y, np.zeros(N), np.ones(N)])
        Z = ext(z); zi, zc = Z[i, I], Z[c, I]
        lam = np.exp(r.choice([.1, .5, 2.], N) * r.normal(size=N) + 1j * r.choice([.1, .6, 3.], N) * r.normal(size=N))
        m = np.flatnonzero(kind == 0)                                                                     # one place drawn anew
        if len(m):
            a = r.integers(3, size=len(m)); R = np.empty(len(m))
            for q, G in enumerate(self.G):
                b = np.flatnonzero(a == q); t = r.beta(G.c, 1 - G.c, size=len(b)); R[b] = (t / (1 - t))**(1 / G.k)
            new = zc[m] + R * np.exp(2j * np.pi * r.random(len(m))); oth = np.array([Z[[j for j in range(n + 2) if j != i[w]], w] for w in m]).T
            J[m] = self.mix(zi[m], oth) / self.mix(new, oth); z[i[m], m] = new
        d = abs(Z - zc); ri = abs(zi - zc); ball, far = d <= ri * (1 + 1e-12), d >= ri * (1 - 1e-12); free = np.arange(n + 2)[:, None] < n; notc = np.arange(n + 2)[:, None] != c
        for t, S in ((1, ball & free & notc), (2, far & free & notc)):                                    # a ball, or all that is outside it, scaled and turned about its centre
            S = S & (kind == t); y = np.where(S[:n], zc + lam * (z - zc), z); z = np.where(kind == t, y, z); J = np.where(kind == t, abs(lam)**(2 * S.sum(0)), J)
            e = abs(ext(z) - zc); q = e <= e[i, I] * (1 + 1e-12) if t == 1 else e >= e[i, I] * (1 - 1e-12); good &= (kind != t) | ((q & free & notc) == S).all(0)
        S = ball & free; p = r.integers(n + 2, size=N); zp = Z[p, I]; shift = (lam - 1) * (zc - zp); w = kind == 3          # a ball about a place moved as a whole, by a turn and scale of its centre about p
        z = np.where(S[:n] & w, z + shift, z); J = np.where(w, abs(lam)**2, J); e = abs(ext(z) - (zc + shift)); q = e <= ri * (1 + 1e-9); good &= ~w | ((c < n) & ~S[p, I] & ((q & free) == S).all(0) & ~(ball & ~free).any(0) & ~(q & ~free).any(0))
        w = np.flatnonzero((kind == 4) & (c < n)); z[i[w], w], z[c[w], w] = zc[w], zi[w]
        f = np.zeros_like(self.f); s = np.flatnonzero(good); f[:, s] = self.values(z[:, s]); g = np.sqrt((f**2).sum(0))
        yes = r.random(N) * self.g < g * J; yes &= g > 0
        for t in range(5): self.tried[t] += (kind == t).sum(); self.taken[t] += (yes & (kind == t)).sum()
        self.z[:, yes], self.f[:, yes], self.g[yes] = z[:, yes], f[:, yes], g[yes]


SETS = {"a": ([("a1o1", (0, 1, 2, 3, 4, 5, 6, 7), 1.), ("a2o1", (0, 1, 2, 3, 4, 5, 7, 6), 1.), ("a3o2", (0, 1, 2, 3, 4, 5, 7, 6, 8), 1.)], 9),
        "c": ([("c1", (0,), 1.), ("c1o1", (1,), 1.), ("one", (), 1.)], 2),               # the same number twice, two arrangements, against a density of integral 1
        "B": ([("r9", (0, 1, 2, 3, 4, 5), 1.), ("A", (0, 1, 3, 4, 5, 2, 6), 1.), ("B", (0, 1, 3, 5, 2, 4, 6), 1.)], 7),     # A and B of core-m1ideal against the number of nine fields r9
        "a12": ([("a1o1", (0, 1, 2, 3, 4, 5, 6, 7), 1.), ("a2o1", (0, 1, 2, 3, 4, 5, 7, 6), 1.)], 8),
        "b12": ([("b1o1", (0, 1, 2, 3, 4, 5, 6, 7), 1.), ("b2o1", (0, 1, 2, 3, 4, 5, 7, 6), 1.)], 8)}


def ratio(name, secs, seed, w3="1", N="300", lim="2"):
    """one walk for all integrals of SETS[name]; stores the means of f_k / g (common unknown norm) with their covariance over walkers"""
    mem, n = SETS[name]; W = np.array([1.] * min(2, len(mem)) + [float(w3)] * (len(mem) - 2)); w = Walk([(t, pl, x) for (t, pl, _), x in zip(mem, W, strict=True)], n, int(N), int(seed), float(lim))
    w.start(); t, H, D = time.process_time(), [], []; fine = [Fast(t_, 4.) if pl else None for t_, pl, _ in mem]; j = 0
    while time.process_time() - t < float(secs):
        w.step(); H.append(w.f / w.g); j += 1
        if j % 40 == 0:                           # the lattice sum with more levels at the places of the walkers
            old, w.M = w.M, [(e, pl, x) for e, (_, pl, x) in zip(fine, w.M, strict=True)]; D.append((w.values(w.z) - w.f) / w.g); w.M = old
    H = np.array(H)[len(H) // 5:]; a = H.mean(0); m, C = a.mean(1) / W, np.atleast_2d(np.cov(a)) / a.shape[1] / np.outer(W, W); D = np.array(D); q = D.mean((0, 2)) / W, D.std((0, 2)) / (D.shape[0] * D.shape[2])**.5 / W
    print(name, "seed", seed, "w3", w3, "steps", len(H), "| means", np.round(m, 4), "+-", np.round(np.diag(C)**.5, 4), "| more levels add", np.round(q[0], 4), "+-", np.round(q[1], 4), "| mean sizes", np.round(abs(H).mean((0, 2)) / W, 3), "| moves", np.round(w.taken / w.tried, 2), flush=True)
    k.store("walks", {f"{name} seed {seed} w3 {w3} lim {lim}": dict(mean=m.tolist(), cov=C.tolist(), more=[x.tolist() for x in q], steps=len(H), walkers=int(N))})


def divisors(top="8"):
    """which equations of a neutral field, to TOP fields, have a product inside: the square of twelve fields, B, and one product of each group"""
    import core_review1_terms as ct
    j = {n: i for i, n in enumerate(ct.NAME)}
    for tag, w in (("square", " ".join(TEN["sq"])), ("B", " ".join(k.TEN["B"])), ("first group, 10.1 28", " ".join(TEN["a1"])), ("first group, twelve fields", " ".join(TEN["a3"])), ("second group, 10.1 28", " ".join(TEN["b1"]))):
        f, hit, n = [j[x] for x in w.split()], {}, len(w.split())
        for m in range(2, int(top)):
            for q in sorted({tuple(sorted(f[i] for i in s)) for s in itertools.combinations(range(n), m)}):
                h = -ct.HASH[list(q)].sum()
                for a in ct.NEU:
                    if ct.HASH[a] == h and ct.allowed([a, *q], 0): hit.setdefault(ct.NAME[a], []).append(k.nm(q))
        print(tag, "| equations with a product inside:", {a: b if len(b) < 5 else f"{len(b)} products, shortest {b[0]}" for a, b in hit.items()}, flush=True)


def square():
    for t in ("sq", "sqo1"):
        e = Fast(t, 2.); s = k.Ada(e.n + 1, np.random.default_rng(1)); z, _, ok = s.draw(256); y = list(z[1:]); f = e.corr(z[0], y); q = np.isfinite(f) & ok; un = TEN["sq"][1].split()
        print(t, "places where the integrand is zero:", int((f[q] == 0).sum()), "of", int(q.sum()), end=" | exchanged / not, median: ")
        for a in range(0, 8, 2):
            u = list(y); u[a], u[a + 1] = u[a + 1], u[a]; print(un[a], round(float(np.median((e.corr(z[0], u) / f).real[q])), 9), end="  ")
        print()


def size(name, secs=45, seed=5):
    """integral of the size |Re f| of one integrand by plain sampling: turns the unknown norm of a walk into units of Lambda (rare large points: good to about 20 per cent)"""
    e = Fast(name, 2.); s = k.Ada(e.n + 1, np.random.default_rng(int(seed))); w, t = [], time.process_time()
    while time.process_time() - t < float(secs): z, d, ok = s.draw(16000); f = abs(value(e, z)) / d; w.append(np.where(np.isfinite(f) & ok, f, 0))
    w = np.concatenate(w) / (2 * np.pi * v.LAM)**(e.n + 1); r = float(w.mean()), float(w.std() / len(w)**.5); print(name, "seed", seed, "integral of |f|", np.round(r, 3), "points", len(w)); k.store("size", {f"{name} seed {seed}": r})


def summary():
    """runs of one kind put together with weights = steps; condition of the group and its error; the unknown norm drops out of every quotient"""
    d, res = json.loads(OUT.read_text()), {}
    for name in SETS:
        r = [x for key, x in d["walks"].items() if key.split()[0] == name]
        if not r: continue
        n = np.array([x["steps"] for x in r], float); p = n / n.sum(); M = np.array([np.array(x["mean"]) + x["more"][0] for x in r]); C = np.array([np.array(x["cov"]) + np.diag(np.square(x["more"][1])) for x in r])
        m, c = p @ M, np.einsum("i,ijk->jk", p**2, C); e = np.diag(c)**.5; chi = float(sum((a - m) @ np.linalg.solve(b, a - m) for a, b in zip(M, C, strict=True)))
        print(name, [t for t, *_ in SETS[name][0]], "runs", len(r), "steps", int(n.sum()), "| means", np.round(m, 4), "+-", np.round(e, 4), f"| chi2 {chi:.1f} for {len(m) * (len(r) - 1)}")
        lin = lambda q: (float(np.array(q) @ m), float((np.array(q) @ c @ np.array(q))**.5)); quot = lambda i, j: (m[i] / m[j], abs(m[i] / m[j]) * math.sqrt(max(c[i, i] / m[i]**2 + c[j, j] / m[j]**2 - 2 * c[i, j] / m[i] / m[j], 0)))
        if name == "a":
            s, h, t = lin([1, 1, -1 / (2 * Q79)]), lin([.5, -.5, 0]), lin([1, 1, 0]); res["first group"] = dict(sum=s, half=h, two=t)
            print(f"   c1 + c2 - c3 / {2 * Q79:.4f} = {s[0]:.4f} +- {s[1]:.4f}; without c3: {t[0]:.4f} +- {t[1]:.4f}; size (c1 - c2) / 2 = {h[0]:.4f} +- {h[1]:.4f}; c2 / c1 =", np.round(quot(1, 0), 3))
        if name == "c": print("   control: number / 1 =", np.round(quot(0, 2), 4), np.round(quot(1, 2), 4), "exact", round(-2**(-1 / 3), 4)); res["control"] = quot(0, 2)
        if name == "B":
            print("   A / r9 =", np.round(quot(1, 0), 3), "asked", round(Q79, 4), "; B / r9 =", np.round(quot(2, 0), 3), "asked 0, core-m1ideal", round(-.2206 / .1497 / 2, 3), "; B from zero:", round(abs(m[2]) / e[2], 1), "errors"); res["B over r9"], res["A over r9"] = quot(2, 0), quot(1, 0)
    k.store("summary", res)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
