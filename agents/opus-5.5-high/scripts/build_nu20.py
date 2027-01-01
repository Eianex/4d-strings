# ruff: noqa: E501, E702, E731, E741, B023
"""build-nu20: D20 with S = v J and the couplings it inherits (build-loop20): forces and the two heaviest light neutrinos

needs build_nolock.py, build_nolock_hand.py (branch build-nosusytop) on PYTHONPATH, local/nolock and local/loop20
A mass is  M x^n v^b EPS^(4k) (g^2/16 pi^2)^e : n large scalars, b breakers (v = M_R / M), k powers of S^4, e = 1 for what superpartners forbid at tree level.
Tree level (e = 0): matter with matter by scalars of one hand only, with n + b + 4k - 1 (one more with a Higgs) picture changes, counted plane by plane up to n = 5 (above four changes: lattice and signs);
a partner of a separated force with matter by ONE conjugate scalar.  One loop (e = 1): any scalars and conjugates, n counted up to 3 with at most n + 1 picture changes, exact charges above that (n = 5)

check FILE         : D = 0 in all directions, S, orders of what feels SU(8)
survey FILES       : short lines for several points
protected LISTS    : exact charges of the neutral fermions at every point of lists every_*.pkl
run FILE X S SEEDS : forces, top, neutrinos on the grid of X and S (lists with commas)
"""
import itertools
import pickle
import sys
from collections import defaultdict

import build_end8 as Z
import build_nolock as B
import numpy as np
from build_end8 import Js, find, g, p, s
from build_nolock_hand import MS, SM, A, above
from cypari2 import Pari

MOST = 5
ELL = .37 / 16 / np.pi**2
pari = Pari(); pari.allocatemem(400 * 10**6); pari.default("realprecision", 60)
W = np.random.default_rng(11).integers(1, 2**61, (2, 33), dtype=np.int64)
HL = lambda q: np.round(72 * np.atleast_2d(q)).astype(np.int64) @ W[0]
HR = lambda r: np.atleast_2d(r).astype(np.int64) @ W[1][:9]
np.seterr(over="ignore")
C6 = np.array([c for c in B.changes() if c[6:].sum() == 6])                # picture changes of one hand
PIC = [np.zeros((1, 9), np.int64)]
for _ in range(4):
    PIC.append(np.unique((PIC[-1][:, None] + C6[None]).reshape(-1, 9), axis=0))
PIC = [np.unique(HR(x)) for x in PIC]
C2 = np.vstack([B.changes(), np.zeros((1, 9), int)])                       # both hands, "up to" n changes
TWO = [np.zeros((1, 9), np.int64)]
for _ in range(3):
    TWO.append(np.unique((TWO[-1][:, None] + C2[None]).reshape(-1, 9), axis=0))
TWO = [np.unique(HR(x)) for x in TWO]
E6 = Z.BE.basis(np.vstack([C6[:, :6], C6[:, :6]])).astype(float); E6i = np.linalg.pinv(E6)


def pictures(d, n):
    """can n picture changes give the right labels d (rows)?  exact up to n = 4; above, a number of changes >= 0 in each plane and the lattice of the E6 labels"""
    if n <= 4:
        return np.isin(HR(d), PIC[n])
    k = np.round(d[:, :6] @ E6i)
    return (d[:, 6:] >= 0).all(1) & (d[:, 6:].sum(1) == 6 * n) & (np.abs(k @ E6 - d[:, :6]).max(1) < 1e-6)


MASSES = pickle.load(open(f"local/loop20/masses_{Z.K0}_0_8_0.pkl", "rb"))
K, uo = B.KIND, np.array([-1, 0, 1, 0])
H8 = np.abs(p.f @ g.H.T).max(1) < 1e-6
at = lambda w: np.flatnonzero((p.lf == 2 * np.array(w)).all(1) & H8)
KINDS = {"d": (at(K["d"]), at(-K["d"])), "L": (at(K["L"]), at(-K["L"])), "Q": (at(K["Q"]), at(-K["Q"])), "u": (at(uo), at(-uo)), "e": (at(K["e"]), at(-K["e"]))}
N0, TERMS = at([0] * 4), p.tops()[2]
PUSH = {"d": (2 / 9, 0, 1 / 3), "L": (1 / 3, 1 / 3, 0), "Q": (1 / 9, 1, 2 / 3), "u": (8 / 9, 0, 1 / 3), "e": (2 / 3, 0, 0)}


class Rules:
    def __init__(self, on, br):
        self.on, self.br = np.array(on), np.array(br)
        assert (p.br[self.on, 6:].sum(1) == 6).all() and (p.br[self.br, 6:].sum(1) == 6).all()
        U = np.unique(np.c_[HL(-p.b[self.on]), -p.br[self.on]], axis=0)     # left number, right labels
        self.T = [np.zeros((1, 10), np.int64)]
        for _ in range(MOST):
            z = (self.T[-1][:, None] + U[None]).reshape(-1, 10)
            z = z[np.unique(np.c_[z[:, 0], HR(z[:, 1:])], axis=0, return_index=True)[1]]
            self.T.append(z[np.argsort(z[:, 0], kind="stable")])
        V, a = np.vstack([U, -U]), [np.zeros((1, 10), np.int64)]
        for _ in range(3):
            z = (a[-1][:, None] + V[None]).reshape(-1, 10)
            z = z[np.unique(np.c_[z[:, 0], HR(z[:, 1:])], axis=0, return_index=True)[1]]
            a.append(z[np.argsort(z[:, 0], kind="stable")])
        self.any = a
        k = [(-p.b[i], -p.br[i]) for i in self.br]
        two = {(int(HL(a + c)[0]), int(HR(b + d)[0])): (a + c, b + d) for (a, b), (c, d) in itertools.combinations_with_replacement(k, 2)}
        self.B = [[(np.zeros(33), np.zeros(9, int))], k, list(two.values())]
        sg = [(c * a, c * b) for a, b in k for c in (1, -1)]
        two = {(int(HL(a + c)[0]), int(HR(b + d)[0])): (a + c, b + d) for (a, b), (c, d) in itertools.combinations_with_replacement(sg, 2)}
        self.G = [self.B[0], sg, list(two.values())]
        self.S = -p.b[Js].sum(0), -p.br[Js].sum(0)
        self.number = Z.exact(self.on, self.br, False)
        self.one = {(int(a), int(b)): c for idx, c in ((self.on, (1, 0)), (self.br, (0, 1))) for a, b in zip(HL(p.b[idx]), HR(p.br[idx]), strict=True)}

    def tree(self, a, r, c, extra):
        """least n (99 = none up to 5) with the fixed scalars c = (left, right) in, EXTRA = how many they are"""
        a, r, out = a + HL(c[0])[0], r + c[1], np.full(len(a), 99)
        for n, T in enumerate(self.T):
            if n + extra == 0:
                continue
            todo = np.flatnonzero(out == 99)
            i, j = np.searchsorted(T[:, 0], -a[todo], "left"), np.searchsorted(T[:, 0], -a[todo], "right")
            w = np.repeat(np.arange(len(todo)), j - i)
            if len(w):
                y = np.concatenate([T[x:y, 1:] for x, y in zip(i, j, strict=True) if y > x])
                good = pictures(-(y + r[todo][w]), n + extra - 1)
                out[todo[np.unique(w[good])]] = n
        return out

    def loop(self, a, r, c, extra):
        """the same at one loop: any scalars, up to n + EXTRA + 1 picture changes of both hands (counted up to three, free above)"""
        a, r, out = a + HL(c[0])[0], r + c[1], np.full(len(a), 99)
        for n, T in enumerate(self.any):
            todo = np.flatnonzero(out == 99)
            i, j = np.searchsorted(T[:, 0], -a[todo], "left"), np.searchsorted(T[:, 0], -a[todo], "right")
            w = np.repeat(np.arange(len(todo)), j - i)
            if len(w):
                y = np.concatenate([T[x:y, 1:] for x, y in zip(i, j, strict=True) if y > x])
                good = np.isin(HR(y + r[todo][w]), TWO[n + extra + 1]) if n + extra < 3 else np.ones(len(w), bool)
                out[todo[np.unique(w[good])]] = n
        return out

    def sizes(self, q, r, higgs=0):
        """for each total (q, r): list of (n, b, k, e)"""
        q, r = np.atleast_2d(q), np.atleast_2d(r)
        a, b, h = HL(q), HR(r), r[:, 6:].sum(1)
        out = [[] for _ in q]
        mm = np.flatnonzero(h == 6 - 6 * higgs)
        for nb in range(3):
            for k in (0, 1):
                best = np.full(len(mm), 99)
                for x, y in self.B[nb]:
                    best = np.minimum(best, self.tree(a[mm], r[mm], (x + k * self.S[0], y + k * self.S[1]), nb + 4 * k + higgs))
                for i, n in zip(mm, best, strict=True):
                    if n < 99:
                        out[i].append((int(n), nb, k, 0))
        if not higgs:
            for i in np.flatnonzero(h == -6):
                z = self.one.get((int(-a[i]), int(-b[i])))
                if z:
                    out[i].append((*z, 0, 0))
        num = {k: self.number(q + k * self.S[0], r + k * self.S[1]) for k in (0, 1, -1)}
        for k in (0, 1, -1):
            for nb in range(3):
                idx = np.flatnonzero(num[k] <= nb)
                if nb and k == 0:
                    idx = idx[[not any(z[1] < nb and z[3] == 1 for z in out[i]) for i in idx]]
                if k:
                    idx = idx[num[0][idx] > nb]
                if not len(idx):
                    continue
                n = np.full(len(idx), 5)
                for x, y in self.G[nb]:
                    n = np.minimum(n, self.loop(a[idx], r[idx], (x + k * self.S[0], y + k * self.S[1]), nb + 4 * abs(k) + higgs))
                for i, z in zip(idx, n, strict=True):
                    if num[k][i] == nb:
                        out[i].append((int(z), nb, abs(k), 1))
        return out

    def matrix(self, I, J, h=None):
        if not len(I) or not len(J):
            return []
        i, j = np.repeat(I, len(J)), np.tile(J, len(I))
        x = self.sizes(p.f[i] + p.f[j] + (0 if h is None else p.b[h]), p.fr[i] + p.fr[j] + (0 if h is None else p.br[h]), int(h is not None))
        return [x[a * len(J):(a + 1) * len(J)] for a in range(len(I))]


def value(t, x, v, ep, ell=ELL):
    return np.array([[max((x**n * v**b * ep**(4 * k) * ell**e for n, b, k, e in y), default=0.) for y in r] for r in t], float)


def heavy(t):
    """sizes of the masses of a matrix with generic numbers"""
    return np.exp(-B.sizes(-np.log(np.maximum(t, 1e-43)))) if t.size else np.zeros(0)


class Point:
    def __init__(self, name):
        z = pickle.load(open(name, "rb"))
        self.R = R = Rules(z[0], z[1])
        self.T = {nm: R.matrix(*y) for nm, y in KINDS.items()}
        self.more = []                                                    # whole multiplets of SU(4) x SU(2) x SU(2) (x hidden), above M_R
        done, self.E8 = set(), np.zeros(3)
        for l, A_ in g.by.items():
            cb = (*l[:3][::-1], l[3], l[4], *l[5:][::-1])
            if l in done:
                continue
            done |= {l, cb}
            J, real = g.by.get(cb, []), l == cb
            if any(l[5:]) and not real:
                self.E8 += (g.slopes(l) if len(A_) > len(J) else g.slopes(cb))[:3] * abs(len(A_) - len(J))
            t = []
            for a, _ in A_:
                q = [v[np.abs(p.f[v] @ g.span + p.f[a] @ g.span).max(1) < 1e-6][0] for _b, v in J]
                t += R.matrix(np.array([a]), np.array(q, int)) if q else []
            if real and (l[3] + l[4] + l[0] + l[2]) % 2 == 1:
                for i in range(len(t)):
                    t[i][i] = []
            sl = (g.slopes(l) if real else g.slopes(l) + g.slopes(cb))[:3]
            if t and sl.any():
                self.more.append((sl, t))
        self.SC = np.zeros(3)                                              # scalars at their one-loop mass
        for z in MASSES:
            lab = np.round(g.all @ p.b[z["members"]].T).astype(int).T
            for y in lab[(lab >= 0).all(1)]:
                self.SC += g.slopes(tuple(y))[:3] / 2 / (2 * np.pi) * np.log(MS / (np.sqrt(abs(z["m2"]) * .37) * 7.4e17))
        self.n8 = self.eights()
        self.NN, self.D = None, {}

    def eights(self):
        """powers of x of the masses S x^n of the four antieights, scalars of one hand"""
        I, J = find(p.f, [0], -1), find(p.f, [1], -1)
        i, j = np.repeat(I, len(J)), np.tile(J, len(I))
        c = -p.b[Js[0]], -p.br[Js[0]]
        n = self.R.tree(HL(-(p.f[i] + p.f[j])), -(p.fr[i] + p.fr[j]), c, 1)
        self.o8 = n.reshape(len(I), len(J))
        return B.sizes(self.o8 * 1.)

    def forces(self, x, ep, strong=False, ell=ELL):
        lx, best = -np.log(x), (99,)
        push = [(sl, w) for sl, t in self.more for w in heavy(value(t, x, 0., ep, ell))]
        for q in range(500, 880, 4):
            MR = 10**(q / 50)
            v, lg = MR / MS, np.log(MS / MR)
            ms = {nm: sorted(MS * heavy(value(t, x, v, ep, ell))) if t else [] for nm, t in self.T.items()}
            a = np.array([A[0] * 5 / 3, A[1], A[2]]) - np.array([SM[0] * 5 / 3, SM[1], SM[2]]) / (2 * np.pi) * np.log(MR / 91.19)
            for nm, z in ms.items():
                a = a - sum((2 * np.array(PUSH[nm]) / (2 * np.pi) * np.log(MR / max(w, 91.19)) for w in z if w < MR), np.zeros(3))
            r = np.array([a[2], a[1], a[0] - 2 / 3 * a[2]]) - np.array(above()) / (2 * np.pi) * lg - self.SC
            for sl, w in push:
                r = r - sl / (2 * np.pi) * min(lg, -np.log(max(w, 1e-30)))
            if strong:
                r = B.strong(r, self.E8, MR, MS)
            else:
                for n in self.n8:
                    r = r - self.E8 / 4 / (2 * np.pi) * min(lg, n * lx - np.log(ep))
            if min(w for z in ms.values() for w in z) > 1e3:
                best = min(best, ((r.max() - r.min()) / 2, MR, r.round(1).tolist(), {nm: [f"{w:.0e}" for w in z] for nm, z in ms.items()}), key=lambda z: z[0])
        return best

    def neutral(self):
        if self.NN is None:
            i, j = np.triu_indices(len(N0))
            y = self.R.sizes(p.f[N0[i]] + p.f[N0[j]], p.fr[N0[i]] + p.fr[N0[j]])
            self.NN = [[None] * len(N0) for _ in N0]
            for a, b, c in zip(i, j, y, strict=True):
                self.NN[a][b] = self.NN[b][a] = c
            for h in sorted({z for *_, z in TERMS}):
                self.D[h] = self.R.matrix(KINDS["L"][0], N0, h)
        return self

    def nu(self, x, ep, MR, seeds, ell=ELL):
        """for each set of numbers of order one and each Higgs with a top (mix: both that give one): top values, three light neutrinos in eV"""
        self.neutral()
        v, out = MR / MS, []
        NN, D = value(self.NN, x, v, ep, ell), {h: value(t, x, v, ep, ell) for h, t in self.D.items()}
        M3 = {q: value(self.T[q], x, v, ep, ell) for q in "QuL"}
        for seed in range(seeds):
            R = np.random.default_rng(seed)
            rnd = lambda M_: M_ * R.uniform(.5, 1.5, M_.shape) * R.choice([-1, 1], M_.shape)
            U = {}
            for q in "QuL":
                n, c = M3[q].shape
                ker = pari.matrix(c, n, [pari(repr(float(z))) for z in rnd(M3[q]).T.ravel()]).matker()     # combinations left without mass
                k_ = np.array([[float(ker[a, b]) for b in range(n - c)] for a in range(n)])
                U[q] = np.linalg.qr(k_)[0].T
            k = rnd(NN)
            k = np.triu(k) + np.triu(k, 1).T
            k = pari.matrix(len(N0), len(N0), [pari(repr(float(z))) for z in k.ravel()])
            Y, DD = {}, {}
            for h in D:
                y = np.zeros((len(KINDS["Q"][0]), len(KINDS["u"][0])))
                for i, j, z in TERMS:
                    if z == h:
                        y[list(KINDS["Q"][0]).index(i), list(KINDS["u"][0]).index(j)] = R.uniform(.5, 1.5)
                Y[h], DD[h] = U["Q"] @ y @ U["u"].T, U["L"] @ rnd(D[h])
            good = [h for h in D if np.linalg.norm(Y[h], 2) > .3]
            if len(good) > 1:
                Y["mix"], DD["mix"] = sum(Y[h] for h in good) / len(good)**.5, sum(DD[h] for h in good) / len(good)**.5
                good.append("mix")
            if not good:
                continue
            rhs = np.hstack([DD[h].T for h in good])
            z = k.matsolve(pari.matrix(*rhs.shape, [pari(repr(float(y))) for y in rhs.ravel()]))
            for i, h in enumerate(good):
                w = pari.matrix(3, len(N0), [pari(repr(float(y))) for y in DD[h].ravel()]) * pari.matrix(len(N0), 3, [z[a, 3 * i + b] for a in range(len(N0)) for b in range(3)])
                w = (w + w.mattranspose()) / 2
                e = sorted((abs(float(y)) * 174**2 / MS * 1e9 for y in pari.qfjacobi(w)[0]), reverse=True)
                out.append((str(h), np.linalg.svd(Y[h])[1][:2].round(2).tolist(), e))
        return out


def survey(files, xs="0.3,0.6", eps="0.003,0.03,0.3", seeds="3"):
    """one short line for each point, X and S: miss, M_R, how the neutral fermions pair (breakers, loops), median of the two heaviest neutrinos for the best Higgs"""
    from scipy.optimize import linear_sum_assignment
    for name in files.split(","):
        P, first = Point(name), True
        print("point", name, "large", len(P.R.on), "antieights S x^", P.n8.round(1).tolist(), flush=True)
        for x in map(float, xs.split(",")):
            for ep in map(float, eps.split(",")):
                f = P.forces(x, ep)
                line = f"   x {x} S {ep} " + (f"miss {f[0]:.2f} MR {f[1]:.1e}" if len(f) > 1 else "a pair under 1 TeV")
                if f[0] < 1:
                    if first:
                        P.neutral()
                        c = np.array([[min((z[1] + .1 * z[3] + .01 * z[2] + 1e-4 * z[0] for z in y), default=100.) for y in r] for r in P.NN])
                        i, j = linear_sum_assignment(c)
                        print("   neutral fermions by (breakers, loops, S^4):", {k: int(n) for k, n in zip(*np.unique(np.round(c[i, j], 2), return_counts=True), strict=True)})
                        first = False
                    by = defaultdict(list)
                    for h, _t, e in P.nu(x, ep, f[1], int(seeds)):
                        by[h].append(e)
                    line += " | eV " + "; ".join(f"{h}: " + " ".join(f"{z:.0e}" for z in np.median(e, 0)[:2]) for h, e in by.items())
                print(line, flush=True)


def protected(lists, most="2", clock="55"):
    """for every point of the lists with bound under MOST: with the exact charges, any order and loops, how many neutral fermions stay without mass (a) with the large scalars, (b) with S^4 too, (c) with one breaker; and whether each nu^c of the light families finds at one breaker a partner that has no mass without S or breakers"""
    from collections import Counter
    from time import time
    t0, joint = time(), lambda q, r: np.c_[np.round(72 * np.atleast_2d(q)), np.atleast_2d(r)].astype(np.int64)
    F, ch, c = joint(p.f[N0], p.fr[N0]), np.abs(p.f[N0] @ g.all.T).max(1) > 1e-6, B.changes()
    pic, tot, memo = joint(np.zeros((len(c), 33)), c), Counter(), {}
    out, reps = defaultdict(list), {}
    for name in lists.split(","):
        pts = pickle.load(open(name, "rb"))[1]
        bound = pickle.load(open(name.replace("every", "bound"), "rb"))
        by = defaultdict(list)
        for z in pts:
            if bound[z[2]][0] < float(most):
                by[z[2]].append(z)
        print(name, "points", len(pts), "kinds", len(by), "points in them", sum(map(len, by.values())), flush=True)
        todo = [z for k in sorted(by, key=lambda k: bound[k][0]) for z in by[k]]
        for z in todo:
            if time() - t0 > float(clock):
                tot["clock"] += 1; continue
            on, br = np.array(z[0]), np.array(z[1])
            b = Z.BE.basis(np.vstack([joint(p.b[on], p.br[on]), pic]))
            key = b.tobytes(), tuple(br)
            if key not in memo:
                inv, bf = np.linalg.pinv(b.astype(float)), b.astype(float)
                inside = lambda y: np.abs(np.round(y @ inv) @ bf - y).max(-1) < 1e-3
                X = F[:, None] + F[None]
                m0 = inside(X.astype(float))
                S4 = joint(p.b[Js].sum(0), p.br[Js].sum(0))[0]
                mS = m0 | inside((X + S4).astype(float)) | inside((X - S4).astype(float))
                m1 = np.zeros_like(m0)
                for i in br:
                    for sg in (1, -1):
                        m1 |= _full(inside, X, ch, sg * joint(p.b[i], p.br[i])[0])
                import networkx as nx
                size = lambda m: 2 * len(nx.max_weight_matching(nx.Graph([(i, j) for i, j in zip(*np.nonzero(np.triu(m, 1)), strict=True)]), maxcardinality=True))
                memo[key] = tuple(len(N0) - size(m) for m in (m0, mS, m0 | m1))
            out[z[2], memo[key]].append(len(on))
            reps.setdefault((z[2], memo[key], len(on)), z)
    for (k, r), n in sorted(out.items(), key=lambda y: (bound.get(y[0][0], (9,))[0], y[0][1])):
        print("  kind", k, "bound", round(bound[k][0], 2), "| neutrals without mass: large", r[0], "with S^4", r[1], "with one breaker", r[2], "| points", len(n), "large scalars", min(n), "to", max(n))
    pickle.dump(reps, open("local/nolock/nu20_reps.pkl", "wb"))
    print("different lattices", len(memo), dict(tot), round(time() - t0), "s")


def quick(first, last, xs="0.3,0.6", eps="0.003,0.01", worst="1", least="0"):
    """forces only, for one point of each (kind, neutral class, number of large scalars) of protected() where every neutral fermion but the odd one has a mass with one breaker"""
    reps = pickle.load(open("local/nolock/nu20_reps.pkl", "rb"))
    todo = [(k, z) for k, z in reps.items() if int(least) <= k[1][2] <= int(worst)]
    print("points to do", len(todo), "of", len(reps), flush=True)
    for (kind, r, n), z in todo[int(first):int(last)]:
        name = f"local/nolock/nu20_r{'_'.join(map(str, kind))}_{r[0]}_{r[1]}_{n}.pkl"
        pickle.dump(z, open(name, "wb"))
        P, line = Point(name), ""
        for x in map(float, xs.split(",")):
            for ep in map(float, eps.split(",")):
                f = P.forces(x, ep)
                line += f" | x {x} S {ep}: " + (f"{f[0]:.2f} {f[1]:.0e}" if len(f) > 1 else "light pair")
        print(kind, r, n, line, flush=True)


def _full(inside, X, ch, y):
    """pairs with one nu^c: only they feel one breaker"""
    m = np.zeros(X.shape[:2], bool)
    m[ch] = inside((X[ch] + y).astype(float))
    return m | m.T


def check(name):
    z = pickle.load(open(name, "rb"))
    on, br = np.array(z[0]), np.array(z[1])
    print("point", name, "large", len(on), "breakers", len(br))
    R = {tuple(np.round(72 * x).astype(int)) for x in s.roots}
    w, ex = np.round(72 * p.b).astype(int), np.r_[on, br, Js]
    print("pairs with an off-diagonal D", sum((p.br[a] == p.br[b]).all() and tuple(w[a] - w[b]) in R for a, b in itertools.combinations(ex, 2)))
    P = Point(name)
    print("antieights with one S: powers of x (one hand)", P.o8.tolist(), "->", P.n8.round(1).tolist())


def run(name, xs, eps, seeds="5"):
    P = Point(name)
    print("point", name, "large", len(P.R.on), "| antieights: S x^", P.n8.round(1).tolist(), "| push of the scalars", P.SC.round(2).tolist(), flush=True)
    for x in map(float, xs.split(",")):
        f = P.forces(x, 1e-9, True)
        print("x", x, "without S:", *([f"miss {f[0]:.2f} MR {f[1]:.1e} {f[2]} {f[3]}"] if len(f) > 1 else ["a pair under 1 TeV"]), flush=True)
        for ep in map(float, eps.split(",")):
            f = P.forces(x, ep)
            if len(f) == 1:
                print("  S", ep, "a pair under 1 TeV"); continue
            line = f"  S {ep} miss {f[0]:.2f} MR {f[1]:.1e} {f[2]} eights {MS * ep * x**P.n8.max():.0e} masses {f[3]}"
            if f[0] < 1 and int(seeds):
                by = defaultdict(list)
                for h, t, e in P.nu(x, ep, f[1], int(seeds)):
                    by[h].append((t, e))
                for h, y in by.items():
                    e = np.array([b for _a, b in y])
                    line += f"\n      Higgs {h}: sets {len(y)} top {np.median([a[0][0] for a in y]):.2f} second quark {max(a[0][1] for a in y)} neutrinos eV, median " + " ".join(f"{c:.1e}" for c in np.median(e, 0)) + " | least " + " ".join(f"{c:.0e}" for c in e.min(0)) + " | largest " + " ".join(f"{c:.0e}" for c in e.max(0))
            print(line, flush=True)


if __name__ == "__main__":
    dict(check=check, run=run, survey=survey, protected=protected, quick=quick)[sys.argv[1]](*sys.argv[2:])
