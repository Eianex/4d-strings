# ruff: noqa: E501, E702, E731, E741, B023
"""build-nine: points of the twin 9:0 of D20 chosen by charges (D20=9 in the environment; D20=10 for the check in 10:0)

needs build_nu20.py and what it needs
rule FILES   : the neutrino rule by charges at single points
filter MOST  : the conditions in order on the whole list every_*; survivors to local/nolock/nine_K.pkl
"""
import itertools
import pickle
import sys
from collections import Counter
from time import time

import build_end8 as Z
import build_nolock as B
import build_nu20 as U
import numpy as np
from build_end8 import Js, g, p, s

J = lambda q, r: np.c_[np.round(72 * np.atleast_2d(q)), np.atleast_2d(r)].astype(np.int64)
C = B.changes()
PIC, FJ, BJ = J(np.zeros((len(C), 33)), C), J(p.f, p.fr), J(p.b, p.br)
S4 = J(p.b[Js].sum(0), p.br[Js].sum(0))[0]
N0, SETS = U.N0, U.KINDS
PS = np.abs(p.f @ g.all.T).max(1) > 1e-6                                     # feels a group
ROOT = {tuple(x) for x in np.round(72 * s.roots).astype(int)}


def nuc(i):
    """the right-handed neutrinos in the multiplet of SU(4) x SU(2)_R of fermion i: same right labels, one or two roots away"""
    d = FJ[N0] - FJ[i]
    return [int(n) for n, x in zip(N0, d, strict=True) if not x[33:].any() and tuple(x[:33]) in ROOT]


NUC = {int(j): nuc(j) for _, j, _ in U.TERMS}


PG = np.eye(42); PG[:33, :33] -= np.linalg.pinv(g.all) @ g.all               # takes the weights of every group away
W = np.random.default_rng(5).integers(1, 2**61, 84, dtype=np.int64)


class Charges:
    """what is left of every charge when the scalars ON are large (and EXTRA combinations allowed): two things have the same key when scalars and picture changes take one into the other"""
    def __init__(self, on, extra=()):
        b = Z.BE.basis(np.vstack([BJ[on], PIC, *[e[None] for e in extra]])).astype(float)
        self.b, self.inv = b, np.linalg.pinv(b)

    def key(self, X):
        y = np.atleast_2d(X).astype(float)
        c = y @ self.inv
        rest = np.round((y - c @ self.b) * 2520).astype(np.int64)
        c = np.round(c * 2520).astype(np.int64) % 2520
        return np.hstack([c, rest]) @ W[:c.shape[1] + 42]

    def order(self, X):
        """order of the charge with the weights of the groups taken away; 0 = a continuous one is left"""
        y = np.asarray(X) @ PG
        return next((n for n in range(1, 25) if self.key(n * y)[0] == 0), 0)


class Count:
    """fermions of the free neutral set by key: how many are left over"""
    def __init__(self, c, free):
        self.c, self.N, self.M = c, Counter(c.key(FJ[free]).tolist()), Counter(c.key(-FJ[free]).tolist())

    def left(self, X):
        k = int(self.c.key(X)[0])
        return (self.N[k], self.N[k] - self.M[k]) if self.c.key(2 * np.asarray(X))[0] else (self.N[k], 0)


FREE = np.array([n for n in N0 if not PS[n]])


def judge(z, c=None, S=True):
    """charges at one point: the top, its nu^c, the breakers that join it with a neutral n, how many n are left over (without S, with S^4), how n gets its mass"""
    on, br = np.array(z[0]), np.array(z[1])
    c, out = c or Charges(on), {}
    k, mk = c.key(FJ), c.key(-FJ)
    cnt = {q: (Counter(k[I].tolist()), Counter(mk[K_].tolist())) for q, (I, K_) in SETS.items()}
    net = lambda q, x: cnt[q][0][int(x)] - cnt[q][1][int(x)]
    tops = [(int(i), int(j), int(h)) for i, j, h in U.TERMS if net("Q", k[i]) > 0 and net("u", k[j]) > 0]
    out.update(tops=len(tops), H=sorted({h for *_, h in tops}))
    if not tops:
        return out
    two = [e * BJ[a] + f * BJ[d] for a, d in itertools.combinations_with_replacement(br, 2) for e in (1, -1) for f in (1, -1)]
    C0 = Count(c, FREE)
    CS = Count(Charges(on, [S4]), FREE) if S else C0
    good = []
    for nc in sorted({n for _, j, _ in tops for n in NUC[j]}):
        for b in br:
            for sg in (1, -1):
                x = -FJ[nc] - sg * BJ[b]
                n0, l0 = C0.left(x)
                if n0:
                    good.append((CS.left(x)[1], l0, n0, sg, bool((c.key(2 * x + np.array(two)) == 0).any()), int(b), nc))
    out["n"] = sorted(set(good), reverse=True)
    return out


def extra(z):
    """orders of the charges, for the report"""
    on, br = np.array(z[0]), np.array(z[1])
    c = Charges(on); k, mk = c.key(FJ), c.key(-FJ)
    r = judge(z)
    lab = {}
    for q, (I, K_) in SETS.items():
        a, b = Counter(k[I].tolist()), Counter(mk[K_].tolist())
        lab[q] = [(c.order(FJ[next(i for i in I if k[i] == x)]), a[x] - b[x]) for x in a if a[x] > b[x]]
    return r, lab, [c.order(BJ[b]) for b in br], [c.order(BJ[h]) for h in r["H"]], [c.order(FJ[y[-1]]) for y in r.get("n", [])[:1]], np.linalg.matrix_rank(BJ[on])


def nine(c, cnt, h):                                                       # weights of the groups taken away: the components of the doublets need not match
    """how many quark and lepton masses the large scalars allow without breakers, with the Higgs h and its conjugate: up, down, e (largest rank with generic numbers)"""
    def rank(A, K_, H):
        a = Counter({x: n - cnt[A][1][x] for x, n in cnt[A][0].items() if n > cnt[A][1][x]})
        k0 = dict(zip(c.key(FJ[SETS[A][0]] @ PG).tolist(), SETS[A][0], strict=True))
        b = Counter({x: n - cnt[K_][1][x] for x, n in cnt[K_][0].items() if n > cnt[K_][1][x]})
        return min(3, sum(min(n, b[int(c.key(-(FJ[k0[x]] + H) @ PG)[0])]) for x, n in a.items()))
    return rank("Q", "u", h), rank("Q", "d", -h), rank("L", "e", -h)


def joint(z):
    """for each Higgs with a first-order top: (neutrals left over for the nu^c of that top, nine masses allowed (up, down, e), order of the charge of the Higgs)"""
    on, br = np.array(z[0]), np.array(z[1])
    c = Charges(on)
    k, mk, kp, mp = c.key(FJ), c.key(-FJ), c.key(FJ @ PG), c.key(-FJ @ PG)
    full = {q: (Counter(k[I].tolist()), Counter(mk[K_].tolist())) for q, (I, K_) in SETS.items()}
    cnt = {q: (Counter(kp[I].tolist()), Counter(mp[K_].tolist())) for q, (I, K_) in SETS.items()}
    C0, out = Count(c, FREE), {}
    for i, j, h in U.TERMS:
        if full["Q"][0][int(k[i])] > full["Q"][1][int(k[i])] and full["u"][0][int(k[j])] > full["u"][1][int(k[j])]:
            a = max((C0.left(-FJ[n] - BJ[b])[1] for n in NUC[int(j)] for b in br if C0.left(-FJ[n] - BJ[b])[0]), default=0)
            out[int(h)] = max(out.get(int(h), (-99,)), (a, nine(c, cnt, BJ[h]), c.order(BJ[h])))
    return out


def conditions(z):
    """(a top, its nu^c has a neutral partner left over, the most masses allowed (up, down, e) with one Higgs of the top)"""
    c = Charges(np.array(z[0])); r = judge(z, c, False)
    if not r["tops"]:
        return False, 0, (0, 0, 0), ()
    cnt = {q: (Counter(c.key(FJ[I] @ PG).tolist()), Counter(c.key(-FJ[K_] @ PG).tolist())) for q, (I, K_) in SETS.items()}
    plus = [y[1] for y in r["n"] if y[3] == 1 and y[4]]
    return True, max(plus, default=0), max((nine(c, cnt, BJ[h]) for h in r["H"]), key=sum), tuple(sorted({c.order(BJ[h]) for h in r["H"]}))


def sift(first, last, clock="100"):
    """conditions of the different lattices of the list (number FIRST to LAST)"""
    t0, pts = time(), pickle.load(open(f"local/loop20/every_{Z.K0}_0_0_3_0.pkl", "rb"))[1]
    pts = sorted(pts, key=lambda z: -len(z[0]))
    name = f"local/nolock/nine_{Z.K0}_{first}.pkl"
    small = {}
    for n, z in enumerate(pts[int(first):int(last)]):
        if time() - t0 > float(clock):
            print("stopped at", int(first) + n); break
        key = tuple(sorted(z[0])), tuple(z[1])
        small[key] = (conditions(z), z[2])
    pickle.dump(small, open(name, "wb"))
    print("points", len(small), round(time() - t0), "s", Counter((v[0], v[1] > 0, v[2], v[3]) for v, _ in small.values()).most_common(40))


def rule(files):
    for f in files.split(","):
        r, lab, b, h, nc, rk = extra(pickle.load(open(f, "rb")))
        print(f.split("/")[-1], "rank", rk, "tops", r["tops"], "| (order, how many light)", lab, "| breakers", b, "Higgs", h, "nu^c top", nc)
        for y in r.get("n", [])[:3]:
            print("    (left over with S^4, left over, there are, field +1 or conjugate -1, n n with two breakers, breaker, nu^c)", y)


if __name__ == "__main__":
    dict(rule=rule, sift=sift)[sys.argv[1]](*sys.argv[2:])
