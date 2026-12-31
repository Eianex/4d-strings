# ruff: noqa: E501, E731, E741, N803, N806
r"""build-noexo: one string on E8 + E8 + E6 with a turn V of order six and a step W of order two (report build-noexo.md)

W acts on the left only.  Sector (a, b): p in I* + aV + bW.  Phases, with z = 0 or 1 the relative sign (rules of build_line3.py):
    t_V = p.V + right phase - a V^2/2 + b z/2,   t_W = p.W - W.W b/2 - a V.W - a z/2,   both whole

string LIST ROW     : sheet of one string; ROW = "i j k z" as printed by build_noexo_lines
survey LIST [SECS]  : all strings of LIST with 64 loose left vectors: families, group, loose fields without hidden charge, exact rule at every mass
"""
import collections
import functools
import itertools
import sys
import time

import build_noexo as N
import numpy as np
from build_noexo_pairs import short
from nosusy_e6_engine import combine, vec
from nosusy_z3_class import algebra
from sixth_susy_engine import FLOW, RIGHT, TOL, norm2

E, C, n = N.E, collections.Counter, 2
L = E.Left("E8E8E6")
R = combine(L, (0, 0, 0), (0, 0, 0), 0, 2.)[0]
R = R[np.abs((R * R).sum(1) - 2) < 1e-6]
whole = lambda x: np.abs(x - np.round(x)) < 1e-5
where = lambda r: 1 + int(np.abs(r[:, :12]).max() < 1e-6) + int(np.abs(r[:, :24]).max() < 1e-6)


class String:
    def __init__(self, V, W, z):
        self.V, self.W, self.z, self.v = V, W, z, vec(L, V)
        self.V2, self.vw = norm2(L, V), self.v @ W
        self.F = []
        for a in range(6):
            for b in range(2):
                self.F += self.sector(a, b)
        self.a, self.b = (np.array([f[i] for f in self.F]) for i in (0, 1))
        self.p, self.k, self.h = (np.array([f[i] for f in self.F]) for i in (2, 3, 4))
        g = whole(R @ self.v) & whole(R @ W)
        self.G = [(x, r, where(r)) for x, r in algebra(R[g])]
        self.X = R[whole(R @ self.v) & ~whole(R @ W)]

    @functools.lru_cache(None)                                          # noqa: B019
    def left(self, a, b):
        out = {0: [], 1: [], 2: []}
        for w, j in L.star:
            A, B, D = [short(t, g, (a * self.v + b * self.W)[L.off[i]:L.off[i + 1]]) for i, (t, g) in enumerate(zip(L.types, w, strict=True))]
            for d in D:
                I, J = np.nonzero(np.abs((A * A).sum(1)[:, None] + (B * B).sum(1)[None] + d @ d - 2) < 1e-6)
                out[j] += [np.r_[A[x], B[y], d] for x, y in zip(I, J, strict=True)]
        return {j: np.array(x).reshape(-1, L.off[-1]) for j, x in out.items()}

    def sector(self, a, b):
        p, out = self.left(a, b), []
        for c, k, r, bos, e, ph in RIGHT[a]:
            h = r + FLOW
            if bos or r[0] < 0 or abs(e) > TOL or (a == 0 and h[1:].sum() > 2.9):
                continue
            q = p[c]
            ok = whole(q @ self.v + ph - a * self.V2 / 2 + b * self.z / 2) & whole(q @ self.W - self.W @ self.W * b / 2 - a * self.vw - a * self.z / 2)
            out += [(a, b, x, k, h[1:]) for x in q[ok]]
        return out

    def reps(self, sel, full=False):
        p, c = self.p[sel], C()
        hi = np.all([(p @ r.T > -1e-6).all(1) for _, r, _ in self.G], axis=0)
        for x in p[hi]:
            c[" ".join(f"{m}@{w}{dim(r, x)}" for m, r, w in self.G if (r @ x > 1e-6).any()) or "1"] += 1
        return dict(c)

    def readings(self):
        """colour in one factor, weak force in another, joined by a lost root x: net Q, u, e"""
        out = {}
        for (n1, r1, w1), (n2, r2, w2) in itertools.permutations(self.G, 2):
            pr = next(((a, b) for a in r1[:1] for b in r1 if abs(a @ b + 1) < 1e-6), None)
            if pr is None or w1 != w2:
                continue
            (a, b), c = pr, r2[0]
            for x in self.X[(np.abs(self.X @ a) < 1e-6) & (np.abs(self.X @ b + 1) < 1e-6) & (np.abs(self.X @ c + 1) < 1e-6)]:
                D = np.round(2 * np.c_[self.p @ a, self.p @ b, self.p @ x, self.p @ c]).astype(int)
                m = lambda *l, D=D: int((D == 2 * np.array(l)).all(1).sum())
                net = m(1, 0, -1, 1) - m(0, 1, -1, 1), m(0, 1, 0, 0) - m(1, 0, -1, 0), m(0, 0, -1, 0) - m(0, 0, 1, 0)
                out.setdefault((n1, n2, tuple(np.round(c, 3)), net), (a, b, x, c))
        return out

    def exact(self, x):
        """roots y of the hidden block, in the span of its simple forces, with x + y in the lattice kept by V and W: then p.x + p.y is whole for every state of the string"""
        for nm, r, w in self.G:
            if w == 2:
                P = np.linalg.pinv(r) @ r
                y = self.X[(np.abs(self.X[:, 12:24]).max(1) > 1e-6) & (np.abs(self.X - self.X @ P).max(1) < 1e-6)]
                for q in y:
                    s = x + q
                    if whole(s @ self.v) and whole(s @ self.W):
                        return nm, np.round(r @ q).astype(int).tolist()
        return None


def dim(r, x):
    """dimension of the representation with highest weight x (Weyl)"""
    pos = [np.array(c) for c in positive(tuple(map(tuple, np.round(r @ r.T).astype(int))))]
    l = np.round(r @ x).astype(int)
    return round(np.prod([(c @ (l + 1)) / c.sum() for c in pos]))


@functools.lru_cache(None)
def positive(A):
    A = np.array(A)
    m = len(A)
    s = {tuple(int(i == j) for j in range(m)) for i in range(m)}
    new = set(s)
    while new:
        new = {tuple(int(c) for c in np.array(x) + np.eye(m, dtype=int)[i]) for x in new for i in range(m) if A[i] @ np.array(x) < 0} - s
        s |= new
    return sorted(s)


def rows(path):
    raw = np.load(path.rsplit("/", 1)[0] + "/lines2.npy")
    P = [raw[raw[:, 0] == t][:, 1:] for t in (0, 1)]
    for l in open(path):
        m, i, j, k, z = map(int, l.split())
        yield m, (i, j, k, z), (int(P[0][i][0]), int(P[0][j][0]), int(P[1][k][0])), np.r_[P[0][i][1:], P[0][j][1:], P[1][k][1:10]]


def anomaly(s):
    """largest violation: cubic of each SU(N > 2), and the U(1) mixed with every simple force measured against one single axion"""
    S = np.vstack([r for _, r, _ in s.G])
    Q = np.linalg.svd(np.eye(S.shape[1]) - np.linalg.pinv(S) @ S)
    Q = Q[2][Q[1] > .5]
    Q = Q[np.abs(s.p @ Q.T).max(0) > 1e-6]
    c = 0
    for _, r, _ in s.G:
        for u in range(len(r)):
            c = max(c, abs(((s.p @ r[u])**3).sum()), max(abs((s.p @ r[u] * (s.p @ q)**2).sum()) for q in Q))
    mix = np.array([[(s.p @ q * (s.p @ r[0])**2).sum() for q in Q] for _, r, _ in s.G])
    grav = (s.p @ Q.T).sum(0)
    return c, np.abs(mix - mix[0]).max(), np.abs(grav - 6 * mix[0]).max(), np.linalg.norm(mix[0])


def cubic(s, A, B, H):
    """pairs of fields A B with a partner in H at first order: list (i, j, l)"""
    key = lambda p, k, h: tuple(np.round(np.r_[p, k, h] * 72).astype(int).tolist())
    at = collections.defaultdict(list)
    for l in H:
        at[key(s.p[l], s.k[l], s.h[l])].append(l)
    return [(i, j, l) for i in A for j in B for l in at.get(key(-s.p[i] - s.p[j], -s.k[i] - s.k[j], 1 - s.h[i] - s.h[j]), ())]


def sheet(path, *row):
    row = tuple(map(int, row))
    s = String(*next((V, W, r[3]) for _, r, V, W in rows(path) if r == row))
    print("V", s.V, "phase", row[3], "forces", "+".join(f"{x}@{w}" for x, _, w in s.G), "| chiral fields", len(s.p), "loose", int((s.b == 1).sum()))
    print("anomaly: cubic {:.1e}, mixed {:.1e}, gravity {:.1e}; size of the anomalous charge {:.3f}".format(*anomaly(s)))
    for b in range(2):
        for a in range(6):
            if ((s.a == a) & (s.b == b)).any():
                print("  sector", (a, b), s.reps((s.a == a) & (s.b == b)))
    for nm, r, w in s.G:
        T = ((s.p @ r[0])**2).sum() / 4
        rank = {"A": 1, "D": -2, "E": 0}[nm[0]] + int(nm[1:]) if nm[0] == "A" else 2 * int(nm[1:]) - 2
        print(f"   {nm}@{w}: C {rank}, index of the matter {T:.1f}, b = 3C - index = {3 * rank - T:.1f}, of which loose {((s.p[s.b == 1] @ r[0])**2).sum() / 4:.1f}")
    for (n1, n2, _, net), (a, b, x, c) in s.readings().items():
        if len(set(net)) > 1 or abs(net[0]) != 3:
            continue
        g = np.sign(net[0])
        D = np.round(2 * g * np.c_[s.p @ a, s.p @ b, s.p @ x, s.p @ c]).astype(int) / 2
        if g < 0:
            D[:, [0, 1]] = D[:, [0, 1]]
        sel = lambda *l, D=D: np.flatnonzero((D == np.array(l)).all(1))
        # one component of each: Q (colour 1, weak up), u (its opposite colour), Hu (weak down); labels of SU(5) weights in the basis (a, b, x, c)
        Q, u, H = sel(1, 0, -1, 1), sel(-1, 0, 0, 0), sel(0, 0, 1, -1)
        M = cubic(s, Q, u, H)
        m = np.zeros((len(Q), len(u)))
        rng = np.random.default_rng(1)
        for i, j, l in M:
            m[list(Q).index(i), list(u).index(j)] += rng.normal() * (1 + l % 7)
        loose = C(np.round(D[s.b == 1] @ [0, 0, 0, 1], 3).tolist())
        print("reading: colour", n1, "weak", n2, "net", net, "| Q", len(Q), "u", len(u), "H_u", len(H), "| first-order terms Q u H", len(M), "different H", len({l for *_, l in M}), "largest rank", np.linalg.matrix_rank(m) if M else 0, "| 2 T3 of the loose fields", dict(loose), "| exact rule", s.exact(x))


def survey(path, secs="50"):
    t0, out, tot = time.time(), C(), 0
    for m, r, V, W in rows(path):
        if m != 64:
            continue
        if time.time() - t0 > float(secs):
            print("time")
            break
        tot += 1
        s = String(V, W, r[3])
        good = [v for k, v in s.readings().items() if len(set(k[3])) == 1 and abs(k[3][0]) == 3]
        hid = [q for _, q, w in s.G if w > 1]
        q = s.p[s.b == 1]
        free = int(sum(not any((np.abs(h @ y) > 1e-6).any() for h in hid) for y in q))
        out[bool(good), "+".join(sorted(f"{x}@{w}" for x, _, w in s.G if w < 3)), "loose fields", len(q), "without hidden charge", free, "exact rule", str(s.exact(good[0][2])) if good else "-"] += 1
    print("strings", tot)
    for k, v in sorted(out.items(), key=str):
        print(v, *k)


def meet(b8):
    """one loop, by hand: superpartners at the weak scale, 1/alpha = 24.3 at 2e16; above MR: SU(4) x SU(2) x SU(2), three families, one Higgs (1,2,2), one pair (4,1,2) + (4b,1,2); above Lam the 32 loose fields;
    b = (-4, 1, 5 + 8); Lam = M exp(-2 pi (1/alpha) / b8).  Unknown MR, M; prints where the three forces and the hidden scale agree"""
    f = lambda y: 8.8 * y / 8 - (24.3 + .2 * y) / float(b8)              # logs over 2 pi: ln(2e16/MR) = y, ln(M/MR) = .8 y, ln(M/Lam) = 1.1 y
    lo, hi = 0., 10.
    while hi - lo > 1e-9:
        m = (lo + hi) / 2
        lo, hi = (m, hi) if f(m) < 0 else (lo, m)
    w = 2 * np.pi
    MR = 2e16 * np.exp(-w * lo)
    M = MR * np.exp(w * .8 * lo)
    print("b of SU(8)", b8, f"| MR {MR:.1e}  M {M:.1e}  Lam {M * np.exp(-w * 1.1 * lo):.1e} GeV  1/alpha {24.3 + .2 * lo:.1f}")


if __name__ == "__main__":
    dict(string=sheet, survey=survey, meet=meet)[sys.argv[1]](*sys.argv[2:])
