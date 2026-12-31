# ruff: noqa: E501, E701, E702, E741
r"""build-17: string M64 (string 17 of build_onetop.py, the lock with two copies of our forces): vacuum, proton, forces and top (report build-17.md)

Every selection rule here is exact: the turns are right-only and each plane is an SU(3) torus, so a term exists when the left charges close and the right momentum closes plane by plane with n - 3 picture changes.  Sizes of the terms are not computed.

rule    : the 450 states, control of the exact rule on the three- and four-field terms
parity  : matter parities that make three of each family odd, and the first-order terms that destroy the proton
terms   : every superpotential term of the parity-even neutral fields, up to six fields
search SECONDS SEED OUT.pkl : one structured search (mixed-integer program): D = 0, no F term, as many pairs heavy as possible with up to four values
orders  : the stored point: least order of the mass of every pair, first F term, eaten pairs
forces  : the stored point: masses with sizes from D = 0, and the miss of the three forces
light   : which light pairs could close the gap (bound with any masses)
proton  : least order of the dimension-five proton terms at the stored point
least   : smallest values that D = 0 allows
stairs  : up and down masses with the heavy pairs taken out
resize  : the small values (SIZE=size_small) from the stored ones
hidden  : can a hidden force be kept whole and become strong?
sizes   : rough size of the second up mass and of the mass of the Higgs of the top
yukawa  : least orders of up, down and lepton masses at the stored point
top     : mass of the top with first-order coupling sqrt(2) x ours, with and without superpartners
SIZE=size_small in the environment takes the second set of values of the same fields.
Run from anywhere: OLD=<folder with the old scripts, only for forces, light, proton and top> PYTHONPATH=<repo>/src:. python build_17.py <command>
"""

import collections
import itertools
import json
import os
import pickle
import sys
import time
from pathlib import Path

import build_onetop as T
import numpy as np
from build_planefam import CT, SM, W27, locks, orth, pairs, sep
from scipy.optimize import Bounds, LinearConstraint, brentq, linprog, milp
from scipy.sparse import lil_matrix

HERE = Path(__file__).resolve().parents[1] / "data"
STORE = HERE / "build_17_point.json"
sys.path.insert(1, os.environ.get("OLD", str(Path(__file__).parent)))


C = collections.Counter


def load17():
    d = json.load(open(HERE / "build_onetop_17.json"))
    LL = [v for v in locks() if sep(v)]
    P8, P6 = pairs(False), pairs(True)
    S2 = {True: T.second(True, 2)[0], False: None}
    return T.Two([bool(d["label"][0])] + d["label"][1:], LL, P8, P6, S2), d


def e6class(
    s,
    a,
):
    """class of the E6 block of the field: raw third block minus shift"""
    m, n = s.s.sec[a]
    # raw = weights along cartan() frame in 1/54; rebuild the 8-vector of block 3
    np.zeros(8)
    r = s.s.X[a][16:]
    # orthonormal frame -> vector
    Fr = ORTH
    v = r @ Fr
    sh = (m * s.V1[2] + n * np.array(s.s.V2[2])) / 18
    u = v - sh
    # class through inner product with the 27
    q = np.round(3 * (u @ W27.T / 54)).astype(int) % 3
    assert len(set(q.tolist())) == 1, (a, q)
    return int(q[0])


# orthonormal frame vectors of block 3 used by orth(CT[2])
M = np.array(CT[2])[16:]  # rows 6 x 8 (non orthonormal basis B6), weights = p@M.T


def frame():
    I = np.eye(8)
    W = np.zeros((8, 22))
    W[:, 16:] = I @ M.T
    return orth(W)[:, 16:].T  # 6 x 8: X = p @ frame.T


ORTH = frame()


def build(s):
    f = s.s
    out = []
    v2 = [orth([sum(CT[b] @ V[b] / 18 for b in range(3))])[0] for V in (s.V1, f.V2)]
    for a in range(len(f.m)):
        m, n = map(int, f.sec[a])
        tw = [(m + n * i) % 3 for i in range(3)]
        if f.nm[a] == "U":
            pl = int(f.ph[a, 1])
            out.append((a, "U", pl, None, 0))
            continue
        k = e6class(s, a)
        q2 = float(f.X[a] @ v2[1])
        out.append((a, f.nm[a], tuple(tw), k, q2))
    return out


R9 = np.array([2, -1, -1])  # 9 (rho/3).m_f


class M64:
    """copies: list of (field a, per plane state). state: 'u' -> (H=3,0,0,0)/..; per plane contribution (n - n')_f and n' and u"""

    def __init__(self, s, orient=1, r0=6):
        self.s = s
        f = s.s
        self.copy = []  # (a, tag)
        self.D = []
        self.N = []  # D: 3 planes x 3 f of n_f-n'_f ; N: per plane n'+u
        for a, kind, x, k, q2 in build(s):
            D = np.zeros((3, 3), int)
            N = np.zeros(3, int)
            if kind == "U":
                i = (x * int(f.ph[a, 0])) % 3
                N[i] = 1
                self.copy.append((a, i))
                self.D.append(D)
                self.N.append(N)
                continue
            tw = [-t % 3 for t in x]
            if kind == "t":
                assert tw == [1, 1, 1]
                c = [(-(orient * k * i)) % 3 for i in range(3)]
                for y in range(3):
                    fs = [(c_ + y) % 3 for c_ in c]
                    ph = round(9 * q2) + sum(i * R9[fi] for i, fi in enumerate(fs))
                    if k == 0:
                        assert ph % 9 == r0
                    if ph % 9 == r0:
                        D = np.zeros((3, 3), int)
                        for i, fi in enumerate(fs):
                            D[i, fi] = 1
                        self.copy.append((a, tuple(fs)))
                        self.D.append(D)
                        self.N.append(N.copy())
            else:
                j = tw.index(0)
                for i in range(3):
                    if i == j:
                        continue
                    c = orient * k * (i - j) % 3
                    if tw[i] == 1:
                        D[i, -c % 3] = 1
                    else:
                        D[i, c] = -1
                        N[i] = 1
                self.copy.append((a, ("q", j, k)))
                self.D.append(D)
                self.N.append(N)
        self.D = np.array(self.D)
        self.N = np.array(self.N)
        self.fa = np.array([c[0] for c in self.copy])
        self.raw = f.raw[self.fa]
        assert C(self.fa.tolist()) == C({a: int(m) for a, m in enumerate(f.m)}), "copies"

    def right(self, mon):
        D = self.D[list(mon)].sum(0)
        c = 1 - self.N[list(mon)].sum(0)
        r = D - c[:, None]
        return bool((r % 3 == 0).all() and (r >= 0).all())


def lattice_basis(raw):
    """integer row-echelon basis"""
    A = [list(map(int, r)) for r in np.unique(raw, axis=0)]
    B_ = []
    col = 0
    n = len(A[0])
    while col < n:
        A = [r for r in A if any(r)]
        while True:
            nz = [r for r in A if r[col]]
            if len(nz) <= 1:
                break
            p = min(nz, key=lambda r: abs(r[col]))
            for r in A:
                if r is not p and r[col]:
                    q = r[col] // p[col]
                    for i in range(n):
                        r[i] -= q * p[i]
        if nz:
            B_.append(nz[0])
            A = [r for r in A if r is not nz[0]]
        col += 1
    return np.array(B_, dtype=float)


def coords(Bs, v):
    c = np.round(np.linalg.solve(Bs.T, np.array(v, float).T).T).astype(int)
    assert np.allclose(c @ Bs, v)
    return c


KK = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}


def f2null(A):
    A = [int("".join(map(str, r)), 2) for r in A % 2]
    n = 22
    piv = {}
    for r in A:
        for p, v in piv.items():
            if r >> p & 1:
                r ^= v
        if r:
            p = r.bit_length() - 1
            for q in piv:
                if piv[q] >> p & 1:
                    piv[q] ^= r
            piv[p] = r
    free = [i for i in range(n) if i not in piv]
    out = []
    for f in free:
        x = 1 << f
        for p, v in piv.items():
            if v >> f & 1:
                x |= 1 << p
        out.append(x)
    return out


def parities(s):
    f = s.s
    raw = f.raw
    Bs = lattice_basis(raw)
    assert len(Bs) == 22
    X = coords(Bs, raw)
    # roots of colour, weak of both copies in raw units
    rt = []
    for _blk, b in ((0, 0), (2, 2) if s.six else (1, 1)):
        for r in SM[:3]:
            rt.append((r @ np.array(CT[b]).T) * 54)
    # link components: raw differences
    Rr = coords(Bs, np.array(rt))
    ns = f2null(Rr)
    bits = np.array([int("".join(map(str, r)), 2) for r in X % 2], dtype=np.int64)
    return X, ns, bits


def par(b):  # parity of popcount
    b = b.copy()
    for k in (32, 16, 8, 4, 2, 1):
        b ^= b >> k
    return b & 1


class V:
    def __init__(self):
        self.s = s = load17()[0]
        self.f = s.s
        self.m = M64(s)
        m = self.m
        self.w = s.w[m.fa]
        self.w1 = s.w1[m.fa]
        self.X = self.f.X[m.fa]
        self.n = len(m.fa)
        rng = np.random.default_rng(1)
        self.hv = rng.integers(-(2**40), 2**40, 22)
        self.h = m.raw.astype(np.int64) @ self.hv
        self.byh = collections.defaultdict(list)
        for i, x in enumerate(self.h.tolist()):
            self.byh[x].append(i)
        self.link = (self.w == 0).all(1) & self.w1[:, :3].any(1)
        self.tr = self.f.m @ self.f.X
        self.neu = (self.w == 0).all(1)
        # whole joins
        N = np.nonzero(self.neu)[0]
        self.joins = []
        g = collections.defaultdict(list)
        for a in N:
            for lo, hi in ((0, 2), (2, 3)):
                if self.w1[a, lo:hi].any():
                    q = np.linalg.qr(np.vstack([T.GEN1[lo:hi], s.G2[lo:hi]]).T)[0]
                    g[m.copy[a][1], lo, tuple((np.round(self.X[a] - self.X[a] @ q @ q.T, 3) + 0.0).tolist())].append(int(a))
        self.joins = list(g.values())
        assert set(map(len, self.joins)) == {3, 2}, self.joins
        self.rk = {tuple(r) for r in np.round(self.f.roots, 4).tolist()}

    def monos(self, O, k, targets):
        """multisets of k fields of O whose product with one target closes exactly: (target, mono)"""
        O = np.array(O)
        out = []
        idx = np.array(list(itertools.combinations_with_replacement(range(len(O)), k)))
        if not len(idx):
            return out
        hs = self.h[O][idx].sum(1)
        T_ = np.array(targets)
        th = self.h[T_]
        order = np.argsort(th)
        ths = th[order]
        lo = np.searchsorted(ths, -hs, "left")
        hi = np.searchsorted(ths, -hs, "right")
        for r in np.nonzero(hi > lo)[0]:
            mon = O[idx[r]]
            for q in range(lo[r], hi[r]):
                t = int(T_[order[q]])
                if self.m.right([*mon.tolist(), t]):
                    out.append((t, tuple(mon.tolist())))
        return out


KD = {"Q": ((1, 0, 1, 1),), "u": ((0, 1, 0, -4),), "d": ((0, 1, 0, 2),), "L": ((0, 0, 1, -3),), "e": ((0, 0, 0, 6),)}


def setup():
    v = V()
    X, ns, bits = parities(v.s)
    q = json.loads(STORE.read_text())
    v.h2 = q["parity"]
    v.bits = bits
    v.p = par(bits & v.h2)[v.m.fa]
    v.lib = coords(lattice_basis(v.f.raw), v.m.raw)
    v.even = [int(a) for a in np.nonzero(v.neu & (v.p == 0))[0]]
    v.on = q["fields"]
    v.x = np.array(q[os.environ.get("SIZE", "size")])
    return v


def terms(v, O, pairs_, kmax, keep=None):
    """least number of values for each pair (a,b), and one term"""
    O = np.array(O)
    m = v.m
    out = {}
    ph = np.array([v.h[a] + v.h[b] for a, b in pairs_])
    order = np.argsort(ph)
    phs = ph[order]
    for k in range(0, kmax + 1):
        idx = np.array(list(itertools.combinations_with_replacement(range(len(O)), k)), dtype=int).reshape(-1, k) if k else np.zeros((1, 0), int)
        hs = v.h[O][idx].sum(1) if k else np.zeros(1, np.int64)
        lo = np.searchsorted(phs, -hs, "left")
        hi = np.searchsorted(phs, -hs, "right")
        for r in np.nonzero(hi > lo)[0]:
            mon = O[idx[r]].tolist() if k else []
            for q in range(lo[r], hi[r]):
                j = int(order[q])
                if j in out and keep is None:
                    continue
                a, b = pairs_[j]
                if m.right([a, b, *mon]):
                    out.setdefault(j, (k, tuple(mon)))
                    if keep is not None:
                        keep.append((j, k, tuple(mon)))
    return out


def sel(v, z, par):
    return [int(a) for a in np.nonzero((v.w == np.array(z)).all(1) & (v.p == par))[0]]


SECT = [("Q", 1), ("Q", 0), ("u", 1), ("u", 0), ("d", 1), ("d", 0), ("L", 1), ("L", 0), ("e", 1), ("e", 0)]


def table(v, O, kmax, say=True):
    res = {}
    for k, par in SECT:
        z = KK[k]
        A = sel(v, z, par)
        B_ = sel(v, tuple(-x for x in z), par)
        prs = [(a, b) for a in A for b in B_]
        if not prs:
            res[k, par] = (A, B_, None)
        t = terms(v, O, prs, kmax) if prs else {}
        M = np.full((len(A), len(B_)), 99)
        for j, (n, _mon) in t.items():
            M[j // len(B_), j % len(B_)] = n
        rng = np.random.default_rng(0)
        W = rng.uniform(0.5, 1.5, M.shape)
        rk = [int(np.linalg.matrix_rank(np.where(M <= n, W, 0))) if M.size else 0 for n in range(1, kmax + 1)]
        res[k, par] = (A, B_, M)
        if say:
            print(f"  {k} {'odd' if par else 'even'}: {len(A)} fields, {len(B_)} mirrors, heavy with up to 1..{kmax} values: {rk}")
    return res


def least(v, O, fixed, cap=40, tl=6):
    """fewest values from O that close a term with the fields `fixed`, any order; None = none at all"""
    m = v.m
    O = np.array(O)
    k = len(O)
    X = v.lib
    n = k + 9
    A = []
    b = []
    A.append(np.hstack([X[O].T, np.zeros((22, 9))]))
    b.append(-X[list(fixed)].sum(0))
    # D_if + sum = 1 - N_i - sum N + 3k_if
    for i in range(3):
        for f in range(3):
            r = np.zeros(n)
            r[:k] = m.D[O][:, i, f] + m.N[O][:, i]
            r[k + 3 * i + f] = -3
            A.append(r[None])
            b.append(np.array([1 - m.N[list(fixed)][:, i].sum() - m.D[list(fixed)][:, i, f].sum()]))
    A = np.vstack(A)
    b = np.concatenate(b).astype(float)
    r = milp(np.r_[np.ones(k), np.zeros(9)], integrality=np.ones(n), bounds=Bounds(np.zeros(n), np.full(n, cap)), constraints=LinearConstraint(A, b, b), options={"time_limit": tl})
    if r.x is None:
        return ("none" if r.status == 2 else "time"), None
    x = np.round(r.x[:k]).astype(int)
    mon = [int(O[i]) for i in range(k) for _ in range(x[i])]
    assert m.right([*fixed, *mon]) and (m.raw[[*fixed, *mon]].sum(0) == 0).all()
    return len(mon), tuple(mon)


def vectors(v):
    """broken generators by quantum numbers under our forces and parity"""
    h = v.h2
    Bs = lattice_basis(v.f.raw)
    out = []
    raw = v.f.raw
    F_ = v.f.X  # map orthonormal root -> raw via linear solve
    A = np.linalg.lstsq(F_, raw.astype(float), rcond=None)[0]
    for r in v.f.roots:
        rr = np.round(r @ A).astype(int)
        c = coords(Bs, rr[None])[0] % 2
        b = int("".join(map(str, c)), 2)
        out.append((r, rr, tuple(np.round(v.s.D @ r).astype(int)), bin(b & h).count("1") & 1))
    return out


SH = {"Q": (1 / 3, 3, 2), "u": (8 / 3, 0, 1), "d": (2 / 3, 0, 1), "e": (2, 0, 0), "L": (1, 1, 0)}
MP = 2.435e18
HU = 14  # copy of the Higgs of the top


def scale(x):
    g = np.sqrt(8 * np.pi / x)
    return g, 5.27e17 * g  # level two: g_st^2 = 2 g^2


def bare(x, ms, mf):
    M = scale(x)[1]
    from m32_forces import A0, B0, B1, MZ

    b = A0 - B0 * np.log(ms / MZ) / 2 / np.pi - B1 * np.log(M / ms) / 2 / np.pi
    if mf:
        b = b - np.log(ms / mf) / 2 / np.pi * np.array([2 / 3, 2, 2])
    return b


N = {"Q": 2, "u": 2, "d": 15, "L": 15, "e": 10}


def anym(N, x, ms, mf, floor=None, extra=0.0, obj=None):
    M = scale(x)[1]
    hi = np.log(M / ms) / 2 / np.pi
    ks = list(N)
    G = np.array([SH[k] for k in ks])
    r = bare(x, ms, mf) - x * np.array([5 / 3, 1, 1])
    b = [(0, N[k] * (hi if floor is None else min(hi, np.log(M / floor[k]) / 2 / np.pi))) for k in ks]
    c = np.r_[np.zeros(len(ks)), 1]
    z = linprog(c + 1e-4 * np.r_[np.ones(len(ks)), 0], A_ub=np.c_[np.vstack([G.T, -G.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*b, (0, None)])
    return z.x[-1], {k: round(float(v), 2) for k, v in zip(ks, z.x, strict=False) if v > 1e-6}, r


LS = 1 / (2 * np.pi)


class Meet:
    """forces with real masses at one set of fields: least-order terms, unknown coefficients c = 1 times (3.5 per extra value), gauge masses, sizes from D = 0"""

    def __init__(self, v, O, kmax=4):
        self.v = v
        self.O = np.array(O)
        m = v.m
        self.P = v.X[self.O]
        self.V = vectors(v)
        self.blocks = {}
        for k, par in SECT:
            A = sel(v, KK[k], par)
            B_ = sel(v, tuple(-x for x in KK[k]), par)
            if not B_:
                continue
            ent = []
            for i, a in enumerate(A):
                for j, b in enumerate(B_):
                    if b == 14:
                        continue
                    n, mon = least(v, O, (a, b), tl=2)
                    if mon:
                        ent.append((i, j, [O.index(x) for x in mon]))
            # gauginos: root r with quantum numbers of kind k (row like a field) and its mirror
            rows = [r for r in self.V if r[2] == KK[k] and r[3] == par]
            g = []
            for q, (_r, rr, _, _) in enumerate(rows):
                # gaugino row q x mirror b: <S> with b = S - r ; gaugino column q x field a: a = S + r
                for o_, a0 in enumerate(self.O):
                    for j, b in enumerate(B_):
                        if (m.raw[b] == m.raw[a0] - rr).all() and m.copy[b][1] == m.copy[a0][1]:
                            g.append(("r", q, j, o_))
                    for i, a in enumerate(A):
                        if (m.raw[a] == m.raw[a0] + rr).all() and m.copy[a][1] == m.copy[a0][1]:
                            g.append(("c", q, i, o_))
            self.blocks[k, par] = (A, B_, ent, len(rows), g)
        rng = np.random.default_rng(4)
        self.co = {k: rng.uniform(0.6, 1.4, len(b[2])) * rng.choice([-1, 1], len(b[2])) for k, b in self.blocks.items()}

    def spectrum(self, S, x, c=3.5):
        """masses in GeV; S in units of M_P"""
        g, _ = scale(x)
        out = {}
        for key, (A, B_, ent, nv, G) in self.blocks.items():
            M = np.zeros((len(A) + nv, len(B_) + nv))
            for (i, j, mon), z in zip(ent, self.co[key], strict=False):
                M[i, j] = z * g * MP * np.prod(S[mon]) * c ** (len(mon) - 1)
            for t, q, j, o in G:
                if t == "r":
                    M[len(A) + q, j] += g * MP * S[o]
                else:
                    M[j, len(B_) + q] += g * MP * S[o]
            drop = [B_.index(14)] if 14 in B_ else []
            M = np.delete(M, drop, 1)
            sv = np.linalg.svd(M, compute_uv=False)
            out[key] = (sv, nv)
        return out


def allterms(v):
    E = np.array(v.even)
    t0 = time.time()
    W = {}

    def combos(k):
        return E[np.array(list(itertools.combinations_with_replacement(range(len(E)), k)))]

    for a, b in ((1, 2), (2, 2), (2, 3), (3, 3)):
        A, B_ = combos(a), combos(b)
        ha, hb = v.h[A].sum(1), v.h[B_].sum(1)
        o = np.argsort(hb)
        hs = hb[o]
        lo, hi = np.searchsorted(hs, -ha, "left"), np.searchsorted(hs, -ha, "right")
        n = hi - lo
        r = np.repeat(np.arange(len(ha)), n)
        q = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n) + np.repeat(lo, n)
        M = np.unique(np.sort(np.c_[A[r], B_[o[q]]], 1), axis=0) if len(r) else np.zeros((0, a + b), int)
        D = v.m.D[M].sum(1)
        c = 1 - v.m.N[M].sum(1)
        R = D - c[:, :, None]
        ok = ((R % 3 == 0) & (R >= 0)).all((1, 2)) if len(M) else np.zeros(0, bool)
        W[a + b] = M[ok]
        print(a + b, "fields: by charges", len(M), "exact", int(ok.sum()), round(time.time() - t0, 1))
    S_ = set()
    for _k, M in W.items():
        for x in M.tolist():
            c = C(x)
            s_ = set(x)
            for a in s_:
                S_.add(tuple(sorted(s_ - {a} if c[a] == 1 else s_)))
    S_ = sorted(S_, key=len)
    mn = []
    for x in S_:
        if not any(set(y) <= set(x) for y in mn):
            mn.append(x)
    print("minimal forbidden sets", len(mn), C(map(len, mn)))
    return W, mn


def massterms(v):
    t0 = time.time()
    G = {}
    for k, par in SECT:
        A = sel(v, KK[k], par)
        B_ = sel(v, tuple(-x for x in KK[k]), par)
        if not A or not B_:
            continue
        prs = [(a, b) for a in A for b in B_]
        keep = []
        terms(v, v.even, prs, 4 if k not in "Qu" else 1, keep)
        g = collections.defaultdict(set)
        for j, _n, mon in keep:
            g[prs[j]].add(mon)
        # keep only minimal supports
        for q in g:
            S_ = sorted({tuple(sorted(set(x))) for x in g[q]}, key=len)
            mn = []
            for x in S_:
                if not any(set(y) <= set(x) for y in mn):
                    mn.append(x)
            g[q] = (sorted(g[q], key=len), mn)
        G[k, par] = (A, B_, dict(g))
        print(k, par, len(keep), "supports", sum(len(x[1]) for x in g.values()), round(time.time() - t0, 1), flush=True)
    return G


STEP = 70.0
CAP = {("L", 1): 3, ("e", 1): 4, ("e", 0): 4}
WT = {"e": 3.0, "d": 1.0, "L": 1.0}


def joint(v, G, need, cuts, tl, vmax=4, hu=14, gap=0.03, floor=0.03, seed=0, relax=True, strict=(), qeven=False):
    N = np.array(v.even)
    k = len(N)
    P = v.X[N]
    pos = {int(a): x for x, a in enumerate(N)}
    m = v.m
    E2 = set()
    bad = set()
    for x in range(k):
        for y in range(x, k):
            for c in v.byh.get(int(-v.h[N[x]] - v.h[N[y]]), []):
                if m.right((N[x], N[y], c)):
                    (bad.add(x) if x == y else E2.add((x, y)))
            if y > x and m.copy[N[x]][1] == m.copy[N[y]][1] and tuple(np.round(P[x] - P[y], 4).tolist()) in v.rk:
                E2.add((x, y))
    rows = []
    lo = []
    hi = []
    wz = {}

    def lc(r, a, b):
        rows.append(r)
        lo.append(a)
        hi.append(b)

    n = 2 * k + 1
    mono = {}
    Z = []

    def mon(s_):
        nonlocal n
        if len(s_) == 1:
            return k + pos[s_[0]]
        if s_ not in mono:
            mono[s_] = n
            n += 1
            for a in s_:
                lc([(mono[s_], 1), (k + pos[a], -1)], -np.inf, 0)
        return mono[s_]

    for key in need:
        A, B_, g = G[key]
        cols = [b for b in B_ if b != hu]
        Zk = {}
        for (a, b), (raw, sup) in g.items():
            if b == hu:
                continue
            S1 = [s_ for s_ in sup if min(len(x) for x in raw if set(x) >= set(s_)) <= vmax]
            if not S1:
                continue
            z = n
            n += 1
            Zk[a, b] = z
            Z.append(z)
            wz[z] = WT[key[0]] * (1.0 if any(len(x) == 1 for x in sup) else 0.9)
            lc([(z, 1)] + [(mon(s_), -1) for s_ in S1], -np.inf, 0)
        for b in cols:
            r = [(z, 1) for (a_, b_), z in Zk.items() if b_ == b]
            lc(r, 0, 1)
        lc([(z, 1) for z in Zk.values()], CAP.get(key, len(cols)) if key in strict else 0, CAP.get(key, len(cols)))
        for a in A:
            r = [(z, 1) for (a_, b_), z in Zk.items() if a_ == a]
            if r:
                lc(r, 0, 1)
    if hu is not None:
        for (_, b), (_, sup) in G["L", 0][2].items():
            if b == hu:
                for s_ in sup:
                    lc([(k + pos[x], 1) for x in s_], -np.inf, len(s_) - 1)
    for x, y in E2:
        lc([(k + x, 1), (k + y, 1)], -np.inf, 1)
    for x in bad:
        lc([(k + x, 1)], 0, 0)
    for x in range(k):
        lc([(x, 1), (k + x, -1)], -np.inf, 0)
        lc([(x, 1), (k + x, -floor)], 0, np.inf)
    for g in v.joins:
        if g[0] in pos:
            for y in g[1:]:
                for o in (0, k):
                    lc([(o + pos[g[0]], 1), (o + pos[y], -1)], 0, 0)
    for i in range(22):
        lc([(x, P[x, i]) for x in range(k) if abs(P[x, i]) > 1e-9] + [(2 * k, v.tr[i])], 0, 0)
    for r in v.f.roots:
        lc([(k + x, 1) for x in range(k) if abs(P[x] @ r) > 1e-7], 1, np.inf)
    for q in (("Q", 1), ("Q", 0), ("u", 1)):
        A, B_, g = G[q]
        for b in B_:
            if not qeven and b in (176, 178):
                continue
            lc([(k + pos[s_[0]], 1) for (a_, b_), (raw, sup) in g.items() if b_ == b for s_ in sup], 1, np.inf)
    for c in cuts:
        lc([(k + pos[a], 1) for a in c], -np.inf, len(c) - 1)
    rng = np.random.default_rng(seed)
    t0 = time.time()
    while True:
        A = lil_matrix((len(rows), n))
        for i, r in enumerate(rows):
            for j, c in r:
                A[i, j] += c
        cost = np.zeros(n)
        for z in Z:
            cost[z] = -wz[z]
        cost[k : 2 * k] = 0.003 * (1 + 0.2 * rng.random(k))
        ub = np.ones(n)
        lb = np.zeros(n)
        lb[2 * k] = 1e-3
        ig = np.ones(n)
        ig[:k] = 0
        ig[2 * k] = 0
        r = milp(cost, integrality=ig, constraints=LinearConstraint(A.tocsr(), lo, hi), bounds=Bounds(lb, ub), options={"time_limit": min(STEP, max(3, tl - (time.time() - t0))), "mip_rel_gap": gap})
        if r.x is None:
            return None, r.message[:80]
        on = np.nonzero(r.x[k : 2 * k] > 0.5)[0]
        null = np.linalg.svd(P[on])[2][np.linalg.matrix_rank(P[on], tol=1e-7) :]
        msg = f"pairs {int(round(r.x[Z].sum()))} bound {-r.mip_dual_bound:.2f}"
        print("   ", msg, "on", len(on), "forces left", len(null), round(time.time() - t0, 1), flush=True)
        if len(null) == 4:
            return (N[on].tolist(), r.x[on], float(r.x[2 * k])), msg
        q = np.linalg.qr(v.s.D.T)[0]
        ex = np.linalg.svd(null - null @ q @ q.T)[2][0]
        lc([(k + x, 1) for x in range(k) if abs(P[x] @ ex) > 1e-7], 1, np.inf)
        if time.time() - t0 > tl:
            return None, "time"


C3 = [(1, 0), (-1, 1), (0, -1)]
C3b = [(0, 1), (1, -1), (-1, 0)]
Y = {"Q": 1, "u": -4, "d": 2, "L": -3, "e": 6, "H": 3, "h": -3, "D": -2, "E": 2}  # D = colour triplet with charge of the mirror of d; E even d


def comp(v, k, par, col=None, wk=0):
    """copies with one colour and weak component of kind k; D, E: the even triplets with the charges of the mirror of d and of d"""
    c = {"Q": C3, "D": C3, "u": C3b, "d": C3b, "E": C3b}.get(k)
    c = c[col] if c else (0, 0)
    return sel(v, (*c, wk, Y[k]), par)


def orders(v, nm, lists, cap=700, tl=1.0, tmax=25):
    """least number of values for every combination of the lists"""
    t0 = time.time()
    allc = list({tuple(sorted(c)): c for c in itertools.product(*lists)}.values())
    n = len(allc)
    if n > cap:
        allc = [allc[i] for i in np.random.default_rng(0).permutation(n)[:cap]]
    out = C()
    ex = {}
    for c in allc:
        o = least(v, v.on, c, cap=20, tl=tl)
        out[o[0]] += 1
        ex.setdefault(o[0], (c, o[1]))
        if time.time() - t0 > tmax:
            break
    num = sorted(k for k in out if isinstance(k, int))
    print(f"  {nm}: combinations {n}, tested {sum(out.values())}, least orders", [(k, out[k]) for k in num[:6]], "none", out["none"], "undecided", out["time"], "first", ex.get(num[0]) if num else "-", flush=True)
    return out


def rule():
    s = load17()[0]
    m = M64(s)
    v = V()
    print("states", len(m.copy), "neutral", int(v.neu.sum()))
    key = collections.defaultdict(list)
    for i, r in enumerate(m.raw.tolist()):
        key[tuple(r)].append(i)
    ex, old, n = set(), set(), len(m.copy)
    for i in range(n):
        for j in range(i, n):
            for k in key.get(tuple((-m.raw[i] - m.raw[j]).tolist()), []):
                if k >= j and m.right((i, j, k)):
                    ex.add(tuple(sorted(int(m.fa[z]) for z in (i, j, k))))
    for a in range(len(s.s.m)):
        for b in range(a, len(s.s.m)):
            for c in s.third(a, b):
                old.add(tuple(sorted((a, b, int(c)))))
    print("three fields: exact", len(ex), "rule of build_onetop", len(old), "common", len(ex & old))


def parity():
    s = load17()[0]
    f = s.s
    X, ns, bits = parities(s)
    H = np.array([0], dtype=np.int64)
    for q in ns:
        H = np.concatenate([H, H ^ q])
    sg = {k: np.array([int(m) * ((tuple(w) == z) - (tuple(w) == tuple(-x for x in z))) for w, m in zip(s.w.tolist(), f.m, strict=False)]) for k, z in KK.items()}
    lk = np.zeros(len(f.m), bool)
    lk[s.links] = 1
    neu = (s.w == 0).all(1)
    good = []
    for h in H:
        p = par(bits & h)
        if all((sg[k] * p).sum() == 3 and (sg[k] * (1 - p)).sum() == 0 for k in KK) and not p[lk].any():
            good.append((int(h), p))
    print("order-two symmetries", len(H), "with three odd of each and even joins", len(good), "even neutral contents", C(int(((p == 0) * f.m)[neu].sum()) for _, p in good))
    m = M64(s)
    key = collections.defaultdict(list)
    for i, r in enumerate(m.raw.tolist()):
        key[tuple(r)].append(i)
    ops = {"u d d": ((0, 1, 0, -4), (1, -1, 0, 2)), "Q d L": ((1, 0, 1, 1), (-1, 0, 0, 2)), "L L e": ((0, 0, 1, -3), (0, 0, -1, -3)), "Q Q D": ((1, 0, 1, 1), (-1, 1, -1, 1)), "u e D": ((0, 1, 0, -4), (0, 0, 0, 6))}
    w = s.w[m.fa]

    def pick(z):
        return [i for i in range(len(m.fa)) if tuple(w[i]) == z]

    for nm, (x, y) in ops.items():
        print("  first order", nm, len({(int(m.fa[a]), int(m.fa[b]), int(m.fa[c])) for a in pick(x) for b in pick(y) for c in key.get(tuple((-m.raw[a] - m.raw[b]).tolist()), []) if m.right((a, b, c))}))


def search(tl, seed, out):
    v = setup()
    G = massterms(v)
    cuts = set(allterms(v)[1])
    r, msg = joint(v, G, [("d", 1), ("d", 0), ("L", 1), ("L", 0), ("e", 1), ("e", 0)], cuts, float(tl), 4, seed=int(seed))
    print(msg)
    if r:
        print("fields", r[0], "\nsize", np.round(r[1], 4).tolist())
        pickle.dump(r, open(out, "wb"))


def ordertable():
    v = setup()
    O = v.on
    D = v.X[O].T @ v.x
    xi = np.linalg.lstsq(-v.tr[:, None], D, rcond=None)[0][0]
    print("fields on", len(O), f"xi {xi:.4f}", f"error of D {abs(D + xi * v.tr).max():.0e}", "smallest / largest value^2 %.3f" % (v.x.min() / v.x.max()))
    q = np.linalg.svd(v.X[O])[2][np.linalg.matrix_rank(v.X[O], tol=1e-7) :]
    print("U(1) directions left", len(q), "roots left", int((abs(v.X[O] @ v.f.roots.T).max(0) < 1e-7).sum()), "besides ours, which are sums of two copies")
    tg = [int(a) for a in np.nonzero(v.neu)[0]]
    print("F terms (one field off) with 3..8 fields", [len(v.monos(O, k, tg)) for k in range(2, 8)])
    inv = {(1, 0, 1, 1): "Q", (0, 1, 0, 2): "d", (0, 0, 1, -3): "L", (0, 0, 0, 6): "e", (0, 0, 0, 0): "neutral"}
    print("broken generators", dict(C(f"{inv.get(x[2], 'other')} {'odd' if x[3] else 'even'}" for x in vectors(v))))
    for k, p in SECT:
        A = sel(v, KK[k], p)
        B_ = sel(v, tuple(-x for x in KK[k]), p)
        if not B_:
            continue
        M = np.array([[(lambda n: n if isinstance(n, int) else 99)(least(v, O, (a, b), tl=2)[0]) for b in B_] for a in A])
        W = np.random.default_rng(0).uniform(0.5, 1.5, M.shape)
        r = []
        use = [j for j, b in enumerate(B_) if b != HU]
        for n in sorted(set(M.ravel()) - {99}):
            while len(r) < np.linalg.matrix_rank(np.where(M <= n, W, 0)[:, use]):
                r.append(int(n))
        print(f"  {k} {'odd' if p else 'even'}: fields {len(A)} mirrors {len(use)}, values needed {r}", f"; Higgs of the top (copy {HU}): first mass term with {M[:, B_.index(HU)].min()} values" if HU in B_ else "", flush=True)


def forces(x25=25.0):
    v = setup()
    K_ = Meet(v, v.on)
    xi = np.linalg.lstsq(-v.tr[:, None], K_.P.T @ v.x, rcond=None)[0][0]

    def size(a):
        return np.sqrt(v.x / xi * scale(a)[0] ** 2 / 192 / np.pi**2)

    S_ = size(x25)
    M = scale(x25)[1]
    print(f"1/alpha 25: values / M_P from {S_.min():.3f} to {S_.max():.3f}", f"string scale {M:.1e} GeV")
    for k, (sv, nv) in K_.spectrum(S_, x25).items():
        print("  ", k[0], "odd" if k[1] else "even", "broken gauge pairs inside", nv, "; masses (GeV), those above the string scale not listed", [f"{q:.0e}" for q in sv if q < M], "of", len(sv))
    for ms, mf in ((3e3, None), (1e6, 3e3), (1e8, 3e3), (1e10, 3e3)):
        rows = []
        for a in np.arange(6, 60, 1.0):
            g, M = scale(a)
            S_ = size(a)
            t = np.zeros(3)
            for k, (sv, nv) in K_.spectrum(S_, a).items():
                t += np.array(SH[k[0]]) * (np.log(M / np.clip(sv, 1e3, M)).sum() - 2 * nv * np.log(max(1, M / (g / 2**0.5 * MP * S_.min())))) / 2 / np.pi
            y = bare(a, ms, mf) - t - a * np.array([5 / 3, 1, 1])
            rows.append((np.ptp(y / np.array([5 / 3, 1, 1])), a, y))
        q = min(rows, key=lambda z: z[0])
        print(f"  m_S {ms:.0e}", f"miss {q[0]:.1f}", "at 1/alpha", q[1], "; combination r_Y - 2/3 r_3 - r_2 = %.1f" % (q[2][0] - 2 / 3 * q[2][2] - q[2][1]))


def light():
    N = {"Q": 2, "u": 2, "d": 15, "L": 15, "e": 10}
    print("weight of each pair in r_Y - 2/3 r_3 - r_2", {k: round(a - 2 / 3 * c - b, 2) for k, (a, b, c) in SH.items()})
    for ms, mf in ((3e3, None), (1e7, 3e3), (1e10, 3e3)):
        r = bare(25.0, ms, mf)
        print(f"  m_S {ms:.0e}", "needed %.2f" % (r[0] - 2 / 3 * r[2] - r[1]), end=" ")
        for nm, NN in (("any masses", N), ("Q and u heavy", {k: n for k, n in N.items() if k not in "Qu"})):
            z = min(((lambda t: (t[0], x, t[1]))(anym(NN, x, ms, mf)) for x in np.arange(2, 45, 0.5)), key=lambda t: t[0])
            print("|", nm, f"miss {z[0]:.2f}", "1/alpha", z[1], z[2], end=" ")
        n = -(r[0] - 2 / 3 * r[2] - r[1]) / 4 * 2 * np.pi
        M = scale(25.0)[1]
        print(f"| one Q pair at {M * np.exp(-n):.0e} GeV, two at {M * np.exp(-n / 2):.0e}", flush=True)


def least_size():
    """linear program: the smallest largest value that D = 0 allows, without asking anything of F"""
    v = setup()
    f = scale(25.0)[0] ** 2 / 192 / np.pi**2
    for nm, N in (("all even neutral fields", v.even), ("the fields of the stored point", v.on)):
        N = np.array(N)
        k = len(N)
        pos = {int(a): i for i, a in enumerate(N)}
        E = [np.eye(k)[pos[g[0]]] - np.eye(k)[pos[y]] for g in v.joins if g[0] in pos for y in g[1:]]
        A = np.vstack([v.X[N].T, *E]) if E else v.X[N].T
        b = np.r_[-v.tr, np.zeros(len(E))]
        for lab, need in (("any", []), ("each join and a mass for Q and u on at least 0.1 of the largest", [383, 179, 357])):
            c = np.r_[np.zeros(k), 1]
            G = np.vstack([np.c_[np.eye(k), -np.ones(k)]] + [np.r_[-np.eye(k)[pos[a]], 0.1][None] for a in need])
            r = linprog(c, A_ub=G, b_ub=np.zeros(len(G)), A_eq=np.c_[A, np.zeros(len(A))], b_eq=b, bounds=(0, None))
            print("  ", nm, "|", lab, "| least largest value / M_P", f"{(r.fun * f) ** 0.5:.3f}" if r.x is not None else r.message)


def stairs(draws=100, floor=None):
    """up and down masses of the light quarks: least-order terms, 3.5 per value, unknown coefficients between 0.6 and 1.4 with either sign, heavy pairs taken out"""
    v = setup()
    O = v.on
    if floor:
        v.x = resize(floor, v)
    xi = np.linalg.lstsq(-v.tr[:, None], v.X[O].T @ v.x, rcond=None)[0][0]
    S = dict(zip(O, np.sqrt(v.x / xi * scale(25.0)[0] ** 2 / 192 / np.pi**2), strict=True))
    print(f"  values / M_P from {min(S.values()):.3f} to {max(S.values()):.3f}")
    rng = np.random.default_rng(0)

    def size(A, B_, extra=(), c0=1.0):
        r = np.zeros((len(A), len(B_)))
        for i, a in enumerate(A):
            for j, b in enumerate(B_):
                m = least(v, O, (a, b, *extra))[1]
                if m is not None:
                    r[i, j] = np.prod([S[x] for x in m]) * 3.5 ** len(m) * c0
        return r

    def draw(M):
        return M * rng.uniform(0.6, 1.4, M.shape) * rng.choice([-1, 1], M.shape)

    def free(M):
        u, s, _ = np.linalg.svd(M)
        return u[:, M.shape[1] :]

    Q = comp(v, "Q", 1, 0, 1)
    MQ = size(Q, sel(v, (-1, 0, -1, -1), 1))
    for nm, y, hs in (("up", -4, [HU]), ("down", 2, sel(v, (0, 0, -1, -3), 0))):
        R = sel(v, (-1, 0, 0, y), 1)
        MR = size(R, sel(v, (1, 0, 0, -y), 1))
        for h in hs:
            Y0 = size(Q, R, (h,))
            s = np.array([np.linalg.svd(free(draw(MQ)).T @ draw(Y0) @ free(draw(MR)), compute_uv=False) for _ in range(int(draws))])
            print(f"  {nm}, Higgs {h}: light quarks {s.shape[1]}, median", [f"{q:.1e}" for q in np.median(s, 0)], "from", [f"{q:.0e}" for q in np.quantile(s, 0.1, 0)], "to", [f"{q:.0e}" for q in np.quantile(s, 0.9, 0)], flush=True)


def resize(floor="0.1", v=None):
    """same fields, D = 0 again, smallest largest value, with every value^2 at least floor times the largest"""
    v = v or setup()
    O, k = np.array(v.on), len(v.on)
    pos = {int(a): i for i, a in enumerate(O)}
    E = [np.eye(k)[pos[g[0]]] - np.eye(k)[pos[y]] for g in v.joins if g[0] in pos for y in g[1:]]
    A = np.vstack([v.X[O].T, *E])
    G = np.vstack([np.c_[np.eye(k), -np.ones(k)], np.c_[-np.eye(k), np.full(k, float(floor))]])
    r = linprog(np.r_[np.zeros(k), 1], A_ub=G, b_ub=np.zeros(2 * k), A_eq=np.c_[A, np.zeros(len(A))], b_eq=np.r_[-v.tr, np.zeros(len(E))], bounds=(0, None))
    print(r.message if r.x is None else (r.x[:k] / r.x[:k].max()).round(4).tolist())
    return r.x[:k]


def hidden():
    """hidden forces that do not touch ours: their matter, what of it can never pair whatever the order, and what pairs with up to four values"""
    v = setup()
    R = v.f.roots
    left, comps = {i for i in range(len(R)) if (abs(R[i] @ v.s.D.T) < 1e-6).all()}, []
    while left:
        st, c = [left.pop()], []
        while st:
            a = st.pop()
            c.append(a)
            n = [q for q in left if abs(R[a] @ R[q]) > 1e-6]
            left -= set(n)
            st += n
        comps.append(sorted(c))
    comps.sort()
    print("hidden root systems by number of roots", [len(c) for c in comps])
    nm = {(0, 0, 0, 0): "neutral", (0, 0, 0, 6): "e", (0, 0, 0, -6): "e*", (0, 0, 1, 3): "L*", (0, 0, 1, -3): "L", (0, 1, 0, 2): "d", (1, 0, 0, -2): "d*"}
    for c in comps:
        K = R[c]
        rk = np.linalg.matrix_rank(K, tol=1e-7)
        q = np.linalg.svd(K)[2][:rk].T
        pr = np.round(v.X @ q, 4) + 0.0
        ch = (abs(pr) > 1e-3).any(1)
        index = ((v.X @ K[0] / 2) ** 2).sum()
        # net number of every (hidden weight, our weight): a mass needs both reversed
        net = C()
        for p, w in zip(pr[ch].tolist(), v.w[ch].tolist(), strict=True):
            net[tuple(p), tuple(w)] += 1
        lone = {z: n - net.get((tuple(-x + 0.0 for x in z[0]), tuple(-x for x in z[1])), 0) for z, n in net.items()}
        lone = {z: n for z, n in lone.items() if n > 0}
        low = sum(n * float(np.array(z[0]) @ (K[0] @ q) / 2) ** 2 for z, n in lone.items())
        top = max(lone, key=lambda z: z[0])[0] if lone else None
        print(f"-- {len(c)} roots, rank {rk}: index of its matter {index:.1f}; least index at any order, our forces and this one whole: {low:.1f}")
        for sg, lab in ((1, "one weight"), (-1, "the opposite weight")):
            if top:
                print("     without partner,", lab, [(nm.get(w, w), n) for (p, w), n in lone.items() if p == tuple(sg * x + 0.0 for x in top) and min(w[:3]) >= 0])
        one = ~ch
        sg = {k: int((v.w[one] == np.array(z)).all(1).sum() - (v.w[one] == -np.array(z)).all(1).sum()) for k, z in KK.items()}
        print("     net content of the fields blind to it", sg)
        if rk != 3:
            continue
        E = np.nonzero(v.neu & (v.p == 0) & ~ch)[0].tolist()
        done = [0.0] * 4
        for u in {tuple(p) for p in pr[ch].tolist()}:
            for w in {tuple(x) for x in v.w[ch].tolist()}:
                A = np.nonzero((abs(pr - np.array(u)) < 1e-3).all(1) & (v.w == np.array(w)).all(1))[0].tolist()
                B_ = np.nonzero((abs(pr + np.array(u)) < 1e-3).all(1) & (v.w == -np.array(w)).all(1))[0].tolist()
                f = float(np.array(u) @ (K[0] @ q) / 2) ** 2
                if not A or not B_ or not f:
                    continue
                M = np.full((len(A), len(B_)), 9)
                for j, (n, _) in terms(v, E, [(a, b) for a in A for b in B_], 4).items():
                    M[j // len(B_), j % len(B_)] = n
                W = np.random.default_rng(0).uniform(0.5, 1.5, M.shape)
                for n in range(4):
                    done[n] += f * np.linalg.matrix_rank(np.where(M <= n + 1, W, 0))
        print("     proton parity, all", len(E), "even fields blind to it on, no F asked: light index with up to 1, 2, 3, 4 values", [round(float(index - x), 1) for x in done])


def sizes():
    """rough sizes with 3.5 per value beyond the first: second up quark on the Higgs of the top, and the mass of that Higgs"""
    v = setup()
    O = v.on
    xi = np.linalg.lstsq(-v.tr[:, None], v.X[O].T @ v.x, rcond=None)[0][0]
    S = dict(zip(O, np.sqrt(v.x / xi * scale(25.0)[0] ** 2 / 192 / np.pi**2), strict=True))
    print({k: round(float(x), 3) for k, x in S.items()})
    for a in comp(v, "Q", 1, 0, 1):
        r = [(b, *least(v, O, (a, b, HU))) for b in sel(v, (-1, 0, 0, -4), 1)]
        print("  up: Q", a, [(b, n, f"{np.prod([S[x] for x in m]) * 3.5**n:.1e}") for b, n, m in r if m is not None])
    for a in sel(v, (0, 0, 1, -3), 0):
        n, m = least(v, O, (a, HU))
        if m:
            print("  Higgs of the top with", a, "values", n, f"mass {np.prod([S[x] for x in m]) * 3.5 ** (n - 1) * scale(25.0)[0] * MP:.0e} GeV")


def proton():
    v = setup()

    def f(*a):
        return comp(v, *a)

    orders(v, "QQQL", [f("Q", 1, 0, 1), f("Q", 1, 1, 1), f("Q", 1, 2, -1), f("L", 1, None, -1)])
    orders(v, "uude", [f("u", 1, 0), f("u", 1, 1), f("d", 1, 2), f("e", 1)])
    orders(v, "QQD", [f("Q", 1, 0, 1), f("Q", 1, 1, -1), f("D", 0, 2)])
    orders(v, "QLE", [f("Q", 1, 0, 1), f("L", 1, None, -1), sel(v, (-1, 0, 0, 2), 0)])
    orders(v, "ueD", [f("u", 1, 2), f("e", 1), sel(v, (1, 0, 0, -2), 0)])
    orders(v, "udE", [f("u", 1, 0), f("d", 1, 1), f("E", 0, 2)])
    orders(v, "udd, forbidden by the parity", [f("u", 1, 0), f("d", 1, 1), f("d", 1, 2)])
    from a2cubed_5_proton import LIMIT

    g2 = 4 * np.pi / 25
    for md in (1e17, 2e14):
        print(f"  exchange with first-order couplings, even d pair at {md:.0e} GeV, every mixing 1: m_S at least {(g2 * g2 / md * 3e3 / (LIMIT * 16 * np.pi**2)) ** 0.5:.0e} GeV")


def yukawa():
    v = setup()

    def L_(y):
        return sel(v, (0, 0, -1, y), 0)

    for h in L_(3):
        orders(v, f"Q u H{h}", [comp(v, "Q", 1, 0, 1), sel(v, (-1, 0, 0, -4), 1), [h]], tmax=6)
    for h in L_(-3):
        orders(v, f"Q d h{h}", [comp(v, "Q", 1, 0, 1), sel(v, (-1, 0, 0, 2), 1), [h]], tmax=6)
    for h in L_(-3):
        orders(v, f"L e h{h}", [sel(v, (0, 0, 1, -3), 1), comp(v, "e", 1), [h]], tmax=6)


def top():
    import core_topmass as K
    from e6_high_scale import standard

    R = 2**0.5

    def fixed(tb, ms, rel):
        def g(mt):
            x = K.up(K.low(mt, ms, tb), ms, tb, [])
            return 5.0 if np.isnan(x[3]) else x[3] - rel * (x[1] + x[2]) / 2

        return brentq(g, 60, 230, xtol=0.1)

    for ms in (3.1e3, 1e5, 1e7, 1e9):
        print(f"  superpartners at {ms:.0e}", "tan beta: m_t", [(tb, round(fixed(tb, ms, R), 1)) for tb in (1.0, 1.5, 2.0, 3.0, 5.0, 20.0)], "; half the coupling, tan beta 3:", round(fixed(3.0, ms, R / 2), 1), flush=True)
    for ms in (1e5, 1e6, 1e7, 1e8, 1e9, 1e10):
        q = K.solve(None, ms, None, rel=R)
        print(f"  tan beta from the Higgs mass, m_S {ms:.0e}", "m_t {:.1f} tan beta {:.2f}".format(*q[:2]), flush=True)

    def z(mt):
        return standard(mt, 125.13, 0.118)(np.log(5e17))

    for r in (R, R / 2):
        print(f"  no superpartners, coupling / ours = {r:.2f}", f"m_t {brentq(lambda mt, r=r: z(mt)[3] - r * (z(mt)[1] + z(mt)[2]) / 2, 120, 300, xtol=0.1):.1f}")


if __name__ == "__main__":
    c = sys.argv[1]
    print("==", *sys.argv[1:2], flush=True)
    dict(rule=rule, parity=parity, terms=lambda: allterms(setup()), search=search, orders=ordertable, forces=forces, light=light, proton=proton, sizes=sizes, hidden=hidden, stairs=stairs, resize=resize, least=least_size, yukawa=yukawa, top=top)[c](*sys.argv[2:])
