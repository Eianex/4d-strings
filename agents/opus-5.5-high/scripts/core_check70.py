# ruff: noqa: E501, E741
r"""CORE-70, check: the 28-value point of M56 with a second program (report core-check70.md, R12400 to R12419)

Input: core_check70_input.json = the 310 fields of core_check56.py (sector, 22 charges x 36, glue class), the numbers of the stored engine as names, right momenta, and the 28 stored values.  Nothing of core_point56.py, core_m56.py or their engines is imported.
point     D = 0 for the 22 commuting charges and all roots; what the values leave; who feels the hidden force that is left
force     every F equation with two or three values, for the 310 fields; F = 0 as "doublets parallel"; size of the residue for any ratio of the two four-field coefficients
rules     the two zero rules: integer statements on E6 and the counterexample search on terms of neutral fields
pairs     least order of every extra pair with the zero rules, and its size
run       three forces at one loop with those masses: how much freedom hides behind a miss of zero
light     terms of the up quarks, and the direction where charm / top goes down
deep      the half-charged doublets with 8 to 12 values
masses    singular values of the pair masses with one drawn coefficient per invariant of the turns
proton    u d d, Q L d, L L e, Q Q Q L, u u d e to seven values
Run: PYTHONPATH=../../../src:. python core_check70.py <command>
"""
import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, linear_sum_assignment, linprog

D = json.loads((Path(__file__).resolve().parents[1] / "data" / "core_check70_input.json").read_text())
F0 = np.array(D["fields"])
K, P, CI = F0[:, 0], F0[:, 1:], np.array(D["CI x 12"])
G = CI / 12 / 1296                                                       # P G P^T = products of momenta
CL, SG, KR, ROOTS = np.array(D["class"]), np.array(D["copy"]), np.array(D["right momenta x 6"]), np.array(D["roots"])
PLANE = D["roots of the plane currents x 6"]
PW = np.round(P @ G @ np.array(D["W products x 36"]) % 1 * 12).astype(int)
ON = sorted(map(int, D["point"]))
V = np.array([complex(*D["point"][str(i)]) for i in ON])
AT = D["names"]
OUR = 36 * np.vstack([D["colour"], D["weak"]])
Y = np.array(D["Y x 36"])
Q = np.round(np.c_[P @ G @ OUR.T, 6 * P @ G @ Y]).astype(int)              # two colour weights, weak weight, 6 Y
H = np.array([{1: (1, 1, 4), 2: (2, 2, 2), 3: (3, 3, 0)}[k] if k else (0, 0, 6) if p == 8 else (6, 0, 0) if s == 1 else (0, 6, 0) for k, p, s in zip(K, PW, SG, strict=True)])
W3 = np.exp(2j * np.pi / 3)
T0 = time.time()


def name(i):
    return f"{i}{'p' if SG[i] else 's'}{K[i]}"


# ---------- the right side ----------
def turns():
    """the 24 turns of the planes 1, 2 that commute with the turn and leave the plane 3 still, as 2 x 2 unitary matrices in the basis of the two copies"""
    m = np.array(D["elements of W(E6) that commute with the turn"])
    w = next(x for x in m if round(np.trace(x)) == 1 and abs(np.poly(x) - [1, -1, 2, -1, 2, -1, 1]).max() < 1e-6 and all((x @ y == y @ x).all() for y in m))
    e, U = np.linalg.eig(w.astype(float))
    L = np.linalg.inv(U)
    a, b = np.flatnonzero(abs(e - np.exp(1j * np.pi / 3)) < 1e-6), np.flatnonzero(np.minimum(abs(e - W3), abs(e - W3.conj())) < 1e-6)
    g = [q[np.ix_(a, a)] for x in m for q in [L @ x @ U] if abs(q[np.ix_(b, b)] - np.eye(2)).max() < 1e-6]
    r = next(x for x in g if abs(np.linalg.det(x) - W3) < 1e-6 and abs(np.trace(x) - 1 - W3) < 1e-6)
    e, U = np.linalg.eig(r)
    U = U[:, np.argsort(abs(e - 1))]
    U = U / np.sqrt(np.einsum("ij,ik,kj->j", U.conj(), sum(x.conj().T @ x for x in g), U).real)
    g = np.array([np.linalg.inv(U) @ x @ U for x in g])
    assert len(g) == 24 and max(abs(x.conj().T @ x - np.eye(2)).max() for x in g) < 1e-9
    return g


G4 = turns()
DET = np.linalg.det(G4)
S3 = ((K == 3) & (PW == 6)).astype(int)                                  # single of sector 3 that turns with the determinant
UP = ((SG != 0) & ((SG == 1) == (K == 2))).astype(int)                   # doublets: second component


@lru_cache(None)
def invariant(n0, n1, s):
    """does the product of n0 first and n1 second components and s singles contain what W needs (the determinant)?"""
    return bool(abs((DET**(s - 1) * G4[:, 0, 0]**n0 * G4[:, 1, 1]**n1).mean()) > 1e-9)


@lru_cache(None)
def reach(n):
    if not any(n):
        return frozenset([(0,) * 8])
    a = next(i for i in range(3) if n[i])
    return frozenset(tuple(x + y for x, y in zip(l, r, strict=True)) for l in reach(tuple(x - (i == a) for i, x in enumerate(n))) for r in PLANE[a])


def why(f):
    """None: allowed; or the reason why the coefficient of the fields f (left charges with sum zero) vanishes"""
    f = list(f)
    n = H[f].sum(0) - 6
    if K[f].sum() % 6 or (n < 0).any() or (n % 6).any():
        return "sector or plane"
    if tuple((-KR[f].sum(0)).tolist()) not in reach(tuple((n // 6).tolist())):
        return "right momentum"
    d, u = int((SG[f] != 0).sum()), int(UP[f].sum())
    if not invariant(d - u, u, int(S3[f].sum())):
        return "copies" if d == 2 else "turns"
    if (n[2] // 6) % 2 and len({CL[i] for i in f if K[i] == 2} | {2 * CL[i] % 3 for i in f if K[i] == 1}) < 2:
        return "mirror"
    return None


# ---------- monomials of the values ----------
class Mono:
    def __init__(self, on, half):
        self.on, r = np.array(on), np.random.default_rng(1).integers(1, 2**40, size=22)
        self.h = P @ r
        self.t = []
        c, s = np.zeros((1, 0), np.int16), np.zeros(1, np.int64)
        for n in range(half + 1):
            o = np.argsort(s, kind="stable")
            self.t.append((c[o], s[o]))
            if n < half:
                last = c[:, -1] if n else np.zeros(1, int)
                k = len(on) - last
                i = np.repeat(np.arange(len(c)), k)
                j = np.concatenate([np.arange(a, len(on)) for a in last])
                c, s = np.c_[c[i], j].astype(np.int16), s[i] + self.h[self.on[j]]

    def __call__(self, t, n):
        """sorted monomials with n values whose charges cancel those of the fields t"""
        t = np.array(t, int)
        g, a = -int(self.h[t].sum()), n // 2
        (A, x), (B, y) = self.t[a], self.t[n - a]
        l, r = np.searchsorted(y, g - x, "left"), np.searchsorted(y, g - x, "right")
        i = np.repeat(np.arange(len(x)), r - l)
        if not len(i):
            return np.zeros((0, n), int)
        j = np.arange(len(i)) - np.repeat(np.cumsum(r - l) - (r - l), r - l) + np.repeat(l, r - l)
        A, B = A[i], B[j]
        k = A[:, -1] <= B[:, 0] if a else np.ones(len(B), bool)
        m = self.on[np.c_[A[k], B[k]]]
        return m[~(P[t].sum(0) + P[m].sum(1)).any(1)] if len(m) else m


def allowed(t, ms):
    """monomials ms (rows) that no rule kills, and the count of reasons"""
    c, out = Counter(), []
    for m in ms.tolist():
        w = why((*t, *m))
        c[w or "allowed"] += 1
        if w is None:
            out.append(tuple(m))
    return out, c


def kinds():
    def s(*q):
        return np.flatnonzero((Q == q).all(1)).tolist()
    return {"d": (s(1, 0, 0, -2), s(-1, 0, 0, 2)), "triplet of half charge": (s(1, 0, 0, 1), s(-1, 0, 0, -1)), "Higgs or L": (s(0, 0, 1, 3), s(0, 0, -1, -3)), "single of charge 1/2": (s(0, 0, 0, 3), s(0, 0, 0, -3)), "doublet of half charges": (s(0, 0, 1, 0), s(0, 0, -1, 0))}


def table(top, only=None, half=4):
    """{kind: (rows, columns, least orders, {(a, b): allowed terms at every order})}"""
    M, out = Mono(ON, half), {}
    for k, (A, B) in kinds().items():
        if only and k not in only:
            continue
        L, T = np.full((len(A), len(B)), 99), defaultdict(dict)
        for (i, a), (j, b) in itertools.product(enumerate(A), enumerate(B)):
            for n in range(1, top + 1):
                ok = allowed((a, b), M((a, b), n))[0]
                if ok:
                    T[a, b][n] = ok
                    L[i, j] = min(L[i, j], n)
        out[k] = A, B, L, T
    return out


def deep():
    """the pairs without a term up to eight values"""
    A, B = kinds()["doublet of half charges"]
    M = Mono(ON, 6)
    print("monomials ready", round(time.time() - T0, 1), "s", flush=True)
    even = [65, 83, 64, 82]
    for a in A:
        for b in B:
            if a in even or b in even:
                for n in range(8, 13):
                    ms = M((a, b), n)
                    if len(ms):
                        ok, c = allowed((a, b), ms)
                        print(name(a), name(b), "values", n, dict(c), [name(i) for i in ok[0]] if ok else "", flush=True)
                        if ok:
                            break


# ---------- masses at the point, with the copies tied by the 24 turns ----------
MATE = {i: next((j for j in range(len(P)) if j != i and SG[j] == -SG[i] and (F0[j] == F0[i]).all()), i) if SG[i] else i for i in range(len(P))}
SPEC = {i: min(i, MATE[i]) for i in MATE}


SEED = 0


@lru_cache(None)
def tensor(key, d, s):
    """a coefficient drawn at random among those that the 24 turns allow: d doublets, s singles that turn with the determinant"""
    r = np.random.default_rng([SEED, *key[0], 999, *key[1]])
    t, out = r.normal(size=(2,) * d) + 1j * r.normal(size=(2,) * d), 0
    for g, z in zip(G4, DET, strict=True):
        x = t
        for k in range(d):
            x = np.moveaxis(np.tensordot(g, x, (0, k)), 0, k)            # W(g phi) = det(g) W(phi)
        out = out + z**(s - 1) * x
    return out / 24


def families(t, ms):
    """allowed monomials ms of the values in front of the fields t, grouped: same fields up to the choice of the copy"""
    out = defaultdict(list)
    for m in ms:
        out[tuple(sorted(SPEC[i] for i in m))].append(m)
    return out


def value(t, fam, v):
    """(sum of the group of terms at the values v, largest single term), coefficient of size 1 and tied by the turns"""
    f = [*t, *fam]
    d = [i for i in f if SG[i]]
    T = tensor((tuple(SPEC[i] for i in t), fam), len(d), int(S3[f].sum()))
    z = np.prod([v.get(i, 0) for i in fam if not SG[i]] or [1.])
    big = abs(z)
    for i in t:
        if SG[i]:
            T = T[UP[i]]
    n0 = sum(1 for i in t if SG[i])
    for i in d[n0:]:
        a, b = (i, MATE[i]) if UP[i] == 0 else (MATE[i], i)
        x = np.array([v.get(a, 0), v.get(b, 0)])
        T, big = np.tensordot(x, T, (0, 0)), big * abs(x).max()
    return complex(z * T), float(big)


def live(t, n, M, v, show=False):
    """families of terms with n values that do not cancel at the values v; and those that cancel"""
    ok = allowed(t, M(t, n))[0]
    yes, no = [], []
    for fam in families(t, ok):
        x, big = value(t, fam, v)
        (yes if abs(x) > 1e-7 * big else no).append((fam, abs(x), big))
    return yes, no


PAR = (128, 194, 202, 216, 262, 267)                                     # F = 0 makes these six doublets parallel (command force)


def point_values(phase=0.7):
    """the stored values with the copies in the common basis of the turns: F = 0 fixes the phase between the copies of every doublet but one (phase), which no equation to four fields fixes"""
    v = dict(zip(ON, V.tolist(), strict=True))
    def two(i):
        return (i, MATE[i]) if UP[i] == 0 else (MATE[i], i)
    a, b = two(267)
    e = np.array([v[a], v[b] * np.exp(1j * phase)])
    e = e / np.linalg.norm(e)
    for i in PAR:
        n = np.hypot(*[abs(v[j]) for j in two(i)])
        assert abs(abs(v[two(i)[1]] / v[two(i)[0]]) - abs(e[1] / e[0])) < 1e-9        # |second / first| is the same for the six
        for j, x in zip(two(i), e, strict=True):
            v[j] = complex(n * x)
    v[two(164)[1]] *= np.exp(1j * phase)
    return v


def pairs(top="8", half="4"):
    """least order of every extra pair: (a) single terms allowed, (b) sums of terms that do not cancel at the point"""
    M, v, gone = Mono(ON, int(half)), point_values(), Counter()
    for k, (A, B) in kinds().items():
        L = np.full((2, len(A), len(B)), 99)
        for (i, a), (j, b) in itertools.product(enumerate(A), enumerate(B)):
            for n in range(1, int(top) + 1):
                y, z = live((a, b), n, M, v)
                if y or z:
                    L[0, i, j] = min(L[0, i, j], n)
                gone[k, "cancel"] += len(z)
                gone[k, "stay"] += len(y)
                if y:
                    L[1, i, j] = n
                    break
        for x, l in zip(("allowed", "at the point"), L, strict=True):
            i, j = linear_sum_assignment(np.minimum(l, 40))
            print(k, x, sorted(l[i, j].tolist()), "| without:", [(name(A[a]), name(B[b])) for a, b in zip(i, j, strict=True) if l[a, b] == 99], round(time.time() - T0, 1), "s", flush=True)
    print(dict(gone))


def down(a):
    """lower weak component of the field a"""
    r = next(x for x in ROOTS if (np.round(x @ G @ OUR.T) == [0, 0, 2]).all())
    return next(j for j in range(len(P)) if (P[j] == P[a] - r).all() and K[j] == K[a] and SG[j] == SG[a] and (KR[j] == KR[a]).all())


def matrix(A, B, tops, v, f=1., M=None, anti=False):
    """mass matrix of the rows A and columns B with the values f x v, one drawn coefficient per invariant, terms with up to `tops` values"""
    M = M or Mono(ON, (max(tops) + 1) // 2)
    out = {n: np.zeros((len(A), len(B)), complex) for n in tops}
    for (i, a), (j, b) in itertools.product(enumerate(A), enumerate(B)):
        if anti and j <= i:
            continue
        for n in tops:
            for fam, _ms in families((a, b), allowed((a, b), M((a, b), n))[0]).items():
                x, big = value((a, b), fam, v)
                out[n][i, j] += x if abs(x) > 1e-9 * big else 0
            if anti:
                out[n][j, i] = -out[n][i, j]
    return out


def sizes(x):
    """factor of one value sqrt(X), and GeV of a term without values"""
    g = (4 * np.pi / x)**.5
    return .317 * g, 1.94e17 * g / .317


def masses(top="9", half="5", x="19.5", only="", seed="0"):
    """masses of all extra pairs at the point: singular values, sizes of the report, and the order of each one from the change under f -> f / 1.1"""
    global SEED
    SEED = int(seed)
    tensor.cache_clear()
    M, v, (f, u) = Mono(ON, int(half)), point_values(), sizes(float(x))
    out = {}
    for k, (A, B) in kinds().items():
        if only not in k:
            continue
        anti = k == "doublet of half charges"
        if anti:
            B = [down(a) for a in A]
        m = matrix(A, B, range(1, int(top) + 1), v, M=M, anti=anti)
        s, t = (np.linalg.svd(sum(q * (f / c)**n for n, q in m.items()))[1] for c in (1., 1.1))
        n = np.log(s / np.maximum(t, 1e-300)) / np.log(1.1)
        r = [(round(float(b), 1), float(f"{a * u:.2g}")) if a > 1e-13 * s[0] else None for a, b in zip(s, n, strict=True)]
        out[k] = r[::2] if anti else r
        print(k, "| (order, GeV):", out[k], round(time.time() - T0, 1), "s", flush=True)
    return out


# ---------- three forces ----------
MZ = 91.19
A0 = np.array([127.95 * (1 - .23122), 127.95 * .23122, 1 / .1180])       # 1/alpha of hypercharge (not rescaled), weak force, colour at M_Z
SM, LOW, SUSY = np.array([41 / 6, -19 / 6, -7]), np.array([2 / 3, 2, 2]), np.array([11., 1, -3])
PAIR = {"d": (2 / 3, 0, 1), "triplet of half charge": (1 / 6, 0, 1), "Higgs or L": (1, 1, 0), "single of charge 1/2": (1 / 2, 0, 0), "doublet of half charges": (0, 1, 0)}


def running(pairs_, ms, x, free=0., mf=3e3, down_=np.inf):
    """least miss of 1/alpha at M_Z with every mass fixed (free = 0) or anywhere between m_S (or its value / down_) and `free` times its value"""
    top = 5.27e17 * (4 * np.pi / x)**.5
    r = A0 - x * np.array([5 / 3, 1, 1]) - (SM * np.log(ms / MZ) + LOW * np.log(ms / mf) + SUSY * np.log(top / ms)) / 2 / np.pi
    S = np.array([PAIR[k] for k, _ in pairs_])
    m = np.array([q for _, q in pairs_])
    if not free:
        return np.abs(r - (S * np.log(top / np.clip(m, ms, top))[:, None]).sum(0) / 2 / np.pi)
    lo, hi = np.log(top / np.clip(free * m, ms, top)) / 2 / np.pi, np.log(top / np.clip(m / down_, ms, top)) / 2 / np.pi
    z = linprog(np.r_[np.zeros(len(m)), 1], A_ub=np.c_[np.vstack([S.T, -S.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*zip(lo, hi, strict=True), (0, None)])
    return z.fun


def pair_list(sd=0):
    """[(kind, GeV)] at the point for the draw sd of the coefficients, without the lightest Higgs pair (the one tuned to stay light); kept in CORE_TMP"""
    import os
    f = Path(os.environ.get("CORE_TMP", "/tmp")) / f"core_check70_pairs_{sd}.json"
    if not f.exists():
        out = masses(x="18", seed=str(sd)) | masses("12", "6", "18", "doublet", str(sd))
        f.write_text(json.dumps([(k, m[1]) for k, v in out.items() for m in v if m]))
    l = [tuple(q) for q in json.loads(f.read_text())]
    l.remove(("Higgs or L", min(q for k, q in l if k == "Higgs or L")))
    return l


def run(sd="0"):
    """miss = largest error of 1/alpha at M_Z"""
    global A0
    l, a = pair_list(int(sd)), A0.copy()
    for ms in (1e7, 1e8, 1e9):
        grid = np.arange(8, 30, .5)
        b = min((running(l, ms, x).max(), x) for x in grid)
        c = min((running(l, ms, x, 3.), x) for x in grid)
        F = next((f for f in (1, 10, 100, 1e3, 1e4, 1e5, 1e6, 3e6, 1e7, 3e7, 1e8) if min(running(l, ms, x, 3., down_=f) for x in grid) < .5), None)
        out = []
        for al in np.arange(.04, .60, .02):
            A0 = np.array([a[0], a[1], 1 / al])
            out.append((round(float(al), 2), min(running(l, ms, x, 3.) for x in grid[::2])))
        A0 = a
        ok = [q for q, z in out if z < .5]
        print("pairs", len(l), f"m_S {ms:.0e} | masses of the point: miss", round(b[0], 2), "at 1/alpha", b[1], "| within a factor 3, 10, 100 both ways", [round(min(running(l, ms, x, f, down_=f) for x in grid), 2) for f in (3., 10., 100.)], "| each mass free from m_S to 3 x its value: miss", round(c[0], 3), "at", c[1], "| masses must fall by up to a factor", F, "| strong coupling that the same freedom fits:", ok[0], "to", ok[-1], round(time.time() - T0, 1), "s", flush=True)


# ---------- light families ----------
HU, HD, QS, US = (60, 100, 182, 183), (17, 18, 212, 292), (220, 221, 270), (132, 140, 141)


def norms(v):
    """X of every value, a doublet counted once"""
    s = sorted({SPEC[i] for i in ON})
    return s, np.array([sum(abs(v[j])**2 for j in {i, MATE[i]}) for i in s])


def move(t, small=(110, 257, 289), ratio=1.):
    """D = F = 0 (to four fields) with X of the fields `small` equal to t times the stored one; the rest moves as little as possible.  F = 0: six doublets parallel; F186 fixes the angle of 164; F260 one ratio, kept as in the stored point"""
    v = point_values()
    s, X0 = norms(v)
    A = P.sum(0) / 36
    U = np.linalg.svd(np.c_[(P[s] / 36).T, A], full_matrices=False)
    U = U[0][:, U[1] > 1e-8].T
    E, b = U @ (P[s] / 36).T, -U @ A / 12
    at = {i: k for k, i in enumerate(s)}
    def r(x):
        return sum(c * x[at[SPEC[i]]] for i, c in ((46, 1), (121, 1), (267, 1), (103, -1), (106, -1), (128, -1)))
    fix = [at[i] for i in small]
    goal = np.log(X0)
    goal[fix] += np.log(np.broadcast_to(t, len(fix)))
    l = goal.copy()
    for w in (.3, .1, .03, .01, 1e-3, 1e-5):
        z = least_squares(lambda y, w=w: np.r_[E @ np.exp(y) - b, r(y) - r(np.log(X0)) - 2 * np.log(ratio), y[fix] - goal[fix], w * (y - goal)], l)
        l = z.x
    z = least_squares(lambda y: np.r_[E @ np.exp(y) - b, r(y) - r(np.log(X0)) - 2 * np.log(ratio), y[fix] - goal[fix]], l, xtol=1e-15, ftol=1e-15, gtol=1e-15)
    X, bad = np.exp(z.x), abs(z.fun).max()
    w = {}
    def two(i):
        return (i, MATE[i]) if UP[i] == 0 else (MATE[i], i)
    d = np.array([v[j] for j in two(267)])
    d = d / np.linalg.norm(d)
    for i, x in zip(s, X, strict=True):
        if not SG[i]:
            w[i] = v[i] / abs(v[i]) * x**.5
        elif i != 164:
            w.update(zip(two(i), d * x**.5, strict=True))
    n = X[at[164]]**.5
    c = (X[at[110]] * X[at[289]] / X[at[SPEC[267]]])**.5 / n                # |sine| of the angle between 164 and 267
    assert c <= 1, c
    w.update(zip(two(164), n * ((1 - c * c)**.5 * d + c * np.array([-d[1].conj(), d[0].conj()])), strict=True))
    return w, bad, dict(zip(s, X, strict=True))


class Up:
    """masses of the up quarks when one entry of the Higgs masses is tuned so that one pair stays light"""

    def __init__(self, x=19.5, top=5):
        M = self.M = Mono(ON, 3)
        self.f = sizes(x)[0]
        def pick(t, n):
            return families(t, allowed(t, M(t, n))[0])
        self.y = {(p, q, h): {n: pick((p, q, h), n) for n in range(top + 1)} for p, q, h in itertools.product(QS, US, HU)}
        self.m = {(p, h): {n: pick((p, h), n) for n in range(7)} for p, h in itertools.product(HD, HU)}

    def sum(self, t, terms_, v):
        return sum(self.f**n * value(t, fam, v)[0] for n, F in terms_[t].items() for fam in F)

    def __call__(self, v, seed, tune=(212, 60)):
        """(light Higgs in the basis HU, matrix of the up quarks)"""
        global SEED
        if seed != SEED:
            SEED = seed
            tensor.cache_clear()
        mu = np.array([[self.sum((p, h), self.m, v) for h in HU] for p in HD])
        i, j = HD.index(tune[0]), HU.index(tune[1])
        a, b = mu.copy(), mu.copy()
        a[i, j], b[i, j] = 0, 1
        a[i, j] = -np.linalg.det(a) / (np.linalg.det(b) - np.linalg.det(a))
        h = np.linalg.svd(a)[2][-1].conj()
        return h, np.array([[sum(h[k] * self.sum((p, q, c), self.y, v) for k, c in enumerate(HU)) for q in US] for p in QS])


def light():
    from scipy.optimize import fsolve
    v, U = point_values(), Up()
    print("terms of the up quarks to three values, by Higgs (values):")
    for h in HU:
        print("  ", h, {(p, q): [k for n in range(4) for k in U.y[p, q, h][n]] for p in QS for q in US if any(U.y[p, q, h][n] for n in range(4))})
    print("   Higgs masses to five values:", {(p, h): [(k, "cancels" if abs(value((p, h), k, v)[0]) < 1e-9 * value((p, h), k, v)[1] else "stays") for n in range(6) for k in U.m[p, h][n]][:3] for p in (212, 292) for h in (60, 100)})
    for tune in ((17, 60), (212, 60), (292, 60)):
        r = []
        for sd in range(8):
            h, m = U(v, sd, tune)
            s = np.linalg.svd(m)[1]
            r.append([abs(h[0])**2, abs(h[1])**2, *s, s[1] / s[0]])
        print("stored point, entry", tune, "tuned: median of 8 draws: weight of Higgs 60, 100; up masses; charm / top", np.round(np.median(r, 0), 3), "from", round(min(q[-1] for q in r), 2), "to", round(max(q[-1] for q in r), 2), flush=True)
    print("direction: size and phase of 110 (phase of 289 opposite, so F186 holds) until the block (220, 221) x (140, 141) has determinant zero; then X of 287 lowered too")

    def at(t, th, s287=1.):
        w, bad, X = move((np.clip(t, 1e-5, 1.2), s287), (110, 287))
        w[110] *= np.exp(1j * th)
        w[289] *= np.exp(-1j * th)
        return w, bad, X
    for sd in range(4):
        def g(y, sd=sd):
            d = np.linalg.det(U(at(np.exp(y[0]), y[1])[0], sd)[1][:2, 1:])
            return [d.real * 100, d.imag * 100]
        best = None
        for t0, th in itertools.product((-1., -2.5, -4.), (0., 1.5, 3., 4.5)):
            y, _, ok, _ = fsolve(g, [t0, th], full_output=True)
            if ok == 1 and np.hypot(*g(y)) < 1e-8 and -11 < y[0] < .1:
                best = y
                break
        if best is None:
            print("   draw", sd, "no root found from these starts", round(time.time() - T0, 1), "s")
            continue
        for s287 in (1., .1, .01):
            w, bad, X = at(np.exp(best[0]), best[1], s287)
            s = np.linalg.svd(U(w, sd)[1])[1]
            print("   draw", sd, "X110", round(X[110], 3), "X287", round(X[287], 3), "D and F to four fields", f"{bad:.0e}", "| up masses", [float(f"{q:.2g}") for q in s], "charm / top", float(f"{s[1] / s[0]:.2g}"), "| others from", round(min(X.values()), 3), "to", round(max(X.values()), 2), round(time.time() - T0, 1), "s", flush=True)


# ---------- the point ----------
def point():
    X, A = abs(V)**2, P.sum(0)
    S = {tuple(r) for r in ROOTS}
    print("D of the 22 commuting charges, largest component:", f"{abs(X @ P[ON] / 36 + A / 432).max():.0e}", "| pairs of values joined by one of the", len(ROOTS), "roots:", sum(tuple(P[i] - P[j]) in S for i in ON for j in ON), "| charges of the values under our forces:", int(abs(Q[ON]).max()))
    rk = np.linalg.matrix_rank(P[ON].astype(float))
    keep = np.array([r for r in ROOTS if not (abs(P[ON] @ G @ r) > 1e-9).any()])
    o8 = np.array([r for r in keep if not (abs(r @ G @ OUR.T) > 1e-9).any()])
    print("rank of the values", rk, "| forces left: dimension", len(keep) + 22 - rk, "= 12 of ours +", len(o8) + 4, "of SO(8) +", 22 - rk - 8, "| roots broken", len(ROOTS) - len(keep))
    u = np.linalg.svd(np.vstack([P[ON], OUR, Y[None], o8]) @ G)[2][-1]
    q = P @ G @ u
    q = np.round(q / abs(q)[abs(q) > 1e-9].min()).astype(int)
    half = np.array([(6 * (P[i] @ G @ Y) / 6 + Q[i, 2] / 2 - 2 / 3 * (Q[i, 0] - Q[i, 1])) % 1 for i in range(len(P))])
    half = abs(half - .5) < 1e-6
    print("extra commuting force: charges", dict(sorted(Counter(q.tolist()).items())), "| fields of free charge 1/2:", int(half.sum()), ", of them neutral under it:", int((half & (q == 0)).sum()), "| neutral fields of ours with charge:", sorted(set(np.flatnonzero((q != 0) & ~half).tolist())))
    print("    sums: q, q^3, q Y^2, q SO(8)^2:", int(q.sum()), int((q**3).sum()), round(float((q * (P @ G @ Y)**2).sum()), 6), round(float((q * ((P @ G @ o8.T)**2).sum(1)).sum()), 6), "| q Y:", round(float((q * (P @ G @ Y)).sum()), 6))
    e = [i for i in range(len(P)) if (abs(P[i] @ G @ o8.T) > 1e-9).any()]
    print("SO(8): charged components", len(e), "= three octets; b = 18 - 3 =", 15)


def force():
    M, v = Mono(ON, 3), point_values()
    print("F equations with two or three values, all 310 fields:")
    for x in range(len(P)):
        for n in (2, 3):
            y, z = live((x,), n, M, v)
            if y or z:
                print("   F of", name(x), "| values", [k for k, *_ in y + z], "| cancels inside the group (doublets parallel)" if not y else "| cancels between groups")
    s, X = norms(v)
    X = dict(zip(s, X, strict=True))
    c = (X[46] * X[121] * X[267] / (X[103] * X[106] * X[128]))**.5
    print("F260, F261: ratio of the two four-field coefficients that the stored values solve", c, "; 2^(1/3) =", 2**(1 / 3))
    for q in (.5, .8, 1.25, 2.):
        _, bad, Z = move(1., (257,), q)
        print("    ratio times", q, ": D and F still solved to", f"{bad:.0e}", "with every value on, least X", round(min(Z.values()), 3), "largest", round(max(Z.values()), 2))
    n = [abs(point_values()[i]) for i in (164, 165)], [abs(point_values()[i]) for i in (267, 268)]
    print("F186: |110 x 289| =", (X[110] * X[289])**.5, "; must lie between", abs(n[0][0] * n[1][1] - n[0][1] * n[1][0]), "and", n[0][0] * n[1][1] + n[0][1] * n[1][0])


def rules():
    N = np.flatnonzero((Q == 0).all(1)).tolist()
    M = Mono(N, 3)
    for n in (3, 4, 5, 6):
        c = Counter()
        for m in M((), n).tolist():
            c[why(m) or "allowed"] += 1
        print("terms of", n, "neutral fields with total charge zero:", dict(c), round(time.time() - T0, 1), "s", flush=True)


def proton(top="8"):
    M, v = Mono(ON, 4), point_values()
    def comp(*q):
        return np.flatnonzero((Q == q).all(1)).tolist()
    qu = [comp(*c, w, 1) for c in ((1, 0), (-1, 1), (0, -1)) for w in (1, -1)]
    ub = [comp(*c, 0, -4) for c in ((-1, 0), (1, -1), (0, 1))]
    db = [comp(*c, 0, 2) for c in ((-1, 0), (1, -1), (0, 1))]
    l, e = [comp(0, 0, w, -3) for w in (1, -1)], comp(0, 0, 0, 6)
    ops = {"u d d": (ub[0], db[1], db[2]), "Q L d": (qu[0], l[1], db[0]), "L L e": (l[0], l[1], e), "Q Q Q L": (qu[0], qu[2], qu[5], l[1]), "u u d e": (ub[0], ub[1], db[2], e)}
    even = {15, 16, 213, 291}                                            # the doublets that act as H_d; lower weak component
    even |= {i for i in l[0] if down(i) in even}
    for k, f in ops.items():
        best, kill, bad = defaultdict(list), Counter(), 0
        for t in itertools.product(*f):
            for n in range(int(top) + 1):
                y, z = live(t, n, M, v)
                kill["cancel"] += len(z)
                bad += len(y) * (k in ("Q L d", "L L e") and sum(i in even for i in t) % 2 == 0)
                for fam, x, _big in y:
                    best[n].append((round(float(x * sizes(18.)[0]**n), 5), tuple(map(name, t)), fam))
        print(k, "| terms by number of values", {n: len(b) for n, b in sorted(best.items())}, "| largest", {n: max(b) for n, b in sorted(best.items())}, dict(kill), "| terms that break lepton parity:", bad, round(time.time() - T0, 1), "s", flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
