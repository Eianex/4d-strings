# ruff: noqa: E501, E731, E741, B007, B023, B905
r"""core-review1, second part: every product the selection rules allow at the point A of core-fair1 on M1, with rules written again here  (report core-review1.md)

Imports nothing of core_fair1.py nor of the programs it uses.  Reads LABELS = L.pkl of task m1-joint (raw labels of the 132 multiplets: sectors, right charge, right momentum, weights,
labels reversed by the half turn), core_review1.py (this review) for the stored values and the table of W.
Rules of a product: sectors add to (0 mod 6, 0 mod 3); weights add to zero; right charge -(6,6,6) - 6 m with m >= 0; right momentum cancelled by m roots, tried one by one;
if no field is in an odd sector, the reversed labels cancel up to one sign per field; the hidden group SU(3) x SU(2) has an invariant with that component (null space of its generators).

control      : every non-zero coefficient of the table to four fields must be allowed, and every allowed neutral product must be in the table
four K       : equations F = 0 of the 128 neutral fields from the products to K fields: how many have one product, how many are independent, how many unknowns are left
classes      : sectors of the light matter and the Higgs pair by charge classes (all orders), parity
masses K     : lists the mass and Yukawa products to K values -> WORK/list.pkl
rank         : ranks and sizes from that list (coefficients drawn, one per hidden invariant)
hidden       : the equation of 87.1 to seven fields and which neutral field could absorb it
shift K      : the point solved again with the products to K fields;  EXTRA="124.0" lets that field have a value too (own WORK folder, run `four 8` and core_review1_rule.py neutral first)
Run: LABELS=... WORK=... python core_review1_terms.py <command>
"""
import itertools
import os
import pickle
import sys
import time
from collections import Counter, defaultdict
from functools import lru_cache
from math import factorial
from pathlib import Path

import core_review1 as c1
import numpy as np

LAB = pickle.loads(Path(os.environ.get("LABELS", "/tmp/m1-joint/L.pkl")).read_bytes())
WORK = Path(os.environ.get("WORK", "."))
MU, UR, G, SM = LAB["mult"], int(LAB["UR"]), np.rint(LAB["gram"]).astype(np.int64), np.array(LAB["sm"], np.int64)
TY = {(0, 1, 1, 1): "Q", (1, 0, 1, -1): "Qb", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 1, 0, -2): "db", (0, 0, 1, -3): "L", (0, 0, 1, 3): "H", (0, 0, 0, 6): "e", (0, 0, 0, -6): "eb", (0, 0, 0, 0): "1", (1, 1, 0, 0): "8", (0, 0, 2, 0): "W"}
C = [(i, h) for i, m in enumerate(MU) for h in range(len(m["high"]))]
AT = {c: j for j, c in enumerate(C)}
NAME = [f"{i}.{h}" for i, h in C]
TYPE = [TY[tuple(MU[i]["types"][h])] for i, h in C]
W = np.array([MU[i]["high"][h] for i, h in C], np.int64)
LS = np.array([[2 * (q @ G @ s) // (s @ G @ s) for s in SM] for q in W])
P = 6 * W - 2 * np.outer(2 * LS[:, 0] + LS[:, 1], SM[0]) - 2 * np.outer(LS[:, 0] + 2 * LS[:, 1], SM[1]) - 3 * np.outer(LS[:, 2], SM[2])
SEC = np.array([MU[i]["g"] for i, _ in C], np.int64)
RB = np.array([MU[i]["rB"] for i, _ in C], np.int64)
PR = np.array([MU[i]["PR"] for i, _ in C], np.int64)
NEU = [j for j, t in enumerate(TYPE) if t == "1"]
KEY = np.random.default_rng(77).integers(-2**61, 2**61, 22)
with np.errstate(over="ignore"):
    HASH = P @ KEY
# number of the state in the table of W (highest weight for charged fields); the three oscillator singlets share all labels, their states are combinations
STATE = defaultdict(list)
for n_, f_ in enumerate(c1.FL):
    STATE[(*f_["charge"], *f_["r"])].append(n_)
RAW = [STATE[(*W[j].tolist(), *(-RB[j]).tolist())] for j in range(len(C))]
ON_RAW, VAL = c1.values()
ON = [next(j for j in NEU if RAW[j] == [r]) for r in ON_RAW]
X = np.array([complex(v) for v in VAL])
SCALE = 1.12 * 2.235260532105804
for n_ in os.environ.get("EXTRA", "").split():             # further neutral fields allowed a value; they start at 0.02
    ON.append(NAME.index(n_))
    ON_RAW.append(RAW[ON[-1]][0])
    VAL.append(c1.mp.mpc(0.02))
    X = np.r_[X, 0.02]


@lru_cache(None)
def turns(m, a, b):
    """(n1, n2, n3), sum m, with n1 + n2 - 2 n3 = a (planes 1, 2)  or  (n1 - n3, n2 - n3) = (a, b) (plane 3, b not None)"""
    return [(n1, n2, m - n1 - n2) for n1 in range(m + 1) for n2 in range(m + 1 - n1)
            if (b is None and n1 + n2 - 2 * (m - n1 - n2) == a) or (b is not None and (n1 - (m - n1 - n2), n2 - (m - n1 - n2)) == (a, b))]


def right(f):
    f = list(f)
    if SEC[f, 0].sum() % 6 or SEC[f, 1].sum() % 3:
        return None
    m = -RB[f].sum(0) - 6
    if (m < 0).any() or (m % 6).any():
        return None
    m, x, out = m // 6, PR[f].sum(0), []
    for i in (0, 1):
        s = int(x[2 * i] + x[2 * i + 1])
        t = turns(int(m[i]), s // UR, None) if s % UR == 0 else []
        if not t:
            return None
        out.append({n1 - n2 for n1, n2, _ in t})
    if (x[4:] % UR).any() or not turns(int(m[2]), -int(x[4]) // UR, -int(x[5]) // UR):
        return None
    return out


def signs(f, diff):
    """only without odd sectors: reversed labels, one sign per field, cancel outside the two turned planes and there against n1 - n2"""
    if any(SEC[j, 0] % 2 for j in f):
        return True
    ch, ne = [j for j in f if TYPE[j] != "1"], [j for j in f if TYPE[j] == "1"]
    opts = [[[tuple(o) for o in MU[C[j][0]]["odd"][C[j][1]]]] for j in ne]
    for j in ch:
        i, w = C[j][0], W[j]
        lo = [tuple((w - a * SM[0] - b * SM[1] - c * SM[2]).tolist()) for a in range(3) for b in range(3) for c in range(3)]
        every = MU[i]["odd of every weight"]
        opts.append([(z, [tuple(o) for o in every[z]]) for z in lo if z in every])
    goal = -W[ne].sum(0) if ne else np.zeros(22, int)
    for pick in itertools.product(*opts[len(ne):]):
        if ch and (np.sum([z for z, _ in pick], 0) != goal).any():
            continue
        lab = [o for o in [*(q[0] for q in opts[:len(ne)]), *(o for _, o in pick)] if any(map(any, o))]
        s = {(0,) * 28}
        for o in lab:
            s = {tuple(a + e * b for a, b in zip(p, v, strict=True)) for p in s for v in o for e in (1, -1)}
        for p in s:
            if not any(p[:22]) and not any(p[26:]) and all(p[22 + 2 * k] == -p[23 + 2 * k] and p[22 + 2 * k] % (UR // 2) == 0 and p[22 + 2 * k] // (UR // 2) in diff[k] for k in (0, 1)):
                return True
    return False


# ------------------------------------------------ hidden invariants, from the generators stored with the table of W
def generators():
    out = []
    back = {r[0]: j for j, r in enumerate(RAW) if len(r) == 1}
    for root, g in c1.Q4["generators"]:
        if any(root[6:]):
            continue
        z = defaultdict(list)
        for a, b, v, _ in g:
            if a in back and b in back:
                z[back[b]].append((back[a], v))
        out.append(z)
    return out


GEN = generators()
HID = {j for z in GEN for j in z} | {a for z in GEN for v in z.values() for a, _ in v}
DIM = [len(m["high"]) for m in MU]


@lru_cache(None)
def invariants(legs, rest):
    """legs: multiplets of the charged fields in order; rest: sorted multiplets of the values; -> {component monomial: row}, basis of invariants"""
    sets = [[(AT[i, h],) for h in range(DIM[i])] for i in legs]
    for i, n in sorted(Counter(rest).items()):
        sets.append(list(itertools.combinations_with_replacement([AT[i, h] for h in range(DIM[i])], n)))
    big = [s for s in sets if len(s) > 1]
    fixed = P[[s[0][0] for s in sets if len(s) == 1 for _ in range(len(s[0]))]][:, :6]
    if len(big) == 0:
        return {(): 0}, np.ones((1, 1))
    # weight under the hidden roots only
    R = np.array([r for r, _ in c1.Q4["generators"] if not any(r[6:])])[:3]
    wt = lambda js: tuple(int(v) for v in (W[list(js)] @ G @ R.T).sum(0) // 432)
    part = {(): (0, 0, 0)}
    for s in big:
        part = {(*m, z): tuple(a + b for a, b in zip(w, wt(z), strict=True)) for m, w in part.items() for z in s}
    del fixed
    mono = {m: k for k, m in enumerate(m for m, w in part.items() if not any(w))}
    if not mono:
        return {}, np.zeros((0, 0))
    a = np.zeros((len(mono), len(mono)))
    for g in GEN:
        rows = defaultdict(lambda: defaultdict(float))
        for m, k in mono.items():
            for q, z in enumerate(m):
                for j in set(z):
                    for t, v in g.get(j, ()):              # derivation on the polynomial
                        y = list(z)
                        y.remove(j)
                        rows[(*m[:q], tuple(sorted((*y, t))), *m[q + 1:])][k] += v * z.count(j)
        for r in rows.values():
            k, y = np.array(list(r)), np.array(list(r.values()))
            a[np.ix_(k, k)] += np.outer(y, y)
    s, v = np.linalg.eigh(a)
    assert not ((s > 1e-9) & (s < 1e-6)).any()
    return mono, v[:, s < 1e-9]


def tensor(f, nl):
    """row of the product f (first nl fields are charged legs) in the invariants of its content"""
    legs, rest = tuple(C[j][0] for j in f[:nl]), tuple(sorted(C[j][0] for j in f[nl:]))
    mono, b = invariants(legs, rest)
    cnt = defaultdict(list)
    for j in f[nl:]:
        cnt[C[j][0]].append(j)
    m = tuple(z for z in [*((j,) for j in f[:nl]), *(tuple(sorted(cnt[i])) for i in sorted(cnt))] if DIM[C[z[0]][0]] > 1)
    return b[mono[m]] if m in mono else np.zeros(b.shape[1])


SEEN = {}


def allowed(f, nl):
    f = tuple(int(j) for j in f)
    k = (f[:nl], tuple(sorted(f[nl:])))
    if k not in SEEN:
        d = right(f)
        SEEN[k] = d is not None and signs(f, d) and bool(abs(tensor(f, nl)).max(initial=0) > 1e-9)
    return SEEN[k]


# ------------------------------------------------ all products of k values with given fields
@lru_cache(None)
def table(k):
    n = len(ON)
    t = np.fromiter(itertools.chain.from_iterable(itertools.combinations_with_replacement(range(n), k)), np.int8, count=-1).reshape(-1, k) if k else np.zeros((1, 0), np.int8)
    with np.errstate(over="ignore"):
        h = HASH[ON][t].sum(1) if k else np.zeros(1, np.int64)
    o = np.argsort(h, kind="stable")
    return h[o], t[o]


def products(f, k):
    a = (k + 1) // 2
    (h, t), (hb, tb) = table(a), table(k - a)
    out, v = [], np.array(ON)
    with np.errstate(over="ignore"):
        z = -HASH[list(f)].sum() - hb
    lo, hi = np.searchsorted(h, z), np.searchsorted(h, z, "right")
    n = hi - lo
    i = np.repeat(np.arange(len(z)), n)
    if not len(i):
        return out
    x, y = tb[i], t[np.arange(len(i)) - np.repeat(np.cumsum(n) - n, n) + np.repeat(lo, n)]
    if k > a:
        ok = x[:, -1] <= y[:, 0]
        x, y = x[ok], y[ok]
    r = np.c_[x, y]
    m = -(RB[list(f)].sum(0) + RB[v[r]].sum(1)) - 6
    s = SEC[list(f)].sum(0) + SEC[v[r]].sum(1)
    r = r[(m >= 0).all(1) & (m % 6 == 0).all(1) & (s[:, 0] % 6 == 0) & (s[:, 1] % 3 == 0)]
    return [tuple(int(q) for q in w) for w in r if not (P[list(f)].sum(0) + P[v[w]].sum(0)).any() and allowed([*f, *v[w]], len(f) if TYPE[f[0]] != "1" else 0)]


def control():
    t0, own = time.time(), {(r[0]): j for j, r in enumerate(RAW) if len(r) == 1 and TYPE[j] == "1"}
    osc = {n for r in RAW for n in r if len(r) > 1}
    good = bad = 0
    lst = set()
    for t, x, _ in c1.TERMS:
        if all(i in own for i in t) and abs(x) > 1e-6:
            f = [own[i] for i in t]
            lst.add(tuple(sorted(f)))
            good, bad = good + allowed(f, 0), bad + (not allowed(f, 0))
    print("non-zero neutral coefficients to four fields: allowed", good, "forbidden by my rules", bad)
    n3 = [f for f in itertools.combinations_with_replacement(NEU, 2)]
    idx = defaultdict(list)
    for j in NEU:
        idx[int(HASH[j])].append(j)
    more, extra = Counter(), []
    with np.errstate(over="ignore"):
        for k in (3, 4):
            H = HASH[np.array(n3)].sum(1) if k == 3 else None
            it = zip(n3, H, strict=True) if k == 3 else ((f, HASH[list(f)].sum()) for f in itertools.combinations_with_replacement(NEU, 3))
            for f, h in it:
                for j in idx.get(int(-h), ()):
                    if j >= f[-1] and allowed([*f, j], 0):
                        w = tuple(sorted([*f, j]))
                        o = any(len(RAW[q]) > 1 for q in w)
                        more[k, "with an oscillator singlet" if o else "in the table" if w in lst else "computed and zero, or absent"] += 1
                        if not o and w not in lst:
                            extra.append(w)
    tab = {tuple(sorted(t)): x for t, x, _ in c1.TERMS}
    print("allowed by my rules", dict(more), "| of the extra ones, listed in the table with value zero", sum(tuple(sorted(RAW[j][0] for j in w)) in tab for w in extra), "| oscillator states in the table", len(osc), round(time.time() - t0), "s")


def four(K):
    """F of every neutral field on the 37 values, product by product"""
    t0, K, tab = time.time(), int(K), {tuple(sorted(t)): x for t, x, _ in c1.TERMS}
    rng, eq, seen = np.random.default_rng(5), defaultdict(list), {}
    lead = {r: a for r, a in ((r, None) for r in ())}
    del lead
    wpure = Counter()
    for k in range(3, K + 1):
        for f in [None, *[j for j in NEU if j not in ON]]:
            for r in (products([f], k - 1) if f is not None else pure(k)):
                g = [*([f] if f is not None else []), *(ON[i] for i in r)]
                c, raw = None, [RAW[j] for j in g]
                if k <= 4 and all(len(q) == 1 for q in raw):
                    key = tuple(sorted(q[0] for q in raw))
                    c = tab.get(key, 0.) * (1.12 if k == 4 else 1) / np.prod([factorial(v) for v in Counter(key).values()])
                    if abs(c) < 1e-6:
                        continue
                else:
                    ids = tuple(sorted(C[j][0] for j in g))
                    v = tensor(g, 0)
                    a = seen.setdefault(ids, (rng.normal(size=len(v)) + 1j * rng.normal(size=len(v))))
                    c = v @ a * SCALE**(k - 3)
                e = np.bincount(r, minlength=len(ON))
                if f is None:
                    wpure[k] += 1
                    for i in set(r):
                        q = e.copy()
                        q[i] -= 1
                        eq[ON[i]].append((k, c * e[i], q))
                else:
                    eq[f].append((k, c, e))
        z = [j for j in eq]
        J, n1 = [], 0
        for j in z:
            w = np.array([c * np.prod(X**e) for _, c, e in eq[j]])
            J.append((w[:, None] * np.array([e for *_, e in eq[j]])).sum(0) / abs(w).sum())
            n1 += len(eq[j]) == 1
        s = np.linalg.svd(np.array(J), compute_uv=False) if J else np.zeros(1)
        print(f"to {k} fields: equations {len(z)} (fields on: {sum(j in ON for j in z)}), with one product {n1}, independent {int((s > 1e-7 * s[0]).sum())} | products with every field on, all orders so far {dict(wpure)} | names of new", [NAME[j] for j in z][:40] if k == 4 else "", round(time.time() - t0), "s", flush=True)
    (WORK / "four.pkl").write_bytes(pickle.dumps(dict(eq)))
    M = c1.moved(dict(zip(ON_RAW, VAL, strict=True)))
    print("unknowns: 37 values -", np.linalg.matrix_rank(M, tol=1e-9), "removed by the broken generators (complex)")


def pure(k):
    """products of k values with every field on, each once"""
    out = set()
    for i, j in enumerate(ON):
        for r in products([j], k - 1):
            out.add(tuple(sorted([i, *r])))
    return sorted(out)


def eight():
    """the products with every field on, their exponents, and the balance the on-field equations ask"""
    p = pure(8)
    n = np.array([np.bincount(r, minlength=len(ON)) for r in p])
    print("products of eight values, every field on:", [" ".join(NAME[ON[i]] for i in r) for r in p])
    print("exponent vectors", len(n), "rank", c1.rank(n), "=> F = 0 of the fields on, with these products alone,", "forces them all to vanish" if c1.rank(n) == len(n) else "leaves a balance")
    m = np.array([np.prod(X[list(r)]) for r in p])
    print("size of each product of values", [f"{z:.1e}" for z in abs(m)], "| times (GST LAM)^5, the size of the drawn coefficients", [f"{z:.1e}" for z in abs(m) * SCALE**5])
    v = np.sort(abs(X))[::-1]
    print("GST LAM |value|, the factor per extra field in the law of the draws: largest", np.round(v[:8] * SCALE, 2), "| values above 1:", int((v * SCALE > 1).sum()), "above 1/2:", int((v * SCALE > .5).sum()))
    c3 = np.median([abs(x) for _, x, d in c1.TERMS if d == 3 and abs(x) > 1e-6])
    c4 = np.median([abs(x) * 1.12 for _, x, d in c1.TERMS if d == 4 and abs(x) > 1e-6])
    print("median |coefficient|, exact: three fields", round(float(c3), 2), "four", round(float(c4), 2))


def flat():
    """directions left, on the 37 values and in the whole space of the neutral states, W to four fields exact"""
    x = np.zeros(272, complex)
    x[ON_RAW] = X
    H, F = np.zeros((272, 272), complex), np.zeros(272, complex)
    for t, c, d in c1.TERMS:
        k = c * (1.12 if d == 4 else 1) / np.prod([factorial(v) for v in Counter(t).values()])
        for a, i in enumerate(t):
            F[i] += k * np.prod(x[[q for b, q in enumerate(t) if b != a]])
            for b, j in enumerate(t):
                if a != b:
                    H[i, j] += k * np.prod(x[[q for e, q in enumerate(t) if e not in (a, b)]])
    neu = sorted({r for j in NEU for r in RAW[j]})
    T = c1.moved(dict(zip(ON_RAW, VAL, strict=True)))
    s = np.linalg.svd(H[np.ix_(neu, neu)], compute_uv=False)
    k, g = int((s > 1e-9 * s[0]).sum()), int(np.linalg.matrix_rank(T, tol=1e-9))
    print("largest |F|", f"{abs(F).max():.1e}", "| W'' T x (must vanish)", f"{abs(H @ T.T).max():.1e}")
    print("neutral states", len(neu), "(3 of them belong to the octet and the triplet of the weak force)", "| rank of W''", k, "gap", f"{s[k - 1]:.1e} {s[k]:.1e}", "| taken by the broken forces", g, "| massless to four fields, complex, these 3 not counted", len(neu) - 3 - k - g)
    J = H[:, ON_RAW]
    off = np.setdiff1d(np.arange(272), ON_RAW)
    gs = int(np.linalg.matrix_rank(T[[a for a in range(len(T)) if abs(T[a][off]).max() < 1e-9]], tol=1e-9))
    z, D = x[ON_RAW], []
    A = [np.diag(c1.Q[ON_RAW, a] / 432) for a in range(22)]
    at = {r: i for i, r in enumerate(ON_RAW)}
    for _, gen in c1.Q4["generators"]:
        M = np.zeros((37, 37))
        for e in gen:
            if e[0] in at and e[1] in at:
                M[at[e[0]], at[e[1]]] += e[2]
        A.append(M)
    for M in A:                                           # z* M z, varied in Re z and Im z
        l, r = z.conj() @ M, M @ z
        v = np.r_[l + r, 1j * (l - r)]
        D += [v.real, v.imag]
    D, Fr = np.array(D), np.block([[J.real, -J.imag], [J.imag, J.real]])
    rk = lambda m: int(np.linalg.matrix_rank(m, tol=1e-9))
    print("on the 37 values: 74 real numbers, conditions", rk(np.r_[Fr, D]), f"(F {rk(Fr)}, D {rk(D)}) | phases of the forces that stay on the 37 values", gs, "| free real directions inside the 37 values", 74 - rk(np.r_[Fr, D]) - gs)


BLOCK = {"Q": ("Qb", "Q"), "d": ("db", "d"), "e": ("eb", "e"), "L": ("H", "L"), "8": ("8", "8"), "W": ("W", "W"), "yu": ("Q", "u", "H"), "yd": ("Q", "d", "L"), "ye": ("L", "e", "L")}
OF = {t: [j for j, z in enumerate(TYPE) if z == t] for t in set(TYPE)}


def echelon(rows):
    """integer row echelon form"""
    rows, out = [[int(x) for x in r] for r in rows], []
    for c in range(len(rows[0])):
        live = [r for r in rows if r[c]]
        rest = [r for r in rows if not r[c]]
        while len(live) > 1:
            live.sort(key=lambda r: abs(r[c]))
            p = live[0]
            new = [[a - r[c] // p[c] * b for a, b in zip(r, p, strict=True)] for r in live[1:]]
            rest += [r for r in new if not r[c] and any(r)]
            live = [p, *[r for r in new if r[c]]]
        if live:
            out.append((c, live[0]))
        rows = rest
    return out


LINE = np.c_[P // np.gcd.reduce(P.ravel()), SEC, RB, PR[:, 0] + PR[:, 1], PR[:, 2] + PR[:, 3], PR[:, 4:]]
GOAL = np.array([0] * 24 + [-6] * 3 + [0] * 4)
MODS = [6, 3, 6, 6, 6, UR, UR, UR, UR]


@lru_cache(None)
def lattice():
    return echelon([*LINE[ON].tolist(), *[[m if i == 22 + k else 0 for i in range(31)] for k, m in enumerate(MODS)]])


def reduced(v):
    """class of a charge vector modulo the values that are on: equal classes, equal tuples"""
    v = [int(x) for x in v]
    for c, p in lattice():
        f = v[c] // p[c]
        v = [a - f * b for a, b in zip(v, p, strict=True)]
    return tuple(v)


@lru_cache(None)
def entries(b):
    g = reduced(GOAL)
    return [f for f in itertools.product(*[OF[t] for t in BLOCK[b]]) if not (b == "ye" and f[0] >= f[2]) and reduced(LINE[list(f)].sum(0)) == g]


def classes():
    """what is allowed to every order, by classes; the light doublets, the parity and the number of conditions for a light Higgs pair"""
    g = reduced(GOAL)
    print("class of W is trivial (no R symmetry left):", g == reduced(0 * GOAL), "| classes of the 128 neutral fields", len({reduced(LINE[j]) for j in NEU}), "| of the zero class", sum(reduced(LINE[j]) == reduced(0 * GOAL) for j in NEU))
    for t in ("Q", "Qb", "u", "d", "db", "e", "eb", "L", "H", "8", "W"):
        c = defaultdict(list)
        for j in OF[t]:
            c[reduced(LINE[j])].append(NAME[j])
        print("  ", t, [v for v in c.values()])
    odd = lambda j: reduced(LINE[j]) != reduced(0 * GOAL)
    print("   entries allowed to every order", {b: (len(entries(b)), "of", int(np.prod([len(OF[t]) for t in ty]))) for b, ty in BLOCK.items()})
    hd = {f[1] for f in entries("L")}
    del odd, hd
    for name, ty in (("u d d", "udd"), ("Q d L", "QdL"), ("L L e", "LLe"), ("Q Q Q L", "QQQL"), ("u u d e", "uude")):
        print("  ", name, "allowed for some fields, all pairs heavy and light together:", sum(reduced(LINE[list(f)].sum(0)) == g for f in itertools.product(*[OF[t] for t in ty])))


def masses(K, secs=50):
    """every mass term and Yukawa coupling to K values, resumable by number of values"""
    fn, t0 = WORK / "list.pkl", time.time()
    done = pickle.loads(fn.read_bytes()) if fn.exists() else {}
    for k in range(int(K) + 1):
        for b in BLOCK:
            if (b, k) in done:
                continue
            out = []
            for f in entries(b):
                out += [(f, r) for r in products(f, k)]
            done[b, k] = out
            fn.write_bytes(pickle.dumps(done))
            if time.time() - t0 > float(secs):
                print("stopped at", b, k)
                return
        print(k, "values", {b: len(done[b, k]) for b in BLOCK}, round(time.time() - t0), "s", flush=True)


LIGHT = {"d": ("21.0", "30.0", "55.0", "66.0", "81.0", "96.0", "127.0"), "L": ("5.0", "15.0", "39.0", "43.0", "82.0", "128.0"), "Q": ("34.0", "41.0", "126.0"), "u": ("36.0", "42.0", "98.0"), "e": ("8.0", "38.0", "45.0", "99.0", "114.0")}
HD, HU, HB = ("39.1", "53.0", "103.0"), None, ("14.0", "37.0", "51.0")


def parity():
    """what the class of order 2 forbids among the fields of the light families, to every order"""
    g, o = reduced(GOAL), {k: [NAME.index(n) for n in v] for k, v in LIGHT.items()}
    ok = lambda *t: sum(reduced(LINE[list(f)].sum(0)) == g for f in itertools.product(*[o[x] for x in t]))
    print("light families, allowed products to every order: u d d", ok("u", "d", "d"), "| Q d L", ok("Q", "d", "L"), "| L L e", ok("L", "L", "e"), "| Q Q Q L", ok("Q", "Q", "Q", "L"), "| u u d e", ok("u", "u", "d", "e"))
    for t in ("14.0", "78.0"):
        h = NAME.index(t)
        print("   with H", t, ": L H", sum(reduced(LINE[[h, l]].sum(0)) == g for l in o["L"]), "of 6 | Q u H", sum(reduced(LINE[[h, q, u]].sum(0)) == g for q in o["Q"] for u in o["u"]), "of 9 | with the three other L", sum(reduced(LINE[[h, NAME.index(l)]].sum(0)) == g for l in HD), "of 3")


TABLE = {tuple(sorted(t)): (x, d) for t, x, d in c1.TERMS if abs(x) > 1e-6}


@lru_cache(None)
def colours(b):
    """one choice of colour and weak states of the legs (steps down from the highest state) whose Standard Model charges cancel"""
    leg = [next(j for j in OF[t]) for t in BLOCK[b]]
    for z in itertools.product(*[[(x, y, w) for x in range(3) for y in range(3) for w in range(3)] for _ in leg]):
        if z[0] == (0, 0, 0) and not (LS[leg].sum(0) - sum(np.array([[2 * s @ G @ t // (t @ G @ t) for t in SM] for s in SM]).T @ np.array(q) for q in z)).any() \
                and all(STATE.get((*(W[j] - q[0] * SM[0] - q[1] * SM[1] - q[2] * SM[2]).tolist(), *(-RB[j]).tolist())) for j, q in zip(leg, z, strict=True)):
            return z
    return None


def exact(b, f, p):
    """number of the table for a product with at most four fields, in fixed colour and weak states"""
    rest = [ON_RAW[i] for i in p]
    ids = [STATE.get((*(W[j] - q[0] * SM[0] - q[1] * SM[1] - q[2] * SM[2]).tolist(), *(-RB[j]).tolist()), []) for j, q in zip(f, colours(b), strict=True)]
    for w in itertools.product(*ids):
        k = tuple(sorted([*w, *rest]))
        if k in TABLE:
            x, d = TABLE[k]
            return x * (1.12 if d == 4 else 1) / np.prod([factorial(v) for v in Counter(rest).values()])
    return 0.


def matrices(seed, keep, xs, top=99):
    """every block with drawn coefficients (one per hidden invariant); keep(term, verdict) selects the products; xs the 37 values"""
    lst = pickle.loads((WORK / "list.pkl").read_bytes())
    rule = c1.json.loads((c1.HERE / "core_review1.json").read_text())["rule"]
    out, draws = {}, {}
    for b, ty in BLOCK.items():
        M = np.zeros([len(OF[t]) for t in ty], complex)
        low = np.full(M.shape, 99)
        for k in range(min(top, 11) + 1):
            for f, p in lst.get((b, k), ()):
                key = f"{b} {' '.join(NAME[j] for j in f)} | {' '.join(NAME[ON[i]] for i in p)}"
                if not keep(k, rule.get(key, "not looked at")):
                    continue
                if len(f) + k <= 4:
                    c = exact(b, f, p)
                else:
                    g = [*f, *(ON[i] for i in p)]
                    ids = (tuple(C[j][0] for j in f), tuple(sorted(C[j][0] for j in g[len(f):])))
                    v = tensor(g, len(f))
                    if ids not in draws:
                        r = np.random.default_rng([seed, *ids[0], *ids[1]])
                        a = r.normal(size=len(v)) + 1j * r.normal(size=len(v))
                        draws[ids] = a / np.linalg.norm(a) * SCALE**(len(g) - 3) / np.prod([factorial(q) for q in Counter(ids[1]).values()])
                    c = v @ draws[ids] / abs(invariants(*ids)[1]).max()
                i = tuple(OF[t].index(j) for t, j in zip(ty, f, strict=True))
                M[i] += c * np.prod(xs[list(p)])
                low[i] = min(low[i], k)
                if b == "ye":
                    M[i[::-1]] -= c * np.prod(xs[list(p)])
                    low[i[::-1]] = min(low[i[::-1]], k)
        out[b] = M, low
    return out


def light(M):
    """light families and Yukawa matrices; the Higgs pair is the null vector of its 3 x 3 block after ONE entry is tuned"""
    names = lambda t: [NAME[j] for j in OF[t]]
    iu, idn = [names("H").index(n) for n in HB], [names("L").index(n) for n in HD]
    il, ih = [names("L").index(n) for n in LIGHT["L"]], [k for k, n in enumerate(names("H")) if n not in HB]
    B = M["L"][0][np.ix_(iu, idn)].copy()
    s0 = np.linalg.svd(B, compute_uv=False)
    u, s, w = np.linalg.svd(B)
    null = lambda m: np.linalg.svd(m)[2][len(m):].conj().T
    U = {"Q": null(M["Q"][0]), "d": null(M["d"][0]), "e": null(M["e"][0]), "L": null(M["L"][0][np.ix_(ih, il)])}
    hu, hd = np.zeros(len(names("H")), complex), np.zeros(len(names("L")), complex)
    hu[iu], hd[idn] = u[:, -1].conj(), w[-1].conj()
    yu = U["Q"].T @ np.einsum("quh,h->qu", M["yu"][0], hu)
    yd = U["Q"].T @ np.einsum("qdl,l->qd", M["yd"][0], hd) @ U["d"]
    ye = U["L"].T @ np.einsum("lek,k->le", M["ye"][0], hd)[il] @ U["e"]
    return {"H pairs": s0, "Q": M["Q"][0], "d": M["d"][0], "e": M["e"][0], "L": M["L"][0][np.ix_(ih, il)], "8": M["8"][0], "W": M["W"][0], "up": yu, "down": yd, "lepton": ye}


def sv(m):
    """singular values with relative accuracy: 60 digits"""
    import mpmath as mp
    mp.mp.dps = 60
    m = np.atleast_2d(m)
    if m.shape[0] > m.shape[1]:
        m = m.T
    return sorted((float(x) for x in mp.svd_c(mp.matrix(m.tolist()), compute_uv=False)), reverse=True)


KEEPS = {"all allowed products to eleven values, exact zeros out": lambda k, v: "zero" not in v or "not zero" in v,
         "without the undecided ones (more than two twist fields)": lambda k, v: v in ("computed, not zero", "free"),
         "only the products computed exactly": lambda k, v: v == "computed, not zero"}


def rank(draws=4):
    for name, keep in KEEPS.items():
        print("*", name)
        R = []
        for s in range(int(draws)):
            L = light(matrices(s, keep, X))
            R.append({k: (v if k == "H pairs" else sv(v)) for k, v in L.items()})
        for k in R[0]:
            a = np.array([r[k] for r in R])
            print("   ", k, "|", "  ".join(f"{x:.0e}..{y:.0e}" for x, y in zip(a.min(0), a.max(0), strict=True)))


def orders(seed=0, tune=None):
    """TUNE = "i j": that entry of the 3 x 3 block (14, 37, 51) x (39.1, 53, 103) takes the value that makes the determinant zero; without it the nearest block with zero determinant.
    number of values each mass costs: all values scaled by a common small number, slope of log mass, 80 digits (no matching algorithm)"""
    import mpmath as mp
    mp.mp.dps = 90
    lst = pickle.loads((WORK / "list.pkl").read_bytes())
    rule = c1.json.loads((c1.HERE / "core_review1.json").read_text())["rule"]
    rng = np.random.default_rng(int(seed))
    co, nm = {}, lambda t: [NAME[j] for j in OF[t]]
    for (b, _), v in lst.items():
        for f, p in v:
            z = rule.get(f"{b} {' '.join(NAME[j] for j in f)} | {' '.join(NAME[ON[i]] for i in p)}", "")
            if "zero" in z and "not zero" not in z:
                continue
            g = [*f, *(ON[i] for i in p)]
            ids = (tuple(C[j][0] for j in f), tuple(sorted(C[j][0] for j in g[len(f):])))
            t = tensor(g, len(f))
            a = np.random.default_rng([int(seed), *ids[0], *ids[1]]).normal(size=(2, len(t)))
            co.setdefault((b, *[OF[x].index(j) for x, j in zip(BLOCK[b], f, strict=True)]), []).append((complex(t @ (a[0] + 1j * a[1])), p))
    x0 = [mp.mpf(float(v)) for v in rng.uniform(.5, 2, len(ON))]
    iu, idn = [nm("H").index(n) for n in HB], [nm("L").index(n) for n in HD]
    il, ih = [nm("L").index(n) for n in LIGHT["L"]], [k for k, n in enumerate(nm("H")) if n not in HB]

    def run(eps):
        val = {k: mp.fsum(mp.mpc(c) * mp.fprod(x0[i] * eps for i in p) for c, p in v) for k, v in co.items()}
        mat = lambda b, a, c: mp.matrix([[val.get((b, i, j), mp.mpc(0)) for j in c] for i in a])
        null = lambda m: (lambda w: [[mp.conj(w[r, k]) for k in range(w.cols)] for r in range(m.rows, w.rows)])(mp.svd_c(m, full_matrices=True)[2])
        S = lambda m: sorted((mp.fabs(s) for s in mp.svd_c(m if m.rows <= m.cols else m.T, compute_uv=False)), reverse=True)
        n = lambda t: range(len(OF[t]))
        B = mat("L", iu, idn)
        if tune:
            i, j = map(int, tune.split())
            B[i, j] = 0
            r, c = [k for k in range(3) if k != i], [k for k in range(3) if k != j]
            cof = (B[r[0], c[0]] * B[r[1], c[1]] - B[r[0], c[1]] * B[r[1], c[0]]) * (-1)**(i + j)
            B[i, j] = -mp.det(B) / cof
        u, s, w = mp.svd_c(B)
        hu, hd = [mp.conj(u[k, 2]) for k in range(3)], [mp.conj(w[2, k]) for k in range(3)]
        Q, D, E, L = null(mat("Q", n("Qb"), n("Q"))), null(mat("d", n("db"), n("d"))), null(mat("e", n("eb"), n("e"))), null(mat("L", ih, il))
        get = lambda k: val.get(k, None)
        sy = lambda i, e, h: (get(("ye", i, e, h)) or 0) - (get(("ye", h, e, i)) or 0)
        yu = mp.matrix([[mp.fsum(q[a] * hu[h] * (get(("yu", a, c, iu[h])) or 0) for a in n("Q") for h in range(3)) for c in n("u")] for q in Q])
        yd = mp.matrix([[mp.fsum(q[a] * hd[h] * d[c] * (get(("yd", a, c, idn[h])) or 0) for a in n("Q") for c in n("d") for h in range(3)) for d in D] for q in Q])
        ye = mp.matrix([[mp.fsum(z[a] * hd[h] * e[c] * sy(il[a], c, idn[h]) for a in range(6) for c in n("e") for h in range(3)) for e in E] for z in L])
        return {"H pairs": s, "Q": S(mat("Q", n("Qb"), n("Q"))), "d": S(mat("d", n("db"), n("d"))), "e": S(mat("e", n("eb"), n("e"))), "L": S(mat("L", ih, il)), "8": S(mat("8", [0], [0])), "W": S(mat("W", [0], [0])), "up": S(yu), "down": S(yd), "lepton": S(ye)}

    low = {k: min(len(p) for _, p in v) for k, v in co.items()}
    print("least number of values in the block (14, 37, 51) x (39.1, 53, 103):", [[low.get(("L", i, j)) for j in idn] for i in iu], "| tuned entry", tune)
    a, b = run(mp.mpf(10)**-5), run(mp.mpf(10)**-6)
    for k in a:
        print("   ", k, [round(float(mp.log10(p / q)), 2) if q and p else None for p, q in zip(a[k], b[k], strict=True)])


def cheap():
    """the shortest products of each kind and what the zero rule says of them"""
    lst = pickle.loads((WORK / "list.pkl").read_bytes())
    rule = c1.json.loads((c1.HERE / "core_review1.json").read_text())["rule"]
    for b in ("yu", "yd", "ye", "L", "8", "W"):
        print(b)
        n = 0
        for k in range(8):
            for f, p in lst[b, k]:
                q = f"{b} {' '.join(NAME[j] for j in f)} | {' '.join(NAME[ON[i]] for i in p)}"
                if n < (26 if b == "yu" else 9):
                    print("   ", k, q, "|", rule.get(q), "| size", f"{abs(np.prod(X[list(p)])) * SCALE**max(0, len(f) + k - 3):.1e}")
                n += 1


def converge(draws=6):
    """the light masses at the point when the list stops at 7, 9 and 11 values: does the sum settle?"""
    keep = KEEPS["all allowed products to eleven values, exact zeros out"]
    for top in (7, 9, 11):
        R = [light(matrices(s, keep, X, top)) for s in range(int(draws))]
        out = {k: np.median([sv(r[k]) for r in R], 0) for k in ("d", "L", "up", "down", "lepton")}
        print("to", top, "values, medians:", {k: [f"{x:.1e}" for x in v] for k, v in out.items()})
    q = [sv(r["up"]) for r in R]
    print("second / first up quark in the draws", [f"{b / a:.2f}" for a, b, _ in q], "| down", [f"{sv(r['down'])[1] / sv(r['down'])[0]:.2f}" for r in R])


def survive(share=0.25, draws=40, seed=0):
    """each product that no rule decides (one decision per content of multiplets) is switched off with probability SHARE: how often does every mass survive?
    in the exact table to four fields 6 of the 24 coefficients with four twist fields and 57 of the 387 with two are zero"""
    share, res, rng = float(share), Counter(), np.random.default_rng(int(seed))
    global tensor
    old, memo = tensor, {}

    def cut(f, nl):
        k = (tuple(C[j][0] for j in f[:nl]), tuple(sorted(C[j][0] for j in f[nl:])))
        if len(f) > 4 and memo.setdefault(k, rng.random() < share):
            return 0 * old(f, nl)
        return old(f, nl)

    tensor = cut
    for s in range(int(draws)):
        memo.clear()
        L = light(matrices(s, KEEPS["all allowed products to eleven values, exact zeros out"], X))
        low = {k: sv(L[k])[-1] for k in ("d", "L", "8", "W", "up", "down", "lepton")}
        for k, v in low.items():
            res[k] += v > 1e-10
        res["all"] += min(low.values()) > 1e-10
    print("share switched off", share, "| survive, of", draws, dict(res))
    tensor = old


def neutral(K, secs=45):
    """masses of the odd neutral fields: rank of N N with products to K values, after the fields eaten by the broken forces; and L H N"""
    t0, zero = time.time(), reduced(0 * GOAL)
    N = [j for j in NEU if reduced(LINE[j]) != zero]
    fn = WORK / "neutral.pkl"
    M, done, dr = pickle.loads(fn.read_bytes()) if fn.exists() else (np.zeros((len(N), len(N)), complex), -1, {})
    tab = TABLE
    for k in range(done + 1, int(K) + 1):
        for a, i in enumerate(N):
            for b in range(a, len(N)):
                f = tuple(sorted((i, N[b])))
                for p in products(f, k):
                    g = [*f, *(ON[q] for q in p)]
                    if len(g) <= 4 and all(len(RAW[j]) == 1 for j in g):
                        key = tuple(sorted(RAW[j][0] for j in g))
                        x, d = tab.get(key, (0., 3))
                        c = x * (1.12 if d == 4 else 1) / np.prod([factorial(v) for v in Counter(key).values()])
                    else:
                        ids = tuple(sorted(C[j][0] for j in g))
                        v = tensor(g, 0)
                        if ids not in dr:
                            r = np.random.default_rng([3, *ids])
                            dr[ids] = r.normal(size=len(v)) + 1j * r.normal(size=len(v))
                        c = v @ dr[ids] * SCALE**(len(g) - 3) / np.linalg.norm(dr[ids])
                    n = Counter(g)
                    z = c * np.prod(X[list(p)]) * (n[i] * (n[N[b]] - (i == N[b])))
                    M[a, b] += z
                    M[b, a] += z * (a != b)
        fn.write_bytes(pickle.dumps((M, k, dr)))
        s = np.linalg.svd(M, compute_uv=False)
        r = int((s > 1e-9 * s[0]).sum())
        print("to", k, "values: odd neutral fields", len(N), "rank", r, "| around the end", " ".join(f"{x:.0e}" for x in s[max(0, r - 3):r + 2]), round(time.time() - t0), "s", flush=True)
        if time.time() - t0 > float(secs):
            break
    T = c1.moved(dict(zip(ON_RAW, VAL, strict=True)))
    good = [a for a, j in enumerate(N) if len(RAW[j]) == 1]
    print("taken by broken forces among the odd fields", int(np.linalg.matrix_rank(T[:, [RAW[N[a]][0] for a in good]], tol=1e-9)))


def tail():
    """how large the products of five to eight fields are at the point against the exact ones, equation by equation; and the value of W"""
    eq = pickle.loads((WORK / "four.pkl").read_bytes())
    for j, z in sorted(eq.items()):
        s = Counter()
        for k, c, e in z:
            s[k] += abs(c * np.prod(X**e))
        print("   ", NAME[j], "on" if j in ON else "off", {k: f"{v:.1e}" for k, v in sorted(s.items())})
    w = [abs(np.prod(X[list(r)])) * SCALE**5 for r in pure(8)]
    v = sum(w)
    ms, mp = 1.12 * 1.217e18, 2.435e18
    print("W, sum of moduli of its first four products (drawn size)", f"{v:.1e}", "in string units | gravitino mass of that size", f"{v * ms**3 / mp**2:.0e} GeV | W needed for 1e7 and 5e9 GeV", f"{1e7 * mp**2 / ms**3:.0e} {5e9 * mp**2 / ms**3:.0e}")


def shift(K=7, seeds=4, secs=50):
    """the point solved again with the products of five to K fields inside (coefficients drawn, one per invariant): does a zero survive near it, how far, with which forces?"""
    from scipy.optimize import least_squares
    t0, eq = time.time(), pickle.loads((WORK / "four.pkl").read_bytes())
    A = [np.diag(c1.Q[ON_RAW, a] / 432) for a in range(22)]
    at = {r: i for i, r in enumerate(ON_RAW)}
    for _, gen in c1.Q4["generators"]:
        M = np.zeros((len(ON), len(ON)))
        for e in gen:
            if e[0] in at and e[1] in at:
                M[at[e[0]], at[e[1]]] += e[2]
        if M.any():
            A.append(M)
    tr = np.r_[c1.Q.sum(0) / 432 / (48 * np.pi**2), np.zeros(len(A) - 22)]
    y0 = np.r_[np.log(abs(X)), np.angle(X)]
    rule = c1.json.loads((c1.HERE / "core_review1.json").read_text()).get("neutral", {})
    print("exact zeros taken out", sum(v == "zero" for v in rule.values()), "of", len(rule))
    for s in range(int(seeds)):
        ph, rows = {}, []
        for n, (j, z) in enumerate(sorted(eq.items())):
            for k, c, e in z:
                if k > int(K):
                    continue
                if rule.get(" ".join(NAME[q] for q in sorted([j, *(ON[i] for i in np.repeat(np.arange(len(ON)), e.astype(int)))]))) == "zero":
                    continue
                if k > 4:                                  # one new random factor per content of multiplets (kept equal inside a hidden invariant)
                    tot = tuple(sorted(Counter([C[j][0], *(C[ON[i]][0] for i in np.repeat(np.arange(len(ON)), e.astype(int)))]).items()))
                    r = np.random.default_rng([s, *[v for q in tot for v in q]])
                    c = c * ph.setdefault(tot, complex(r.normal(), r.normal()) / 2**.5)
                rows.append((n, c, e))
        used = sorted({n for n, *_ in rows})
        lone = [NAME[sorted(eq)[n]] for n, v in Counter(n for n, *_ in rows).items() if v == 1]
        ix, c, e = np.array([used.index(n) for n, *_ in rows]), np.array([q[1] for q in rows]), np.array([q[2] for q in rows], float)

        def fun(y):
            x, w = np.exp(y[:len(ON)] + 1j * y[len(ON):]), c * np.exp(e @ (y[:len(ON)] + 1j * y[len(ON):]))
            f, a = np.zeros(len(used), complex), np.bincount(ix, abs(w), len(used))
            np.add.at(f, ix, w)
            d = np.array([x.conj() @ M @ x for M in A]) + tr
            return np.r_[(f / a).real, (f / a).imag, 30 * d.real, 30 * d.imag]

        o = least_squares(fun, y0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
        x = np.exp(o.x[:len(ON)] + 1j * o.x[len(ON):])
        g = np.linalg.svd(c1.moved(dict(zip(ON_RAW, x, strict=True))), compute_uv=False)
        print("to", K, "fields, draw", s, "| equations", len(used), "with one product", lone, "| at the old point, |F| / sum of moduli up to", f"{abs(fun(y0)).max():.2f}", "| after solving", f"{2 * o.cost:.0e}", "| sizes changed by a factor", f"{np.exp((o.x - y0)[:len(ON)]).min():.2f} to {np.exp((o.x - y0)[:len(ON)]).max():.2f}, values {abs(x).min():.3f} to {abs(x).max():.2f}", "| not solved", [NAME[sorted(eq)[used[n]]] for n in range(len(used)) if abs(o.fun[n]) + abs(o.fun[n + len(used)]) > 1e-3], "| broken", int((g > 1e-6 * g[0]).sum()), f"smallest {g[21]:.0e}", "| added:", {NAME[ON[i]]: f"{abs(x[i]):.4f}" for i in range(37, len(ON))}, "| values under 0.005:", [NAME[ON[i]] for i in range(len(ON)) if abs(x[i]) < .005], round(time.time() - t0), "s", flush=True)
        if time.time() - t0 > float(secs):
            break


def hessian(x):
    H = np.zeros((272, 272), complex)
    for t, c, d in c1.TERMS:
        k = c * (1.12 if d == 4 else 1) / np.prod([factorial(v) for v in Counter(t).values()])
        for a, i in enumerate(t):
            for b, j in enumerate(t):
                if a != b:
                    H[i, j] += k * np.prod(x[[q for e, q in enumerate(t) if e not in (a, b)]])
    return H


def hidden():
    """the equation of 87.1 to seven fields once the exact equations of 16.0 and 79.0 are used, and whether a small value of another field can absorb it"""
    eq, v = pickle.loads((WORK / "four.pkl").read_bytes()), lambda n: X[ON.index(NAME.index(n))]
    a = v("10.1") * v("28.0")
    b = v("69.0") * v("101.2") - v("69.1") * v("101.1")
    c = v("48.0") * (v("101.1") * v("115.1") + v("101.2") * v("115.0"))
    print("equation 16.0: (69 101) / (10.1 28.0) =", np.round(b / a, 12), "| equation 79.0: 48 (101 115) / (10.1 80.0) =", np.round(c / v("10.1") / v("80.0"), 6))
    for n in ("16.0", "79.0", "87.1"):
        print("   products of", n, "to eight fields:", [(k, " ".join(NAME[ON[i]] for i in np.repeat(np.arange(37), e.astype(int))), f"{z.real:.4f}{z.imag:+.4f}i") for k, z, e in eq[NAME.index(n)] if k < 8 or n != "16.0"])
    com = v("10.1") * v("28.0") * v("48.0") * v("80.0") * v("118.0")
    for k, z, e in eq[NAME.index("87.1")]:
        print("   coefficient of", " ".join(NAME[ON[i]] for i in np.repeat(np.arange(37), e.astype(int))), "| its value / (10.1 28.0 48.0 80.0 118.0 x coefficient)", np.round(np.prod(X**e) / com, 4))
    x = np.zeros(272, complex)
    x[ON_RAW] = X
    H = hessian(x)
    neu = sorted({r for j in NEU for r in RAW[j]})
    H = H[np.ix_(neu, neu)]
    u, s, _ = np.linalg.svd(H)
    k = int((s > 1e-9 * s[0]).sum())
    K = u[:, k:]                                                 # F directions that no small value can absorb: null space of W''
    for j in eq:
        if j in ON:
            continue
        e = np.zeros(len(neu), complex)
        e[neu.index(RAW[j][0])] = 1
        p = K.conj().T @ e
        row = np.argsort(-abs(H[neu.index(RAW[j][0])]))[:3]
        print("   F of", NAME[j], "| part that no small value of any neutral field absorbs", f"{np.linalg.norm(p):.3f}", "| strongest mass partners", [(next(NAME[q] for q in NEU if neu[r] in RAW[q]), f"{abs(H[neu.index(RAW[j][0]), r]):.2f}") for r in row])


def mixing(draws=6):
    """quark mixing at the point"""
    for s in range(int(draws)):
        L = light(matrices(s, KEEPS["all allowed products to eleven values, exact zeros out"], X))
        V = abs(np.linalg.svd(L["up"])[0].conj().T @ np.linalg.svd(L["down"])[0])
        print("draw", s, "us cb ub", np.round([V[0, 1], V[1, 2], V[0, 2]], 3), "| second / first up quark", round(float(np.divide(*np.linalg.svd(L["up"])[1][1::-1])), 3))


def seesaw(K=3):
    """light neutrinos: L H N to K values, with the masses of the odd neutral fields of `neutral` (to nine values)"""
    import mpmath as mp
    mp.mp.dps = 50
    M = pickle.loads((WORK / "neutral.pkl").read_bytes())[0]
    N = [j for j in NEU if reduced(LINE[j]) != reduced(0 * GOAL)]
    T = c1.moved(dict(zip(ON_RAW, VAL, strict=True)))
    T = np.array([[r[RAW[j][0]] if len(RAW[j]) == 1 else 0 for j in N] for r in T])
    k = np.linalg.matrix_rank(T, tol=1e-9)
    P_ = np.linalg.svd(T.conj())[2][k:].conj().T
    m = P_.T @ M @ P_
    names, dr = lambda t: [NAME[j] for j in OF[t]], {}
    m3 = matrices(0, KEEPS["all allowed products to eleven values, exact zeros out"], X)["L"][0]
    B = m3[np.ix_([names("H").index(n) for n in HB], [names("L").index(n) for n in HD])]
    hu = np.linalg.svd(B)[0][:, -1].conj()
    il, ih = [names("L").index(n) for n in LIGHT["L"]], [q for q, n in enumerate(names("H")) if n not in HB]
    lep = np.linalg.svd(m3[np.ix_(ih, il)])[2][3:].conj().T
    y = np.zeros((6, len(N)), complex)
    for a, l in enumerate(LIGHT["L"]):
        for b, h in enumerate(HB):
            for c, n in enumerate(N):
                f = (NAME.index(l), NAME.index(h), n)
                for q in range(int(K) + 1):
                    for p in products(f, q):
                        g = [*f, *(ON[i] for i in p)]
                        v, ids = tensor(g, 3), tuple(sorted(C[j][0] for j in g))
                        r = np.random.default_rng([9, *ids])
                        d = dr.setdefault(ids, r.normal(size=len(v)) + 1j * r.normal(size=len(v)))
                        y[a, c] += v @ d / np.linalg.norm(d) * SCALE**q * np.prod(X[list(p)]) * hu[b]
    y = lep.T @ y @ P_
    s = np.linalg.svd(m, compute_uv=False)
    mnu = y @ np.linalg.inv(m) @ y.T * 174.0**2 / (1.12 * 1.217e18) * 1e9
    print("odd neutral fields left", len(m), "| lightest", f"{s[-1] * 1.12 * 1.217e18:.0e} GeV | rank of L H N", np.linalg.matrix_rank(y, tol=1e-9 * abs(y).max()), "| light neutrinos, eV (one draw, size only)", [f"{x:.0e}" for x in np.linalg.svd(mnu, compute_uv=False)])


def singlets():
    """17.0, 18.0 and 19.0: they are in the table of W, as the combinations of its six states that the octet and the triplet leave out"""
    six = [23, 29, 36, 37, 38, 271]
    A = [np.zeros(6)]
    for _, gen in c1.Q4["generators"]:
        for e in gen:
            for a, b in ((0, 1), (1, 0)):
                if e[a] in six and e[b] not in six:
                    A.append([sum(z[2] for z in gen if z[b] == e[b] and z[a] == s) for s in six])
    _, s, v = np.linalg.svd(np.array(A, float))
    k = int((s > 1e-9).sum())
    f = defaultdict(lambda: np.zeros(6))
    for t, x, d in c1.TERMS:
        w = [i for i in t if i in six]
        r = tuple(sorted(i for i in t if i not in six))
        if len(w) == 1 and abs(x) > 1e-6 and not any(DYN_[i] for i in r):
            f[d, r][six.index(w[0])] += x
    own = {r[0] for j, r in enumerate(RAW) if TYPE[j] == "1" and len(r) == 1}
    f = {q: z for q, z in f.items() if all(i in own for i in q[1])}
    on = [q for q in f if all(i in ON_RAW for i in q[1])]
    print("states seen by the octet and the triplet", k, "| singlet combinations", 6 - k, np.round(v[k:], 3).tolist(), "| products of a singlet with neutral fields: ", Counter(q[0] for q in f), "| of them pure singlets", sum(np.linalg.norm(v[:k] @ z) < 1e-6 for z in f.values()), "| with every other field on at the point", len(on))


DYN_ = {i: bool(c1.DYN[i].any() or c1.Y6[i]) for i in range(272)}


if __name__ == "__main__":
    {k: v for k, v in globals().items() if callable(v)}[sys.argv[1]](*sys.argv[2:])
