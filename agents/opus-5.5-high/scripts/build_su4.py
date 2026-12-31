# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
r"""build-su4: M66 and M67, the strings with a clean hidden SU(4) (report build-su4.md)

M66 = build_half6 (53, 135, phases 0 0 0), M67 = (53, 137, phases 2 2 2).  BUILD=M67 in the environment takes the short one.

dilaton : one condensate and a constant: the constant asked, the gravitino, the sizes it fixes
brake   : the constant and the rebate that these strings can give
rule    : the couplings with the translation; without it the old exact rule of M65 comes back term by term
look S / parities S : terms of three fields; parities with both joins and D = 0
allon S ORDER PARITY : terms of the neutral fields that D = 0 lets on, and whether one R weight survives
choices S LONE : every top that D = 0 lets stand (LONE = hidden multiplets without partner)
search S PARITY TOP ORDER : a point with D = 0 and no F term up to the order
point A / forces A : the stored point: masses, constant, extra U(1); the three forces
bound S PARITY TOP : masses possible with every field that respects the top on
sextets S PARITY TOP / heavy S : orders of the sextets of SU(4); heavy proves them
sizes S PARITY TOP / allsizes : the values that the anomalous U(1) forces
why67 TOP : why F = 0 fails in M67
Run: OLD=<folder with the old scripts, for forces> PYTHONPATH=<repo>/src:. python build_su4.py <command>
"""
import collections
import contextlib
import io
import itertools
import json
import os
import sys
import time

import build_17 as G
import build_half6 as H
import build_onetop as T
import build_sisters as B
import numpy as np
from build_planefam import CT, R6, ROOTS, keep, orth

C, MP = collections.Counter, 2.435e18
LABEL = {"M66": (135, (0, 0, 0)), "M67": (137, (2, 2, 2))}


# ---- 1. the dilaton
def dilaton():
    """W = W0 + P exp(-a S), K = -ln(S + S*) + sum |phi|^2, unit M_P; 1/alpha of ours = x counts two copies, the hidden one is x/2; C = 4"""
    print("   x   a s   W0/(P e^-as)   |W0| (P = 1, string units)   gravitino GeV: runaway value, value with the constant   |phi|^2 for n = 1")
    for x in (14, 17, 20, 21, 22, 23.5, 25):
        a_s = np.pi * x / 4; M = G.scale(x)[1]; lam = M**3 * np.exp(-a_s); s = x / 8 / np.pi
        print(f"  {x:5} {a_s:5.1f} {-(1 + 2 * a_s):8.1f} {(1 + 2 * a_s) * np.exp(-a_s):12.1e} {lam / MP**2:14.1e} {lam / MP**2 * 2 * a_s / np.sqrt(2 * s):12.1e} {1 / 2 / a_s:10.3f}")
    # check of the closed solution with a toy: P = phi1^n1 phi2^n2, charge q.n = a delta
    n, a_s, s = np.array([1.5, 0.5]), 16.0, 0.85; W0 = -(1 + 2 * a_s); phi = np.sqrt(n / (2 * a_s)); W0 = W0 * np.prod(phi**n) * np.exp(-a_s); La = np.prod(phi**n) * np.exp(-a_s); W = W0 + La
    print("closed solution: D_S W, D_phi W over W", [f"{z:.0e}" for z in (-a_s / s * La / W - 1 / 2 / s, *(n / phi * La / W + phi))])


def brake():
    """constant of order n in values of size u (string units, coefficient one) against the rebate P = u^m of the hidden masses: where the dilaton stops and the gravitino"""
    from scipy.optimize import brentq
    for nm, u, n, m in (("M67, constant of order 12, its own hidden masses (sextets 26 values, pairs 10, over C = 4)", 0.37, 12, 9), ("the same without rebate", 0.37, 12, 0), ("M66 all on, constant of order 6, no rebate, values 0.37 put by hand", 0.37, 6, 0)):
        y = lambda a: np.log1p(2 * a) - a + (m - n) * np.log(u)  # noqa: B023
        if y(0.6) < 0: print("  ", nm, ": no stop"); continue
        a = brentq(y, 0.6, 80); x = 4 * a / np.pi; print("  ", nm, f": 1/alpha {x:.1f}, constant {u**n:.0e}, gravitino {G.scale(x)[1] ** 3 / MP**2 * u**m * np.exp(-a) * 2 * a / np.sqrt(x / 4 / np.pi):.0e} GeV")


# ---- 2. the fields and the rule
class M_:
    """the exact rule of build_17 (right momentum, plane by plane) with the class of each plane free"""
    right = G.M64.right

    def __init__(m, s): m.D, m.N, m.copy, m.raw, m.fa = s.PD, s.PN, s.copy, s.raw, np.arange(len(s.raw))


class String:
    """every state apart: 22 charges, class of each plane, sector"""

    def __init__(s, j=None, e=(0, 0, 0), i=53):
        V1, V2 = H.sister(i); V = [[-4 * z for z in V1], [-4 * z for z in V2]]; new = j is not None; hid = keep(V1[1], V2[1], ROOTS); r6 = keep(V1[2], V2[2], R6)
        if new: x, y, _, h = H.shift_list(i)[2][j]; hid = np.vstack([h, -h]); r6 = H.keep3(r6, y); V.append([np.zeros(8, int), H.small(-12 * x, ROOTS), H.small(-12 * y, R6)])
        else: V.append([np.zeros(8, int)] * 3)
        for b, r in enumerate((slice(0, 8), slice(8, 16), slice(16, 22))): H.CHX[b] = np.array(CT[b])[r]
        H.table3.cache_clear(); e12, e13, e23 = e; ct = [np.array(CT[b]) for b in range(3)]; raw, s.nm, s.copy, s.PD, s.PN, s.sec = [], [], [], [], [], []
        v1, v2 = (orth([sum(ct[b] @ z[b] / 18 for b in range(3))])[0] for z in (V1, V2))
        for nm, (a, b, k), P, R, c in H.third(V, new):
            q1, q2, q3 = R[:, 0] - e12 * b + e13 * k, R[:, 1] + e12 * a + e23 * k, R[:, 2] - e13 * a - e23 * b
            ok = np.ones(len(P), bool) if nm == "U" else ((q3 % 3 == 0) | (not new)) & ((q2 % 3 == 0) & ((q1 % 3 == 0) | (not new)) if nm == "t" else q1 % 3 > 0)
            for p, q in zip(P[ok], q1[ok] % 3, strict=True):
                sg = 1 if nm in "Ut" or q == 1 else -1; w = -sg * p[:-5] // 2; D, N = np.zeros((3, 3), int), np.zeros(3, int); assert p[-1] == 1
                if nm == "U":
                    ph = np.round(3 * orth([w / 54])[0] @ np.array([v1, v2]).T).astype(int) % 3; t = int(ph[0] * ph[1] % 3); N[t] = 1
                else:
                    t = (nm, k, c)
                    for f in range(3):
                        tw = sg * (a + b * f) % 3; cl = -sg * c[f]
                        if tw == 1: D[f, -cl % 3] = 1
                        elif tw == 2: D[f, cl % 3] = -1; N[f] = 1
                raw.append(w); s.nm.append(nm); s.copy.append((len(raw) - 1, t)); s.PD.append(D); s.PN.append(N); s.sec.append((a * sg, b * sg, k * sg))
        s.raw, s.PD, s.PN, s.sec = np.array(raw), np.array(s.PD), np.array(s.PN), np.array(s.sec); s.m = np.ones(len(raw), int); s.X = orth(s.raw / 54); s.s, s.six, s.G2 = s, True, T.gen2(True); s.D = T.GEN1 + s.G2
        s.w, s.w1 = np.round(s.X @ s.D.T).astype(int), np.round(s.X @ T.GEN1.T).astype(int); s.links = [a for a in np.nonzero(~s.w.any(1))[0].tolist() if s.w1[a, :3].any()]
        s.roots = np.vstack([orth(r @ ct[b].T / 2) for b, r in enumerate((keep(V1[0], V2[0], ROOTS), hid, r6))]); s.hid = len(keep(V1[0], V2[0], ROOTS)) + np.arange(len(hid))

    def content(s): return C(map(tuple, s.w.tolist()))


def rule():
    s0 = B.strings([23])[23]; m0 = B.model(s0); s1 = String(None, tuple((x, 0, 0) for x in range(3))[int(os.environ.get("PH", "0"))]); m1 = M_(s1); print("M65: states", len(m0.raw), len(s1.raw), "; same charges", C(map(tuple, m0.raw.tolist())) == C(map(tuple, s1.raw.tolist())))
    def list3(m, n4=0):
        out, key = C(), collections.defaultdict(list); R = m.raw
        for i, r in enumerate(R.tolist()): key[tuple(r)].append(i)
        for a in range(len(R)):
            for b in range(a, len(R)):
                for c in key.get(tuple((-R[a] - R[b]).tolist()), []):
                    if c >= b: out[tuple(sorted(map(tuple, R[[a, b, c]].tolist()))), m.right((a, b, c))] += 1
        return out
    x, y = list3(m0), list3(m1); ok = lambda z: sum(n for k, n in z.items() if k[1]); print("three fields with closed charges", sum(x.values()), sum(y.values()), "; allowed", ok(x), ok(y), "; the same term by term", x == y)
    rng = np.random.default_rng(0)
    def four(m, tag):
        """allowed terms of four neutral fields, by charges"""
        N = np.nonzero(~(s0.w[m0.fa] if tag == 0 else s1.w).any(1))[0]; h = rng_h @ m.raw[N].T.astype(np.int64); d = collections.defaultdict(list); I, J = np.triu_indices(len(N)); S = h[I] + h[J]; out = C()
        for q, z in enumerate(S.tolist()): d[z].append(q)
        for z, L in d.items():
            for q in L:
                for r in d.get(-z, []):
                    t = [N[I[q]], N[J[q]], N[I[r]], N[J[r]]]
                    if t[1] <= t[2] and m.right(t): out[tuple(sorted(map(tuple, m.raw[t].tolist())))] += 1
        return out
    rng_h = rng.integers(-(2**40), 2**40, 22); a, b = four(m0, 0), four(m1, 1); print("four neutral fields: allowed", sum(a.values()), sum(b.values()), "; the same", a == b)


# ---- 3. the string with its fields, its parities and its terms
def make(name=None):
    """the object that the programs of build_17 and build_sisters read"""
    j, e = LABEL[name or os.environ.get("BUILD", "M66")]; s = String(j, e); G.load17 = lambda: (s, None); G.M64 = lambda q, *a: M_(s); v = G.V(); f = s
    v.o = B.orient(s); v.K = s.hid.tolist(); v.ch = (abs(v.X @ s.roots[v.K].T) > 1e-6).any(1); v.kr = 3; v.i = name; _, v.ns, v.bits = G.parities(s); v.lib = G.coords(G.lattice_basis(f.raw), v.m.raw)
    v.lab = lambda a: f"{a}:" + s.nm[a] + (str(s.copy[a][1]) if s.nm[a] == "U" else "".join(map(str, s.copy[a][1][2])) + "k" + str(s.copy[a][1][1])) + ("/2" if v.w1[a, :3].any() else "")
    v.tr0 = v.tr.copy(); v.PD = v.X - np.outer(v.X @ v.tr, v.tr) / (v.tr @ v.tr); v.an = v.X @ v.tr / np.linalg.norm(v.tr); return v


def flat(v, E):
    """largest set of E that can be on with D = 0; the anomalous charge asks a negative sum"""
    from scipy.optimize import linprog
    N = np.array(E); k = len(N); sup = np.zeros(k, bool)
    if not k: return []
    for _ in range(12):
        r = linprog(np.where(sup, 0, -1.0), A_eq=v.PD[N].T, b_eq=np.zeros(22), A_ub=v.an[N][None], b_ub=[-1e-3], bounds=[(0, 1)] * k)
        if r.x is None: return []
        new = (r.x > 1e-7) & ~sup
        if not new.any(): break
        sup |= new
    return N[sup].tolist()


B.flat = flat


def monomials(v, E, kmax, cap=3e7):
    """allowed terms of the fields E alone, by number of fields (meet in the middle)"""
    E = np.array(E); out = {}
    for k in range(3, kmax + 1):
        a, b = k // 2, k - k // 2; A, Z = (E[np.array(list(itertools.combinations_with_replacement(range(len(E)), q)))].reshape(-1, q) for q in (a, b)); ha, hb = v.h[A].sum(1), v.h[Z].sum(1); o = np.argsort(hb); hs = hb[o]; lo, hi = np.searchsorted(hs, -ha, "left"), np.searchsorted(hs, -ha, "right"); n = hi - lo
        if n.sum() > cap: print("   order", k, "too many", int(n.sum())); break
        r = np.repeat(np.arange(len(ha)), n); q = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n) + np.repeat(lo, n); M = np.unique(np.sort(np.c_[A[r], Z[o[q]]], 1), axis=0) if len(r) else np.zeros((0, k), int)
        R = v.m.D[M].sum(1) - (1 - v.m.N[M].sum(1))[:, :, None] if len(M) else np.zeros((0, 3, 3), int); out[k] = M[((R % 3 == 0) & (R >= 0)).all((1, 2))]
    return out


def weight(mons, E):
    """is there one weight per field with every term of weight one?  residual of the best"""
    pos = {a: i for i, a in enumerate(E)}; A = np.zeros((len(mons), len(E)))
    for i, x in enumerate(mons):
        for a in x: A[i, pos[a]] += 1
    w = np.linalg.lstsq(A, np.ones(len(A)), rcond=None)[0]; return float(np.abs(A @ w - 1).max()), w, np.linalg.matrix_rank(A)


def look(name="M66"):
    v = make(name); s = v.s; print(name, "states", v.n, "neutral", int(v.neu.sum()), "; joins", [len(x) for x in v.joins], "; hidden matter", int(v.ch.sum()))
    R = s.raw; key = collections.defaultdict(list); n, bad = C(), 0
    for i, r in enumerate(R.tolist()): key[tuple(r)].append(i)
    for a in range(len(R)):
        for b in range(a, len(R)):
            for c in key.get(tuple((-R[a] - R[b]).tolist()), []):
                if c < b: continue
                kinds = "".join(sorted("U" if s.nm[z] == "U" else "t" if s.nm[z] == "t" else "w" for z in (a, b, c))); y = v.m.right((a, b, c)); n[kinds, y] += 1
                if kinds in ("ttt", "www", "tww"): bad += bool((s.PD[[a, b, c]].sum(0) @ np.arange(3) % 3).any())
    print("three fields with closed charges, (classes, allowed by the planes):", dict(n), "; closed charges with the classes of a plane open", bad)
    H_, n3, g = B.good(v); un = C((B.unpaired(v, x[0]), len(x[2])) for x in g); print("symmetries", H_, "three odd", n3, "with D = 0 and only ours and SU(4)", len(g), "; hidden left without partner and fields on", dict(un.most_common(8)))
    return v, g


def kinds(v):
    """parities with three odd of each family, both joins on and D = 0: hidden matter without partner, extra U(1)s, fields on"""
    s = v.s; h_ = np.array([0], dtype=np.int64); out = []
    for q in v.ns: h_ = np.concatenate([h_, h_ ^ q])
    sg = [((s.w == v.o * np.array(z)).all(1).astype(int) - (s.w == -v.o * np.array(z)).all(1)) for z in B.KIND.values()]; seen = {}
    for h in h_.tolist():
        p = G.par(v.bits & h)
        if any((g * p).sum() != 3 or (g * (1 - p)).sum() for g in sg): continue
        B.setp(v, h); E = tuple(v.even)
        if E not in seen: x = flat(v, E); seen[E] = x
        x = seen[E]; jo = {bool(v.w1[j[0], :2].any()) for j in v.joins if set(j) <= set(x)}
        if len(jo) == 2: out.append((sum(z[1] for z in B.unpaired(v, h)), 22 - 7 - int(np.linalg.matrix_rank(v.X[x], tol=1e-7)), len(x), sum(set(j) <= set(x) for j in v.joins), h))
    return out


def parities(name="M66"):
    v = make(name); k = kinds(v); c = C(x[:4] for x in k); print("(hidden multiplets without partner, extra U(1)s, fields on, joins): parities")
    for z, n in sorted(c.items()): print("  ", z, n, "one:", next(x[4] for x in k if x[:4] == z))


def allon(name="M66", kmax="6", parity="0"):
    """W of all the neutral fields that D = 0 lets on, no parity: does one R weight survive?"""
    v = make(name); B.setp(v, int(parity)); E = flat(v, v.even); W = monomials(v, E, int(kmax)); acc = []
    print(name, "fields that D = 0 lets on", len(E), "; terms by order", {k: len(x) for k, x in W.items()})
    for k, x in W.items():
        acc += x.tolist()
        if acc: r, w, rk = weight(acc, E); print("   up to order", k, "best common weight misses by", round(r, 6), "rank", rk)


def left(v, E):
    """U(1)s and roots that E leaves besides ours and the hidden force"""
    if not E: return 99, None
    A = np.vstack([v.X[E], v.s.D, v.f.roots[v.K]]); r = np.linalg.matrix_rank(A, tol=1e-7); return 22 - r, np.linalg.svd(A)[2][r:]


def choices(name="M66", lone="0"):
    """every parity of the kind asked with every top: does D = 0 stand with the values that eat the top off?  One line per class"""
    v = make(name); seen = {}; t0 = time.time()
    for z in kinds(v):
        if z[0] != int(lone): continue
        h = z[4]; B.setp(v, h)
        for t in B.tops(v):
            e = B.eats(v, t); off = set().union(*e); L = [x for x in v.even if x not in off]
            for j in v.joins:
                if off & set(j): L = [x for x in L if x not in j]
            E = flat(v, L); E = flat(v, [x for x in E if all(set(j) <= set(E) for j in v.joins if x in j)]); jo = sorted(("c" if v.w1[j[0], :2].any() else "w") for j in v.joins if set(j) <= set(E)); key = (tuple(len(x) for x in e), len(E), "".join(jo), left(v, E)[0], v.lab(t[2]).split(":")[1]); seen.setdefault(key, [0, h, t]); seen[key][0] += 1
    print(name, "seconds", round(time.time() - t0)); print("(values that eat Q, u, Higgs; fields left; joins; extra U(1)s; plane of the Higgs): cases, one")
    for k, (n, h, t) in sorted(seen.items(), key=lambda q: (len(set(q[0][2])) < 2, -q[0][1])): print("  ", k, n, h, t)


def search(name, h, top, order="4", tl="40"):
    """D = 0, no F term up to the order from any even field, both joins, only ours + SU(4) + the extra U(1), the top left alone; as many first-order masses as possible"""
    v = make(name); B.setp(v, int(h)); t = tuple(map(int, top.split(","))); off = set().union(*B.eats(v, t)); E = [x for x in v.even if x not in off]; E = flat(v, [x for x in E if all(set(j) <= set(E) for j in v.joins if x in j)]); _, ex = left(v, E); v.extra = [ex]
    with contextlib.redirect_stdout(io.StringIO()): W = monomials(v, v.even, int(order))
    Z = set()
    for M in W.values():
        for x in M.tolist():
            c, u = C(x), set(x)
            for a in u: Z.add(tuple(sorted(u - {a} if c[a] == 1 else u)))
    cu = [c for c in B.minimal({z for z in Z if set(z) <= set(E)})]; MS = B.first(v, E); t0 = time.time()
    r, msg = B.vacuum(v, E, cu, float(tl), t[2], MS); print(name, "parity", h, "order", order, "fields", len(E), "off", len(off), "F conditions", len(cu), "result", msg, round(time.time() - t0))
    if r: print(json.dumps(dict(string=name, parity=int(h), top=t, fields=r[0], size=[round(x, 6) for x in r[1]])))


STORE = B.HERE / "build_su4_points.json"


def stored(name="A"):
    q = json.loads(STORE.read_text())[name]; v = make(q["string"]); B.setp(v, q["parity"]); v.on, v.t = q["fields"], tuple(q["top"]); x = np.array(q["size"]); A = eqs(v); x -= np.linalg.lstsq(A, A @ x, rcond=None)[0]; v.x = np.sqrt(x / x.max()); v.extra = [left(v, v.on)[1]]; return v


def eqs(v):
    N = np.array(v.on); k = len(N); pos = {a: i for i, a in enumerate(v.on)}
    return np.vstack([v.PD[N].T, *[np.eye(k)[pos[g[0]]] - np.eye(k)[pos[y]] for g in v.joins if g[0] in pos for y in g[1:]]])


B.eqs = eqs


def ranks(v, E, kmax):
    """how many pairs of each kind are heavy with up to 1, 2.. values of E (generic coefficients)"""
    prs, box = [], []
    for k, z in B.ALL.items():
        for p in (1, 0): A, Z = G.sel(v, z, p), [b for b in G.sel(v, B.neg(z), p) if b != v.t[2]]; box.append((f"{k} {'odd' if p else 'even'}", A, Z))
    for key, (a, b) in B.hsect(v).items():
        for p in (1, 0): box.append((f"SU(4) {key[0]} {'odd' if p else 'even'}", [x for x in a if v.p[x] == p], [x for x in b if v.p[x] == p]))
    rng = np.random.default_rng(0)
    for nm, A, Z in box:
        prs = [(a, b) for a in A for b in Z]
        if not prs: continue
        t = G.terms(v, E, prs, kmax); M = np.full((len(A), len(Z)), 99)
        for j, (n, _) in t.items(): M[j // len(Z), j % len(Z)] = n
        W = rng.uniform(0.5, 1.5, M.shape); print("  ", nm, "pairs", min(M.shape), "heavy with up to 1..", kmax, "values", [int(np.linalg.matrix_rank(np.where(M <= n, W, 0))) for n in range(1, kmax + 1)], flush=True)


def bound(name, h, top, kmax="3"):
    """the best any vacuum with this top could do, F forgotten: every field that respects the top and D = 0 is on"""
    v = make(name); B.setp(v, int(h)); v.t = t = tuple(map(int, top.split(","))); off = set().union(*B.eats(v, t)); E = flat(v, [x for x in v.even if x not in off]); E = flat(v, [x for x in E if all(set(j) <= set(E) for j in v.joins if x in j)]); print(name, "fields", len(E)); ranks(v, E, int(kmax)); W = monomials(v, E, 7 if name == "M66" else 12)
    acc = []
    for k, x in W.items():
        acc += x.tolist()
        if acc: print("   terms of order", k, len(x), "; common weight misses by", round(weight(acc, E)[0], 3))


def setup(name, h, top):
    v = make(name); B.setp(v, int(h)); v.t = t = tuple(map(int, top.split(","))) if top != "none" else None; off = set().union(*B.eats(v, t)) if t else set(); E = flat(v, [x for x in v.even if x not in off]); return v, flat(v, [x for x in E if all(set(j) <= set(E) for j in v.joins if x in j)])


def sextets(name, h, top):
    """the order of the masses of the sextets of SU(4), and of octets and triplets, with every field that respects the top on; where they live"""
    v, E = setup(name, h, top); s = v.s; six = next(z for k, z in B.hsect(v).items() if k[0] == 1.0)
    print(name, "top", top, "fields", len(E), "; sextets", [(v.lab(a), s.sec[a].tolist()) for a in six[0]], "; partners", [v.lab(a) for a in six[1]])
    print("   least orders of the sextet masses", [[G.least(v, E, (a, b), tl=4)[0] for b in six[1]] for a in six[0]], flush=True)
    for nm in ("octet", "triplet"): A, Z = G.sel(v, B.ALL[nm], 0), G.sel(v, B.neg(B.ALL[nm]), 0); print("  ", nm, [v.lab(a) for a in A], [[G.least(v, E, (a, b), tl=3)[0] for b in Z] for a in A], flush=True)


def certified(v, O, fixed, tl=20, cap=40):
    """fewest values that close a term with the fields fixed: (found, proved lower bound)"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    m, O, k, fx = v.m, np.array(O), len(O), list(fixed); A = [np.hstack([v.lib[O].T, np.zeros((22, 9))])]; b = [-v.lib[fx].sum(0)]
    for i in range(3):
        for f in range(3): r = np.zeros(k + 9); r[:k] = m.D[O][:, i, f] + m.N[O][:, i]; r[k + 3 * i + f] = -3; A.append(r[None]); b.append([1 - m.N[fx][:, i].sum() - m.D[fx][:, i, f].sum()])
    A, b = np.vstack(A), np.concatenate(b).astype(float); r = milp(np.r_[np.ones(k), np.zeros(9)], integrality=np.ones(k + 9), bounds=Bounds(np.zeros(k + 9), np.full(k + 9, cap)), constraints=LinearConstraint(A, b, b), options={"time_limit": tl})
    return ("none" if r.status == 2 else None if r.x is None else round(r.fun)), int(np.ceil((r.mip_dual_bound or 0) - 1e-6)) if r.status != 2 else None


def heavy(name, tl="25"):
    """sextets with every even field of the parity on, no top asked: orders found and proved"""
    h = {"M66": 540699, "M67": 1654788}[name]; v, E = setup(name, h, "none"); a, _ = next(z for k, z in B.hsect(v).items() if k[0] == 1.0); b = next(z for k, z in B.hsect(v).items() if k[0] == 1.0)[1]
    print(name, "fields", len(E), "; sextet masses, (order found, proved at least):", flush=True)
    for i in range(len(a)):
        for j in range(i, len(a)): print("   ", v.lab(a[i]), v.lab(b[j]), certified(v, E, (a[i], b[j]), float(tl)), flush=True)


def fi(x): return 8 * np.pi / x / (192 * np.pi**2)                       # g^2 / (192 pi^2) with the hidden level one, 1/alpha = x / 2


def sizes(name, h, top, x="21"):
    """the anomalous U(1) fixes the sizes: least sum of the squares and least largest value (unit M_P; string units: divided by M_s)"""
    from scipy.optimize import linprog
    v, E = setup(name, h, top); x = float(x); k = len(E); t = np.linalg.norm(v.tr); eq = np.vstack([v.PD[E].T, v.an[E][None]]); rhs = np.r_[np.zeros(22), -fi(x) * t]; Ms = G.scale(x)[1] / MP
    a = linprog(np.ones(k), A_eq=eq, b_eq=rhs, bounds=(0, None)); b = linprog(np.r_[np.zeros(k), 1], A_eq=np.c_[eq, np.zeros(23)], b_eq=rhs, A_ub=np.c_[np.eye(k), -np.ones(k)], b_ub=np.zeros(k), bounds=(0, None))
    print(name, "trace", round(float(t), 2), "D asks", round(float(-rhs[-1]), 4), "M_P^2 ; least sum of squares", round(a.fun, 3), "; least largest value", round(float(np.sqrt(b.fun)), 3), "M_P =", round(float(np.sqrt(b.fun) / Ms), 2), "string units, with", int((b.x[:k] > 1e-7).sum()), "fields")


def allsizes():
    """largest value D = 0 forces, for every parity of M66 and M67 with SU(4) paired, no top asked"""
    from scipy.optimize import linprog
    for name in LABEL:
        v = make(name); t = np.linalg.norm(v.tr); out = C(); Ms = G.scale(21)[1] / MP
        for z in [(0, 0, 0, 0, 0), *kinds(v)]:                              # the first: no parity at all
            B.setp(v, z[4]); E = flat(v, v.even); k = len(E); eq = np.vstack([v.PD[E].T, v.an[E][None]]); b = linprog(np.r_[np.zeros(k), 1], A_eq=np.c_[eq, np.zeros(23)], b_eq=np.r_[np.zeros(22), -fi(21) * t], A_ub=np.c_[np.eye(k), -np.ones(k)], b_ub=np.zeros(k), bounds=(0, None)); out["no parity" if not z[4] else z[:2], round(float(np.sqrt(b.fun) / Ms), 2)] += 1
        print(name, "(hidden without partner, extra U(1)s), least largest value in string units:", dict(out))


def why67(top="21,85,38"):
    """M67: which three-field terms does D = 0 keep on, and how small can they be?  Sizes squared over the sum that D asks"""
    from scipy.optimize import linprog
    v, E = setup("M67", 1654788, top); t = np.linalg.norm(v.tr); k = len(E); pos = {a: i for i, a in enumerate(E)}; W = monomials(v, v.even, 6); eq, rhs = np.vstack([v.PD[E].T, v.an[E][None]]), np.r_[np.zeros(22), -fi(21) * t]; Ms = G.scale(21)[1] / MP
    print("terms of three to six fields", {n: [[v.lab(a) for a in x] for x in M.tolist()] for n, M in W.items() if len(M)})
    two = {tuple(sorted(y for y in x if y != a)) if x.count(a) == 1 else tuple(sorted(set(x))) for x in W[3].tolist() for a in set(x)}; two = [z for z in two if set(z) <= set(E)]; print("F conditions of order two", [[v.lab(a) for a in z] for z in two])
    best = None
    for off in itertools.product(*[set(z) for z in two]):
        c = np.zeros(k + 1); c[-1] = 1; A = np.zeros((len(set(off)), k + 1))
        for i, a in enumerate(set(off)): A[i, pos[a]] = 1; A[i, -1] = -1
        for jw in itertools.product([j for j in v.joins if v.w1[j[0], :2].any() and set(j) <= set(E)], [j for j in v.joins if not v.w1[j[0], :2].any() and set(j) <= set(E)]):
            J = [np.eye(k + 1)[pos[g[0]]] - np.eye(k + 1)[pos[y]] for g in jw for y in g[1:]]; lo = np.zeros(k + 1)
            for g in jw: lo[[pos[a] for a in g]] = 0.05**2 * Ms**2          # each join at least 0.05 string units
            r = linprog(c, A_eq=np.vstack([np.c_[eq, np.zeros(23)], *J]), b_eq=np.r_[rhs, np.zeros(len(J))], A_ub=A, b_ub=np.zeros(len(A)), bounds=list(zip(lo, [None] * (k + 1), strict=True)))
            if r.status == 0: z = (round(float(np.sqrt(max(r.x[-1], 0)) / Ms), 3), sorted(v.lab(a) for a in set(off))); best = z if best is None or z < best else best
    print("least size (string units) of the values that F asks to be zero:", best)


def forces(name="A"):
    """the three forces with the masses of the point: overall size free, and at the size the anomalous U(1) fixes; the hidden rebate"""
    v = stored(name); s = B.Masses(v); an = -float(v.an[v.on] @ v.x**2); t = np.linalg.norm(v.tr)
    for ms in (1e6, 1e8, 1e10): r = s.meet(v.x, ms, tops=np.arange(0.1, 0.62, 0.04)); print(f"  superpartners {ms:.0e}: overall size free, miss {r[0]} at largest value {r[1]} M_P, 1/alpha {r[2]}, each {r[3]}", flush=True)
    x = 20.0
    for _ in range(40):
        top = np.sqrt(fi(x) * t / an); y = s.miss(v.x * top, x, 1e8); d = (y.max() + y.min()) / 2; x = min(60, max(4.0, x + 0.5 * d))
    print(f"  size fixed by the anomalous U(1): largest value {top:.2f} M_P = {top * MP / G.scale(x)[1]:.1f} string units; 1/alpha {x:.1f}, missing {np.round(y, 1).tolist()}")


def point(name="A", top="6"):
    """a stored point: D, F, the constant, the order of every mass, the hidden matter, the extra U(1)"""
    v = stored(name); on = v.on; A = eqs(v); print("fields on", len(on), [v.lab(a) for a in on]); print("D", f"{np.abs(A @ v.x**2).max():.0e}", "anomalous sum", round(float(v.an[on] @ v.x**2), 2), "(negative)", "; free sizes", len(on) - np.linalg.matrix_rank(A) - 1, "; extra U(1)s", left(v, on)[0], "; smallest over largest", round(float(v.x.min()), 2))
    print("F terms, any even field, with 3 to", top, "fields", [len(v.monos(on, k, v.even)) for k in range(2, int(top))], "; least term of the fields on alone (the constant)", G.least(v, on, (), cap=40, tl=20)[0])
    for k, z in B.ALL.items(): print("  ", k, "pairs odd", B.ladder(v, G.sel(v, z, 1), G.sel(v, B.neg(z), 1)), "even", B.ladder(v, G.sel(v, z, 0), [b for b in G.sel(v, B.neg(z), 0) if b != v.t[2]]), "of", len(G.sel(v, B.neg(z), 1)), len([b for b in G.sel(v, B.neg(z), 0) if b != v.t[2]]), flush=True)
    for key, (a, b) in B.hsect(v).items(): print("   hidden, weights of norm", key, "against", len(b), "orders", B.ladder(v, a, b))
    q = sorted((G.least(v, on, (a, v.t[2]), tl=2) for a in G.sel(v, (0, 0, 1, -3), 0)), key=lambda z: z[0] if z[1] else 99)[:3]; print("the Higgs of the top gets its first mass with", [n for n, _ in q], "values")
    u = v.extra[0][0]; n = {k: dict(C(np.round(v.X[G.sel(v, tuple(v.o * x for x in z), 1)] @ u, 3).tolist())) for k, z in B.KIND.items()}; odd = [a for a in np.nonzero(v.neu & (v.p == 1) & ~v.ch)[0]]; print("extra U(1): charges of the odd families", n, "; of the Higgs of the top", round(float(v.X[v.t[2]] @ u), 3), "; neutral odd fields charged", dict(C(np.round(v.X[odd] @ u, 3).tolist())), "; neutral even", dict(C(np.round(v.X[v.even] @ u, 3).tolist())))


COM = dict(dilaton=dilaton, brake=brake, rule=rule, look=lambda *a: look(*a) and None, allon=allon, parities=parities, choices=choices, search=search, point=point, bound=bound, sextets=sextets, heavy=heavy, sizes=sizes, allsizes=allsizes, why67=why67, forces=forces)
if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True); COM[sys.argv[1]](*sys.argv[2:])
    _ = (itertools, json, time)
