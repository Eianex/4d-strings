# ruff: noqa: E501, E731, E741, N803, N806
"""build-vac24: D = F = 0 directions of string N24 and of its class (report build-vac24.md)

Needs build_freeweak.py and build_freeweak_strings.txt (branch build-noexo) in local/onetest/other.  N = number of the string in that list (24, 34, 8 ...)
fields N            : neutral scalars by box and forces, mass products of the extra pairs with one of them
ways N MOST KINDS    : products of up to MOST fields that marry the extra pairs
find N WANT ORDER MOST SECONDS CLOCK SIZE : a direction with D = F = 0 that marries the wanted pairs
most N WANT ORDER TOP SECONDS CLOCK : greatest number of pairs married together
ladder N ORDER SECONDS WANT ...     : the same for several lists
hunt N WANT NEED ORDER SECONDS CLOCK SEED FORCE (d:2/d:8/L:6,7 = rows that must be among the married ones) : many directions, with the pattern of each
danger N SET SET ... : signs of the light coloured scalars, and the odd scalars along each set
powers N FIELDS MOST SEEDS          : masses in a direction by powers of one size
lifts N EXTRA        : which Yukawa products exist with any neutral fields
twin N              : scalars against fermions with the same hidden charges and labels
"""
import ast
import collections
import itertools
import pickle
import re
import sys
import time

import numpy as np

sys.path.append("local/onetest/other")
import build_freeweak as FW
import build_weakthree as K3

C = collections.Counter
KIND = K3.KIND


def load(n):
    line = next(x for x in open("local/onetest/other/build_freeweak_strings.txt") if x.startswith(f"{n} |"))
    z = ast.literal_eval(re.search(r"labels (\(.*?\))", line)[1])
    S = np.array(ast.literal_eval(line.split("place36 ")[1].split(" | ")[0])) / 36
    lk = [(b + 1, FW.locked(z[b])) for b in (1, 2) if FW.locked(z[b])]
    return FW.string(z, lk, S)


class Str(K3.Str):
    """as in build_weakthree.py, for a string of the new lattice"""
    def __init__(self, n):
        look, get = K3.W.look, K3.W.load
        K3.W.load, K3.W.look = (lambda: [n]), (lambda n: [load(n)[:2]])
        try:
            super().__init__("0:0")
        finally:
            K3.W.load, K3.W.look = get, look
        self.wr = np.eye(33)                                              # nothing of ours to break: any neutral field will do as first one


K3.Str = Str


def fields(n):
    st = Str(int(n))
    o = st.o
    print("string", n, "forces", [a for a, _ in st.names], "lock rank", np.linalg.matrix_rank(o.H, tol=1e-6), "neutral", len(st.neutral), "scalars", len(st.p))
    c = C()
    for a in st.neutral:
        c[int(st.box[a]), st.born(st.box[a], st.z[a]), st.rep(st.p[a])] += 1
    for k, v in sorted(c.items()):
        print("   ", v, *k[1:])
    F = o.p.F
    for k in KIND:
        print(k, "rows", [(st.born((12 - int(o.s.out["f"][2][i, 0])) % 12, st.fz[i]), st.rep(st.fp[i]), bool(st.chir[i])) for i in F[k]])
        print("   ~", [(st.born((12 - int(o.s.out["f"][2][i, 0])) % 12, st.fz[i]), st.rep(st.fp[i]), bool(st.chir[i])) for i in F["~" + k]])
        for (i, j), v in sorted(st.mass(F[k], F["~" + k], st.neutral).items()):
            print("     ", list(F[k]).index(i), list(F["~" + k]).index(j), [(int(a), st.rep(st.p[a])) for a in v])
    U, D, m = K3.doublets(st, [])
    print("H_u", [(st.born(st.box[i], st.z[i]), st.rep(st.p[i])) for i in U])
    print("H_d", [(st.born(st.box[i], st.z[i]), st.rep(st.p[i])) for i in D])


def ways(n, most="5", kinds="QdL"):
    """products of neutral fields, free of D and F by themselves, that marry each extra pair: number by (row, column) and order; rank they allow order by order"""
    t0, st = time.time(), Str(int(n))
    cut = K3.twins(st, st.neutral) + K3.small(st, st.neutral)
    bad = {frozenset(c) for c in cut}
    print("sets that cannot be on together", dict(C(len(c) for c in cut)), round(time.time() - t0), "s", flush=True)
    for k in kinds:
        m = K3.options(st, k, int(most), bad)
        cols = {}
        for (r, c), v in m.items():
            for x in v:
                cols.setdefault(c, C())[r, len(x) + 2] += 1
        print(k, "columns", len(st.o.p.F["~" + k]), round(time.time() - t0), "s")
        for c in range(len(st.o.p.F["~" + k])):
            print("    column", c, "{(row, order): products}", dict(sorted(cols.get(c, {}).items(), key=lambda x: (x[0][1], x[0][0]))))
        for q in range(3, int(most) + 1):
            e = {(st.o.p.F[k][r], st.o.p.F["~" + k][c]): (3, 0) for (r, c), v in m.items() if any(len(x) + 2 <= q for x in v)}
            print("    rank allowed up to order", q, K3.rank(st.o.p.F[k], st.o.p.F["~" + k], e)[0], flush=True)


def summary(st, on, most=6):
    """light content with ON: pairs left of each kind, H_u and H_d left, left U(1) and roots of ours and hidden"""
    F = st.o.p.F
    out = {k: len(F["~" + k]) - K3.rank(F[k], F["~" + k], K3.insert(st, F[k], F["~" + k], on, most))[0] for k in KIND}
    U, D, m = K3.doublets(st, on, most)
    h = K3.rank(U, D, m)[0]
    left = 22 - int(np.linalg.matrix_rank(np.vstack([st.p[on], st.S, st.o.H]), tol=1e-6))
    return out, (len(U) - h, len(D) - h), left


def find(n, want="Q,d-0,L", order="4", most="6", seconds="90", clock="20", size="1", show="1"):
    """least set (integer program) with D = F = 0 up to MOST fields that gives one product of up to ORDER fields to every column of the kinds WANTED ("d-0": every column but 0, and no product at all up to MOST for column 0: its H_u stays light)"""
    t0, st = time.time(), Str(int(n))
    cuts = [tuple(c) for c in K3.twins(st, st.neutral) + K3.small(st, st.neutral)]
    bad, mass = {frozenset(c) for c in cuts}, []
    for w in want.split(","):
        k, _, out = w.partition("-")
        m = K3.options(st, k, int(most) if out else int(order), bad)
        if out:
            cuts += list({tuple(sorted(set(x))) for (r, c), v in m.items() if c == int(out) for x in v})
        mass.append({(r, c): [x for x in v if len(x) + 2 <= int(order)] for (r, c), v in m.items() if not out or c != int(out)})
    cuts = [c for c in cuts if not any(d != c and set(d) < set(c) for d in cuts if len(d) < len(c))]
    print("cuts", dict(C(len(c) for c in cuts)), round(time.time() - t0), "s", flush=True)
    k = 0
    while time.time() - t0 < float(seconds):
        k += 1
        status, on, u = K3.solve(st, [], [], cuts, mass=mass, limit=float(clock), unit=.02, size=bool(int(size)))
        if on is None:
            print("no set, status", status, "(2 = none exists, 1 = clock); rounds", k, round(time.time() - t0), "s")
            return None
        b = K3.terms(st, on, int(most))
        new = {tuple(sorted(set(x))) for x, _ in b}
        if new:
            cuts += [c for c in new if not any(set(d) < set(c) for d in new if d != c)]
            continue
        print("SET", on, "sizes", [round(x, 3) for x in u], "fields", len(on), "least" if status == 0 and int(size) else "not proved least", "rounds", k, round(time.time() - t0), "s | pairs left, (H_u, H_d), extra U(1)", summary(st, on, int(most)), flush=True)
        if int(show):
            K3.report(st, on, u, int(most))
        return on, u
    print("clock, rounds", k, "cuts", len(cuts))


def program(st, mass, must, cuts, ban=(), unit=.02, limit=20, size=.01, force=()):
    """MILP: sum u p = 0, u > UNIT where on, no set of CUTS, at most one product per column and per row of each kind; columns of MUST = (kind, column) have one; most columns first, then fewest fields.  (status, on, u, married, bound)"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_matrix
    N = [int(a) for a in st.neutral]
    n, at = len(N), {a: k for k, a in enumerate(N)}
    prod = [(q, r, c, s) for q, m in enumerate(mass) for (r, c), v in m.items() for s in v if all(a in at for a in s)]
    I, J, V, lo, hi = [], [], [], [], []

    def row(d, a, b):
        I.extend([len(lo)] * len(d))
        J.extend(d)
        V.extend(d.values())
        lo.append(a)
        hi.append(b)
    for x in np.round(st.p[N].T, 9):
        if np.abs(x).max() > 1e-9:
            row({k: v for k, v in enumerate(x) if v}, 0, 0)
    for k in range(n):
        row({k: 1, n + k: -1}, -np.inf, 0)
        row({k: -1, n + k: unit}, -np.inf, 0)
    for c in cuts:
        row({n + at[a]: 1 for a in c}, -np.inf, len(c) - 1)
    g = collections.defaultdict(dict)
    for k, (q, r, c, s) in enumerate(prod):
        for a in set(s):
            row({2 * n + k: 1, n + at[a]: -1}, -np.inf, 0)
        g[q, "c", c][2 * n + k] = 1
        g[q, "r", r][2 * n + k] = 1
    for (q, w, c), d in g.items():
        row(d, 1 if w == "c" and (q, c) in must else 0, 1)
    for q, rows in force:                                                 # at least one of these rows is married
        d = {}
        for x in rows:
            d |= g.get((q, "r", x), {})
        row(d, 1, np.inf)
    if any((q, "c", c) not in g for q, c in must):
        return 2, None, None, None, None
    tot = 2 * n + len(prod)
    up = np.ones(tot)
    for a in ban:
        up[at[a]] = up[n + at[a]] = 0
    r = milp(np.r_[np.zeros(n), np.ones(n) * size, -np.ones(len(prod))], constraints=LinearConstraint(csr_matrix((V, (I, J)), (len(lo), tot)), lo, hi), integrality=np.r_[np.zeros(n), np.ones(tot - n)], bounds=Bounds(0, up), options=dict(time_limit=limit))
    if r.x is None:
        return r.status, None, None, None, None
    on = [N[k] for k in range(n) if r.x[n + k] > .5]
    got = sorted((prod[k][0], prod[k][2]) for k in range(len(prod)) if r.x[2 * n + k] > .5)
    return r.status, on, [float(r.x[at[a]]) for a in on], got, -r.mip_dual_bound


def most(n, want="Q!,d-0,L", order="4", top="6", seconds="90", clock="20", show="0", keep=None):
    """greatest number of columns married together with D = F = 0 up to TOP fields; "Q!": its columns are obligatory; "d-0": as in find"""
    t0, st = time.time(), keep or Str(int(n))
    if not hasattr(st, "cuts"):
        st.cuts = [tuple(c) for c in K3.twins(st, st.neutral) + K3.small(st, st.neutral)]
        st.opt = {}
    bad, cuts, mass, must = {frozenset(c) for c in st.cuts}, list(st.cuts), [], set()
    for q, w in enumerate(want.split(",")):
        k, _, out = w.rstrip("!").partition("-")
        if k not in st.opt:
            st.opt[k] = K3.options(st, k, int(top), bad)
        m = st.opt[k]
        if out:
            cuts += list({tuple(sorted(set(x))) for (r, c), v in m.items() if c == int(out) for x in v})
        mass.append({(r, c): [x for x in v if len(x) + 2 <= int(order)] for (r, c), v in m.items() if not out or c != int(out)})
        if w.endswith("!"):
            must |= {(q, c) for c in range(len(st.o.p.F["~" + k])) if str(c) != out}
    cuts = [c for c in cuts if not any(d != c and set(d) < set(c) for d in cuts if len(d) < len(c))]
    k, proved = 0, True
    while time.time() - t0 < float(seconds):
        k += 1
        status, on, u, got, bound = program(st, mass, must, cuts, limit=float(clock))
        if on is None:
            print(want, "order", order, "| no set, status", status, "(2 = none exists, 1 = clock) | rounds", k, round(time.time() - t0), "s", flush=True)
            return None
        proved &= status == 0
        new = {tuple(sorted(set(x))) for x, _ in K3.terms(st, on, int(top))}
        if new:
            cuts += [c for c in new if not any(set(d) < set(c) for d in new if d != c)]
            continue
        print(want, "order", order, "| married", len(got), got, "| bound", round(bound, 2), "proved" if proved and status == 0 else "clock", "| fields", len(on), on, "sizes", [round(x, 3) for x in u], "| pairs left, (H_u, H_d), U(1) left", summary(st, on, int(top)), "| rounds", k, round(time.time() - t0), "s", flush=True)
        if int(show):
            K3.report(st, on, u, int(top))
        return on, u
    print(want, "clock, rounds", k, flush=True)


def orders(st, pA, zA, pB, zB, on, most, pH=None, zH=None):
    """{(a, b[, h]): (number of fields, number of products)} least product A B [H] phi^k with fields of ON"""
    wp = np.round(72 * st.p).astype(int)
    by = collections.defaultdict(list)
    base = 2 if pH is None else 3
    for n in range(most - base + 1):
        for s in itertools.combinations_with_replacement(on, n):
            by[tuple((-wp[list(s)].sum(0)).tolist()) if n else (0,) * 33].append(s)
    out = {}
    H = [None] if pH is None else range(len(pH))
    for a, b, h in itertools.product(range(len(pA)), range(len(pB)), H):
        w = np.round(72 * (pA[a] + pB[b] + (0 if h is None else pH[h]))).astype(int)
        for s in by.get(tuple(w.tolist()), ()):
            z = [zA[a], zB[b], *([] if h is None else [zH[h]]), *st.z[list(s)]]
            if st.ok(np.array(z)):
                k = (a, b) if h is None else (a, b, h)
                n, c = out.get(k, (len(s), 0))
                if n == len(s):
                    out[k] = n, c + 1
    return out


def null(M, n):
    """N rows: orthonormal states left without mass"""
    return np.linalg.svd(M, full_matrices=True)[0].T[len(M) - n:] if n else np.zeros((0, len(M)))


def partners(st):
    """scalar doublets H_u, H_d in the order of their partners ~d, d"""
    U, D, _ = K3.doublets(st, [])
    O = np.linalg.qr(st.S.T)[0].T
    key = lambda p, z: (tuple((np.round(72 * (p - (O @ p) @ O), 2) + 0.).tolist()), tuple(z.tolist()))
    def match(f, sc):
        free, out = list(sc), []
        for i in f:
            j = next(x for x in free if key(st.p[x], st.z[x]) == key(st.fp[i], st.fz[i]))
            free.remove(j)
            out.append(j)
        return out
    return match(st.o.p.F["~d"], U), match(st.o.p.F["d"], D)


def lifts(n, extra="3", higgs="1"):
    """Yukawa products with up to EXTRA neutral fields (any of them, free of D and F by themselves): {(row, column, H)} order by order; HIGGS: how many H_u are tried, from the first (in string 24 the first is the top's); 0 = all"""
    st = Str(int(n))
    F, c, N = st.o.p.F, st.o.p.g * st.S[3], [int(a) for a in st.neutral]
    bad = {frozenset(x) for x in K3.twins(st, N) + K3.small(st, N)}
    Ht, Dt = partners(st)
    wp, h = np.round(72 * st.p).astype(np.int64), np.random.default_rng(3).integers(-2**40, 2**40, 33)
    born = lambda i: st.born((12 - int(st.o.s.out["f"][2][i, 0])) % 12, st.fz[i])
    print("Q", [born(i) for i in F["Q"]], "u", [born(i) for i in F["u"]], "L", [born(i) for i in F["L"]], "e", [born(i) for i in F["e"]])
    for w, A, B, H, sa, sh in (("up", F["Q"], F["u"], Ht[:int(higgs) or None], 0., 0.), ("down", F["Q"], F["d"], Dt, c, 0.), ("lepton", F["L"], F["e"], Dt, 0., c)):
        T = [(a, b, x, np.round(72 * (st.fp[i] - sa + st.fp[j] + st.p[k] - sh)).astype(np.int64) @ h, np.array([st.fz[i], st.fz[j], st.z[k]])) for a, i in enumerate(A) for b, j in enumerate(B) for x, k in enumerate(H)]
        for m in range(int(extra) + 1):
            s = np.array(list(itertools.combinations_with_replacement(N, m))).astype(int) if m else np.zeros((1, 0), int)
            q = (wp @ h)[s].sum(1) if m else np.zeros(1, np.int64)
            o = np.argsort(q)
            hit = collections.defaultdict(list)
            for a, b, x, t, z in T:
                lo, hi = np.searchsorted(q[o], -t, "left"), np.searchsorted(q[o], -t, "right")
                for k in o[lo:hi]:
                    u = sorted(set(s[k].tolist()))
                    if not any(frozenset(y) in bad for g in range(1, len(u) + 1) for y in itertools.combinations(u, g)) and st.ok(np.vstack([z, st.z[s[k]]]) if m else z):
                        hit[a, b, x].append(tuple(s[k].tolist()))
            print(w, "with", m, "neutral fields:", {k: (len(v), v[:3]) for k, v in sorted(hit.items())}, flush=True)


def pattern(st, on, top=6, seeds=2, E=(.1, .05), mass=None):
    """light content and exponents of e (one size for every neutral field) of the singular values of the married pairs and of the up, down and lepton matrices of the light families.  Coefficients: random numbers of order one; (H_u, H_d) get the matrix of their partners (~d, d)"""
    F, c = st.o.p.F, st.o.p.g * st.S[3]
    if not hasattr(st, "pair"):
        st.pair = partners(st)
    Ht, Dt = st.pair
    M = {k: orders(st, st.fp[F[k]], st.fz[F[k]], st.fp[F["~" + k]], st.fz[F["~" + k]], on, min(top, 6)) for k in KIND if len(F["~" + k])}
    Y = {"up": orders(st, st.fp[F["Q"]], st.fz[F["Q"]], st.fp[F["u"]], st.fz[F["u"]], on, top, st.p[Ht], st.z[Ht]),
         "down": orders(st, st.fp[F["Q"]] - c, st.fz[F["Q"]], st.fp[F["d"]], st.fz[F["d"]], on, top, st.p[Dt], st.z[Dt]),
         "lepton": orders(st, st.fp[F["L"]], st.fz[F["L"]], st.fp[F["e"]], st.fz[F["e"]], on, top, st.p[Dt] - c, st.z[Dt])}
    shape = {"up": (len(F["Q"]), len(F["u"]), len(Ht)), "down": (len(F["Q"]), len(F["d"]), len(Dt)), "lepton": (len(F["L"]), len(F["e"]), len(Dt))}
    res, made = collections.defaultdict(list), {}

    def fill(d, sh, rng, e):
        T = np.zeros(sh)
        for k, (m, q) in d.items():
            T[k] = rng.uniform(.5, 1.5) * rng.choice([-1, 1]) * np.sqrt(q) * e**m
        return T
    for seed in range(seeds):
        val = collections.defaultdict(list)
        for e in E:
            rng, K, B, left = np.random.default_rng(seed), {}, {}, {}
            for k in KIND:
                T = fill(M.get(k, {}), (len(F[k]), len(F["~" + k])), rng, e)
                sv = np.linalg.svd(T, compute_uv=False) if T.size else np.zeros(0)
                r = int((sv > 1e-10).sum())
                K[k], B[k] = null(T, len(F[k]) - r), null(T.T, len(F["~" + k]) - r)
                val["pairs " + k].append(sv[:r])
            Hu, Hd = B["d"], K["d"]
            for w, A, b, H in (("up", K["Q"], K["u"], Hu), ("down", K["Q"], K["d"], Hd), ("lepton", K["L"], K["e"], Hd)):
                T = np.einsum("ia,jb,hc,abc->ijh", A, b, H, fill(Y[w], shape[w], rng, e))
                if T.size:
                    mix = np.random.default_rng(99).normal(size=T.shape[2])
                    u, sv, _ = np.linalg.svd(T @ mix / np.linalg.norm(mix))
                    val[w].append(sv)
                    left[w] = u[:, 0] @ A if sv[0] > 1e-9 else None
                    if w != "up" and mass is not None:                    # each light H_d alone, from the lowest mass^2 at the origin up
                        x, R = np.linalg.eigh((H * mass) @ H.T)
                        for q in range(len(x)):
                            u, sv, _ = np.linalg.svd(T @ R[:, q])
                            part = (R[:, q] @ H)**2                       # named by its composition: one partner, or a mixture
                            name = f"H_d {part.argmax()}" if part.max() > .97 else "H_d mixture"
                            val[w, name].append(sv)
                            if w == "down":
                                val["mass", name].append(x[q:q + 1])
                            if w == "down" and sv[0] > 1e-9 and left.get("up") is not None:
                                val["top-bottom", name].append(np.array([abs(left["up"] @ (u[:, 0] @ A))]))
            if left.get("up") is not None and left.get("down") is not None:
                val["top-bottom"].append(np.array([abs(left["up"] @ left["down"])]))
            if e == E[0] and seed == 0:
                made = {k: (v**2).sum(0).round(2).tolist() for k, v in (*K.items(), ("H_u", Hu))}
        for k, (x, y) in ((k, v) for k, v in val.items() if len(v) == 2):
            if k[0] == "mass":
                res[k].append((None, np.round(x, 4).tolist()))
                continue
            res[k].append(([None if min(p, q) < 1e-9 else round(float(np.log(p / q) / np.log(E[0] / E[1])), 1) for p, q in zip(x, y, strict=True)], np.round(x, 5).tolist()))
    light = {k: (len(made[k]) and round(sum(made[k])), len(F["~" + k]) - len(F[k]) + round(sum(made[k]))) for k in KIND}
    return light, dict(res), made


def born(st, i):
    return st.born((12 - int(st.o.s.out["f"][2][i, 0])) % 12, st.fz[i])


def powers(n, on, top="7", seeds="3", mass=""):
    """MASS: mass^2 at the origin of the H_d, in the order of their partners d (from danger); then also the pattern with each light H_d alone"""
    st, on = Str(int(n)), [int(x) for x in on.split(",")]
    light, res, made = pattern(st, on, int(top), int(seeds), mass=np.array([float(x) for x in mass.split(",")]) if mass else None)
    F = st.o.p.F
    print("string", n, "on", on, "| light (fields, antifields)", light)
    for k, v in made.items():
        X = [st.born(st.box[i], st.z[i]) for i in st.pair[0]] if k == "H_u" else [born(st, i) for i in F[k]]
        print("     light", k, [(X[i], i, w) for i, w in enumerate(v) if w > .02])
    for k, v in res.items():
        print("   ", k, "exponents", [a for a, _ in v], "| values at 0.1", [b for _, b in v] if k[0] in ("mass", "top-bottom") or k == "top-bottom" else v[0][1], flush=True)


def hunt(n, want="Q!,d-0,L", need="143;144;164;191", order="4", seconds="95", clock="10", seed="0", force="-"):
    """many directions: as most(), with one of the sets NEED on (a,b;c ...), and a random price for every field so that they differ; light content and pattern of each, kept in local/vac24_N_SEED.pkl"""
    t0, st, rng = time.time(), Str(int(n)), np.random.default_rng(int(seed))
    bad0 = [tuple(c) for c in K3.twins(st, st.neutral) + K3.small(st, st.neutral)]
    bad, cuts, mass, must = {frozenset(c) for c in bad0}, list(bad0), [], set()
    for q, w in enumerate(want.split(",")):
        k, _, out = w.rstrip("!").partition("-")
        m = K3.options(st, k, 6 if out else int(order), bad)
        if out:
            cuts += list({tuple(sorted(set(x))) for (r, c), v in m.items() if c == int(out) for x in v})
        mass.append({(r, c): [x for x in v if len(x) + 2 <= int(order)] for (r, c), v in m.items() if not out or c != int(out)})
        if w.endswith("!"):
            must |= {(q, c) for c in range(len(st.o.p.F["~" + k])) if str(c) != out}
    for g in need.split("/") if need != "-" else ():                      # one product per group G1/G2, each a;b,c
        mass.append({(0, 0): [tuple(int(x) for x in a.split(",")) for a in g.split(";")]})
        must.add((len(mass) - 1, 0))
    cuts = [c for c in cuts if not any(d != c and set(d) < set(c) for d in cuts if len(d) < len(c))]
    names, got_all, k = [w.rstrip("!").partition("-")[0] for w in want.split(",")], [], 0
    force = [(names.index(x.split(":")[0]), [int(y) for y in x.split(":")[1].split(",")]) for x in force.split("/")] if force != "-" else []
    while time.time() - t0 < float(seconds):
        k += 1
        status, on, u, got, bound = program(st, mass, must, cuts, limit=float(clock), size=.01 * (1 + 4 * rng.random(len(st.neutral))), force=force)
        if on is None:
            print("no set, status", status, "rounds", k, round(time.time() - t0), "s", flush=True)
            break
        new = {tuple(sorted(set(x))) for x, _ in K3.terms(st, on, 6)}
        if new:
            cuts += [c for c in new if not any(set(d) < set(c) for d in new if d != c)]
            continue
        light, res, _ = pattern(st, on)
        got_all.append((on, u, light, res))
        print("married", len(got) - need.count("/") - (need != "-"), "fields", len(on), on, "| extra", {a: b[1] for a, b in light.items()}, "|", {a: res[a][0][0] for a in ("up", "down", "lepton") if a in res}, "| top-bottom overlap at 0.1", [x[1] for x in res.get("top-bottom", ())], "| round", k, round(time.time() - t0), "s", flush=True)
        cuts.append(tuple(on))
    print("rounds", k, "directions", len(got_all), "cuts", len(cuts))
    pickle.dump(got_all, open(f"local/vac24_{n}_{seed}.pkl", "wb"))


def danger(n, *sets):
    """at the origin, by the rule of order twelve (g^2 M_s^2): mass^2 of every scalar that feels our forces and stays light in the SETS (partners of the light fermions), and what each set does to the scalars of the odd boxes: start, sum K phi^2 / sum phi^2, and sum phi^2 at which one turns negative; best sizes of the same fields with D = 0"""
    from scipy.optimize import linprog
    st = Str(int(n))
    s, o = st.o.s, st.o
    FW.relabel(s, o)
    T12 = FW.rule12()
    Q = T12.Rule12(s)
    m, _ = T12.O.rule_masses(s, Q)
    at = collections.defaultdict(list)
    for i in np.flatnonzero(Q.hand != 0):
        at[st.key(Q.p[i]), tuple(Q.r[i].tolist())].append(int(i))

    def pos(a):
        """row of the rule for chiral field a of st"""
        v = at[st.key(st.p[a]), tuple(st.z[a].tolist())] or at[st.key(-st.p[a]), tuple((-st.z[a]).tolist())]
        assert len(v) == 1
        return v[0]
    lab, F = np.round(2 * st.p @ st.S.T).astype(int), o.p.F
    L = {q: np.round(2 * st.fp[F[q][0]] @ st.S.T).astype(int) for q in F if len(F[q])}
    O = np.linalg.qr(st.S.T)[0].T
    key = lambda p, z: (tuple((np.round(72 * (p - (O @ p) @ O), 2) + 0.).tolist()), tuple(z.tolist()))
    name = {}
    print("string", n, "| mass^2 at the origin of the scalar partners, field by field (fermion: scalar)")
    for f, g in (("u", "Q"), ("Q", "u"), ("Q", "e"), ("L", "d"), ("d", "H_d"), ("~d", "H_u")):
        sc = st_doublets(st)[g] if g.startswith("H") else np.flatnonzero((lab == L[g]).all(1))
        out = []
        for a, i in enumerate(F[f]):
            j = next(x for x in sc if key(st.p[x], st.z[x]) == key(st.fp[i], st.fz[i]))
            out.append((a, born(st, i), round(float(m[pos(j)]), 4)))
        name[f, g] = out
        print("    ", f, ":", g, out)
    print("     lowest neutral", sorted(round(float(m[pos(a)]), 4) for a in st.neutral)[:12])
    odd = np.flatnonzero(Q.hand == 0)
    start = np.array([m[i] for i in odd])
    lb = np.round(2 * Q.p[odd] @ st.S.T).astype(int)
    lock = np.abs(Q.p[odd] @ o.H.T).max(1) > 1e-6
    print("     odd scalars", dict(sorted(C((round(float(x), 4), "ours" if l.any() else "no charge of ours", "lock" if k else "") for x, l, k in zip(start, lb, lock, strict=True)).items())))
    K = np.array([Q.contact(i, np.array([pos(a) for a in st.neutral])) for i in odd])
    if not np.abs(K).max():
        print("no contact")
    N = {int(a): k for k, a in enumerate(st.neutral)}
    print("     K by neutral field: least", sorted(C(np.round(K.min(0), 3).tolist()).items()))
    for one in sets:
        on = [int(x) for x in one.split(",")]
        k, P = K[:, [N[a] for a in on]], st.p[on].T
        P, q = P[np.abs(P).max(1) > 1e-9], len(on)
        # sizes: greatest sum phi^2 / worst fall: max t with start + X K u >= 0 -> LP in y = X u, sum y greatest
        r = linprog(-np.ones(q), A_ub=np.vstack([-k, .01 * np.ones((q, q)) - np.eye(q)]), b_ub=np.r_[start, np.zeros(q)], A_eq=P, b_eq=np.zeros(len(P)), bounds=[(0, None)] * q, method="highs")
        t = linprog(np.r_[np.zeros(q), -1], A_ub=np.hstack([-k, np.ones((len(k), 1))]), b_ub=np.zeros(len(k)), A_eq=np.vstack([np.c_[P, np.zeros(len(P))], np.r_[np.ones(q), 0]]), b_eq=np.r_[np.zeros(len(P)), 1], bounds=[(.01, None)] * q + [(None, None)], method="highs")
        print("  SET", on)
        if t.x is not None:
            u = t.x[:q]
            f = k @ u
            cross = min((float(a / -b) for a, b in zip(start, f, strict=True) if b < -1e-9), default=None)
            print("     flattest sizes (each at least 1/100): worst K", round(-t.fun, 4), "| sizes", dict(zip(on, u.round(3).tolist(), strict=True)), "| an odd scalar turns negative at sum phi^2 =", cross and round(cross, 4), "| slope of the origin, mean mass^2", round(float(sum(x * m[pos(a)] for x, a in zip(u, on, strict=True))), 4))
        else:
            print("     no sizes with each at least 1/100")
        print("     greatest sum phi^2 with no odd scalar negative, each field at least 1/100:", "no limit" if r.status == 3 else (round(-r.fun, 4), dict(zip(on, r.x.round(4).tolist(), strict=True))) if r.x is not None else r.message, flush=True)


def st_doublets(st):
    U, D, _ = K3.doublets(st, [])
    return {"H_u": U, "H_d": D}


def ladder(n, order="4", seconds="25", *wants):
    st = Str(int(n))
    for w in wants or ("Q!", "L", "d-0", "d", "Q!,L", "Q!,d-0", "Q!,d-0,L", "Q!,d,L"):
        most(n, w, order, "6", seconds, "15", "0", st)


if __name__ == "__main__":
    {"fields": fields, "ways": ways, "find": find, "most": most, "powers": powers, "lifts": lifts, "hunt": hunt, "danger": danger, "ladder": ladder, "twin": K3.twin, "whole": K3.whole, "choices": K3.choices}[sys.argv[1]](*sys.argv[2:])
