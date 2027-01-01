# ruff: noqa: E501, E731, E741, N803, N806
"""build-vac24: D = F = 0 directions of string N24 and of its class (report build-vac24.md)

Needs build_freeweak.py and build_freeweak_strings.txt (branch build-noexo) in local/onetest/other.  N = number of the string in that list (24, 34, 8 ...)
fields N            : neutral scalars by box and forces, mass products of the extra pairs with one of them
ways N MOST KINDS    : products of up to MOST fields that marry the extra pairs
find N WANT ORDER MOST SECONDS CLOCK SIZE : a direction with D = F = 0 that marries the wanted pairs
most N WANT ORDER TOP SECONDS CLOCK : greatest number of pairs married together
ladder N ORDER SECONDS WANT ...     : the same for several lists
powers N FIELDS MOST SEEDS          : masses in a direction by powers of one size
twin N              : scalars against fermions with the same hidden charges and labels
"""
import ast
import collections
import itertools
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


def program(st, mass, must, cuts, ban=(), unit=.02, limit=20, size=.01):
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


def powers(n, on, most="7", seeds="5"):
    """masses by powers of one size e of every neutral field: exponents of the singular values of the up, down and lepton matrices of the light families, and of the masses of the married pairs.  Coefficients: random numbers of order one; H_u, H_d get the matrix of their partners ~d, d.  MOST: fields in a product, all counted"""
    st = Str(int(n))
    on, top, F = [int(x) for x in on.split(",")], int(most), st.o.p.F
    U, D, _ = K3.doublets(st, [])
    c = st.o.p.g * st.S[3]
    key = lambda p, z: (tuple(np.round(72 * (p - sum((p @ v) * v for v in np.linalg.qr(st.S.T)[0].T)), 2) + 0.), tuple(z.tolist()))
    def match(f, sc):
        """position in SC of the twin of each fermion F, one to one"""
        free, out = list(sc), []
        for i in f:
            j = next(x for x in free if key(st.p[x], st.z[x]) == key(st.fp[i], st.fz[i]))
            free.remove(j)
            out.append(j)
        return out
    Ht, Dt = match(F["~d"], U), match(F["d"], D)                          # doublets in the order of their partners
    M = {k: orders(st, st.fp[F[k]], st.fz[F[k]], st.fp[F["~" + k]], st.fz[F["~" + k]], on, min(top, 6)) for k in KIND}
    Y = {"up": orders(st, st.fp[F["Q"]], st.fz[F["Q"]], st.fp[F["u"]], st.fz[F["u"]], on, top, st.p[Ht], st.z[Ht]),
         "down": orders(st, st.fp[F["Q"]] - c, st.fz[F["Q"]], st.fp[F["d"]], st.fz[F["d"]], on, top, st.p[Dt], st.z[Dt]),
         "lepton": orders(st, st.fp[F["L"]], st.fz[F["L"]], st.fp[F["e"]], st.fz[F["e"]], on, top, st.p[Dt] - c, st.z[Dt])}
    print("string", n, "on", on, "| products: up", len(Y["up"]), dict(C(v[0] for v in Y["up"].values())), "down", dict(C(v[0] for v in Y["down"].values())), "lepton", dict(C(v[0] for v in Y["lepton"].values())))
    E, res = (.1, .05), collections.defaultdict(list)
    for seed in range(int(seeds)):
        val = collections.defaultdict(list)
        for e in E:
            rng, K, B = np.random.default_rng(seed), {}, {}
            def fill(d, shape, rng=rng, e=e):
                T = np.zeros(shape)
                for k, (m, q) in d.items():
                    T[k] = rng.uniform(.5, 1.5) * rng.choice([-1, 1]) * np.sqrt(q) * e**m
                return T
            for k in KIND:
                T = fill(M[k], (len(F[k]), len(F["~" + k])))
                sv = np.linalg.svd(T, compute_uv=False) if T.size else np.zeros(0)
                r = int((sv > 1e-11).sum())
                K[k], B[k] = null(T, len(F[k]) - r), null(T.T, len(F["~" + k]) - r)
                val["pairs " + k].append(sv[:r])
            Hu, Hd = B["d"], K["d"]
            for w, A, b, H in (("up", K["Q"], K["u"], Hu), ("down", K["Q"], K["d"], Hd), ("lepton", K["L"], K["e"], Hd)):
                shape = {"up": (len(F["Q"]), len(F["u"]), len(U)), "down": (len(F["Q"]), len(F["d"]), len(D)), "lepton": (len(F["L"]), len(F["e"]), len(D))}[w]
                T = np.einsum("ia,jb,hc,abc->ijh", A, b, H, fill(Y[w], shape))
                if T.size:
                    mix = np.random.default_rng(99).normal(size=T.shape[2])
                    val[w, "H any mixture"].append(np.linalg.svd(T @ mix / np.linalg.norm(mix), compute_uv=False))
                    # the Higgs that couples most: first singular direction of T seen as H -> matrices
                    h = np.linalg.svd(T.reshape(-1, T.shape[2]))[2][0]
                    val[w, "H that couples most"].append(np.linalg.svd(T @ h, compute_uv=False))
        for k, (x, y) in val.items():
            a = [None if min(p, q) < 1e-12 else round(float(np.log(p / q) / np.log(E[0] / E[1])), 1) for p, q in zip(x, y, strict=True)]
            res[k].append((a, np.round(x, 4).tolist()))
        if seed == 0:
            print("   light: Q u d L e", [len(K[k]) for k in KIND], "extra", [len(B[k]) for k in KIND], "H_u", len(Hu), "H_d", len(Hd))
            for nm, v, X, f in (("H_u", Hu, Ht, None), ("Q", K["Q"], None, F["Q"]), ("u", K["u"], None, F["u"]), ("d", K["d"], None, F["d"]), ("L", K["L"], None, F["L"]), ("e", K["e"], None, F["e"])):
                w = (v**2).sum(0) if len(v) else np.zeros(0)
                print("     light", nm, "made of", [((st.born(st.box[X[i]], st.z[X[i]]) if f is None else st.born((12 - int(st.o.s.out["f"][2][f[i], 0])) % 12, st.fz[f[i]])), i, round(float(w[i]), 2)) for i in np.flatnonzero(w > .02)])
    for k, v in res.items():
        print("   ", k, "exponents", [a for a, _ in v][:3], "| values at 0.1", v[0][1], flush=True)


def ladder(n, order="4", seconds="25", *wants):
    st = Str(int(n))
    for w in wants or ("Q!", "L", "d-0", "d", "Q!,L", "Q!,d-0", "Q!,d-0,L", "Q!,d,L"):
        most(n, w, order, "6", seconds, "15", "0", st)


if __name__ == "__main__":
    {"fields": fields, "ways": ways, "find": find, "most": most, "powers": powers, "ladder": ladder, "twin": K3.twin, "whole": K3.whole, "choices": K3.choices}[sys.argv[1]](*sys.argv[2:])
