# ruff: noqa: E501, E731, E741, N803, N806
"""build-vac34: masses at the origin and in a direction D = F = 0 for string 34 (report build-vac34.md)

Needs the local files of build_vac24.py and data/build_exact24.txt (branch build-noexo) as v34/exact24.txt.
masses N SET ...        : exact masses (build-exact24) of the twins of the light fermions, Higgses and fields of each SET; least mean mass^2 with D = 0 on the SET
pieces N                : the mass^2 at the origin of those scalars by pieces: forces, products, trace, odd boxes
absorbed N SET ...      : what the broken U(1)s of the SET absorb: least squares D with m_k^2 + p_k . D = 0 on every field of the SET, and m^2 + p . D of the twins (masses of the origin)
reach N FREE ...        : the same question for every D at once, by a linear program with its certificate
odd N SET SIZES TWINS    : what the odd scalars still give to those twins at given sizes
forces                 : do the three forces meet with what is left
well N SET G2 SEEDS MAX KEEP : energy along the SET with the massive even states switched off as they get heavy (formula A3 of build-stopfall), its lowest point, D there, and m^2 + p . D of the twins at that point

"""
import collections
import re
import sys

import build_vac24 as V
import numpy as np

C = collections.Counter
UNIT = 1 / 48 / np.pi**2                                                  # g^2 M_s^2
PAIRS = (("u", "Q"), ("Q", "u"), ("Q", "e"), ("L", "d"), ("d", "H_d"), ("~d", "H_u"))


class Here:
    """string, counting rule, exact masses, and the row of the rule of every chiral scalar"""
    def __init__(self, n):
        self.st = st = V.Str(int(n))
        self.s, o = st.o.s, st.o
        V.FW.relabel(self.s, o)
        T = V.FW.rule12()
        self.Q = Q = T.Rule12(self.s)
        self.m, comp = T.O.rule_masses(self.s, Q)
        self.e, got = self.m.copy(), np.zeros(len(self.m), bool)
        for x in open("v34/exact24.txt"):
            r = re.match(rf"{n} (\d+) box \d+ \| exact (\S+) rule (\S+)", x)
            if r:
                i = int(r[1])
                assert abs(float(r[3]) - self.m[i]) < 2e-5
                same = (comp == comp[i]) | (comp == comp[Q.conj[i]])
                self.e[same], got[same] = float(r[2]), True
        assert got.all()
        at = collections.defaultdict(list)
        for i in np.flatnonzero(Q.hand != 0):
            at[st.key(Q.p[i]), tuple(Q.r[i].tolist())].append(int(i))
        self.row = []
        for a in range(len(st.p)):
            v = at[st.key(st.p[a]), tuple(st.z[a].tolist())] or at[st.key(-st.p[a]), tuple((-st.z[a]).tolist())]
            assert len(v) == 1
            self.row.append(v[0])
        self.row = np.array(self.row)

    def twins(self):
        """{(fermion, scalar): chiral scalar partner of each fermion of the list}"""
        st, F = self.st, self.st.o.p.F
        lab = np.round(2 * st.p @ st.S.T).astype(int)
        L = {q: np.round(2 * st.fp[F[q][0]] @ st.S.T).astype(int) for q in F if len(F[q])}
        O = np.linalg.qr(st.S.T)[0].T
        key = lambda p, z: (tuple((np.round(72 * (p - (O @ p) @ O), 2) + 0.).tolist()), tuple(z.tolist()))
        out = {}
        for f, g in PAIRS:
            sc = V.st_doublets(st)[g] if g.startswith("H") else np.flatnonzero((lab == L[g]).all(1))
            out[f, g] = [int(next(x for x in sc if key(st.p[x], st.z[x]) == key(st.fp[i], st.fz[i]))) for i in F[f]]
        return out


def masses(n, *sets):
    from scipy.optimize import linprog
    h = Here(n)
    st, r4 = h.st, lambda x: round(float(x), 4)
    print("string", n, "| mass^2 at the origin, (number, box, rule, exact, scalar number of build-exact24)")
    for (f, g), v in h.twins().items():
        print("    ", g, "twin of", f, [(k, st.born(st.box[a], st.z[a]), r4(h.m[h.row[a]]), r4(h.e[h.row[a]]), int(h.row[a])) for k, a in enumerate(v)])
    for one in sets:
        on = [int(x) for x in one.split(",")]
        P, mu, e = st.p[on].T, h.m[h.row[on]], h.e[h.row[on]]
        P = P[np.abs(P).max(1) > 1e-9]
        print("  SET", on, "| (rule, exact)", [(a, st.born(st.box[a], st.z[a]), r4(x), r4(y)) for a, x, y in zip(on, mu, e, strict=True)])
        for what, x in (("rule", mu), ("exact", e)):
            for low in (.01, .03):
                lo, hi = (linprog(s * x, A_eq=np.vstack([P, np.ones(len(on))]), b_eq=np.r_[np.zeros(len(P)), 1], bounds=[(low, None)] * len(on), method="highs") for s in (1, -1))
                if lo.x is not None:
                    print("    ", what, "mean mass^2 with D = 0, each field at least", low, ": least", r4(lo.fun), "greatest", r4(-hi.fun), "| sizes of the least", dict(zip(on, lo.x.round(3).tolist(), strict=True)))


def pieces(n):
    sys.path.append("local/onetest/other")
    from build_coloursafe import Pairs, four
    h = Here(n)
    P = Pairs(h.s.out["f"])
    print("string", n, "| units g^2 M_s^2 / 48 pi^2: (forces, products, trace, odd boxes), rule, exact; then fermion pairs joined (lost gauginos, products, odd), scalar pairs, kept roots")
    for (f, g), v in h.twins().items():
        for k, a in enumerate(v):
            i = int(h.row[a])
            x = four(h.Q, None, i, P)
            assert abs(sum(x) * UNIT - h.m[i]) < 1e-4, (sum(x), h.m[i] / UNIT)
            print(f"     {g} {k} (twin of {f}{k}, {h.st.born(h.st.box[a], h.st.z[a])})", [round(y, 1) for y in x], "=", round(sum(x), 1), "| exact", round(h.e[i] / UNIT, 1), "|", P.count(h.Q.w[i], h.Q.r[i]), int(h.Q.N[i, h.Q.hand == 6].sum() / 2), int(h.Q.C[i] - 2))


def light(h, hu="", hd=""):
    """scalars to follow: twins of the net fermions and the Higgses"""
    return [(f"{g}{k}", a) for (f, g), v in h.twins().items() for k, a in enumerate(v)]


def absorbed(n, *sets):
    h = Here(n)
    st, e, m = h.st, h.e[h.row], h.m[h.row]
    for one in sets:
        on = [int(x) for x in one.split(",")]
        P = st.p[on]
        print("  SET", on)
        for what, x in (("rule", m), ("exact", e)):
            D = np.linalg.lstsq(P, -x[on], rcond=1e-9)[0]
            T = np.linalg.pinv(P) @ P
            print("    ", what, "| rank of the charges", np.linalg.matrix_rank(P, tol=1e-6), "| left over m_k^2 + p_k . D on the set (units)", np.round((x[on] + P @ D) / UNIT, 1).tolist())
            print("         mass^2 in units g^2 M_s^2/48 pi^2: origin -> with D; share of the charge that is broken", {k: (round(x[a] / UNIT, 1), round(float(x[a] + st.p[a] @ D) / UNIT, 1), round(float(st.p[a] @ T @ st.p[a] / (st.p[a] @ st.p[a])), 2)) for k, a in light(h)})


def fade(g2, top=60., n=4000):
    """H(k) = share of its effect at the origin that a state of mass^2 = k g^2 M_s^2 phi^2 keeps, and its integral from 0: integral over the fundamental domain"""
    a = np.linspace(-.5, .5, 201)
    a = (a[1:] + a[:-1]) / 2
    low = np.sqrt(1 - a**2)
    u = (np.arange(400) + .5) / 400                                         # tau2 = low / u
    k = np.linspace(0, np.sqrt(top), n)**2
    H = np.array([np.exp(-np.pi * g2 * x * (low[:, None] / u)).__truediv__(low[:, None]).mean() for x in k])
    H /= H[0]
    return k, H, np.r_[0, np.cumsum((H[1:] + H[:-1]) / 2 * np.diff(k))]


def well(n, one, g2=".39", seeds="2", most=".89", keep=""):
    """KEEP = odd: every odd scalar stays at mass^2 >= 0 (start of the origin + contact with the fields of the SET)"""
    from scipy.optimize import linprog, minimize
    sys.path.append("local/onetest/other")
    h = Here(n)
    st, Q, g2 = h.st, h.Q, float(g2)
    on = [int(x) for x in one.split(",")]
    K, _, I = fade(g2)
    fw, fr = np.round(72 * h.s.out["f"][0]).astype(int), h.s.out["f"][1]
    at = {tuple(a) + tuple(b): k for k, (a, b) in enumerate(zip(fw.tolist(), fr.tolist(), strict=True))}
    even = np.flatnonzero(Q.hand == 6)
    ev = {int(i): k for k, i in enumerate(even)}

    def joins(i):
        """pairs of fermions and pairs of even scalars that get a mass from scalar i"""
        f = []
        for s in (1, -1):
            A, B = (s * Q.w[i] - fw).tolist(), (s * Q.r[i] - fr).tolist()
            for a in range(len(fw)):
                b = at.get(tuple(A[a]) + tuple(B[a]))
                if b is not None and b > a:
                    f.append((a, b))
        j = i if Q.hand[i] == 6 else int(Q.conj[i])
        b = []
        for a in even:
            if Q.N[j, a]:
                w = tuple((-Q.w[j] - Q.w[a]).tolist()) + tuple((12 * np.r_[np.zeros(6, int), 1, 1, 1] - Q.r[j] - Q.r[a]).tolist())
                x = ev[Q.at[w]]
                if x >= ev[int(a)]:
                    b.append((ev[int(a)], x))
        return f, b
    follow = light(h)
    J = {a: joins(int(h.row[a])) for a in {*on, *(a for _, a in follow)}}
    P, mu = st.p[on], h.e[h.row] / UNIT
    sub = P[:, np.abs(P).max(0) > 1e-9].T
    rows = _rows(sub)
    print("  SET", on, "| g^2", g2, "| (fermion pairs, scalar pairs) that each field of the set makes heavy", {a: (len(J[a][0]), len(J[a][1])) for a in on})
    zero = np.flatnonzero(Q.hand == 0)
    kon, kst = np.unique(np.c_[np.array([Q.contact(j, h.row[on]) for j in zero]).round(6), h.e[zero]], axis=0), None
    kon, kst = kon[:, :-1], kon[:, -1]
    for seed in range(int(seeds)):
        rng = np.random.default_rng(seed)
        sg = {(a, w, x): rng.choice([-1, 1]) for a in J for w in (0, 1) for x in J[a][w]}

        def states(size, sg=sg):
            """kappa of fermions, scalars and broken U(1)s for the sizes phi of {field: phi}"""
            out = []
            for w, dim in ((0, len(fw)), (1, len(even))):
                M = np.zeros((dim, dim))
                for a, v in size.items():
                    for x in J[a][w]:
                        M[x] += v * sg[a, w, x]
                        if x[0] != x[1]:
                            M[x[::-1]] += v * sg[a, w, x]
                use = np.abs(M).max(0) > 1e-12
                out.append(np.linalg.svd(M[np.ix_(use, use)], compute_uv=False)**2 if use.any() else np.zeros(1))
            X = sum(v * v * np.outer(st.p[a], st.p[a]) for a, v in size.items())
            return out[0], out[1], np.linalg.eigvalsh(X)

        def G(size):
            """even states that get heavy: what they stop giving (units; M_s = 1)"""
            f, b, v = (np.interp(x, K, I) - x for x in states(size))
            return b.sum() - f.sum() + 2 * v.sum()

        def E(u):
            return float(u @ mu[on] + G(dict(zip(on, np.sqrt(np.maximum(u, 0)), strict=True))))

        def grad(u, a, d=2e-4):
            s = dict(zip(on, np.sqrt(np.maximum(u, 0)), strict=True))
            if a in s:
                return mu[a] + (G({**s, a: np.sqrt(s[a]**2 + d)}) - G(s)) / d
            return mu[a] + (G({**s, a: np.sqrt(d)}) - G(s)) / d
        best = None
        for _ in range(4):
            r = linprog(rng.normal(size=len(on)), A_eq=np.vstack([sub, np.ones(len(on))]), b_eq=np.r_[np.zeros(len(sub)), 1], bounds=[(.02, None)] * len(on), method="highs")
            if r.x is None:
                continue
            r = minimize(E, r.x * (.02 if keep else .3), method="SLSQP", bounds=[(.0002 if keep else .002, None)] * len(on), constraints=[dict(type="eq", fun=lambda u: sub[rows] @ u), dict(type="ineq", fun=lambda u: float(most) - u.sum()), *([dict(type="ineq", fun=lambda u: kst + kon @ u)] if keep else [])], options=dict(maxiter=60, eps=1e-4))
            if r.success and (best is None or r.fun < best.fun):
                best = r
        if best is None:
            print("   no lowest point found")
            continue
        u = best.x
        K1 = kon @ u
        print("   an odd scalar falls on this ray at sum phi^2", round(float(u.sum() * np.min(kst[K1 < -1e-9] / -K1[K1 < -1e-9], initial=9)), 3))
        ray = [(round(float(t), 2), round(E(u / u.sum() * t), 3)) for t in (.02, .05, .1, .2, .3, .45, .6, .89)]
        mk = np.array([grad(u, a) for a in on])
        w = u > (.0004 if keep else .0025)                                                     # fields at the lower bound would rather be off
        D = np.linalg.lstsq(P[w], -mk[w], rcond=1e-9)[0]
        print("   seed", seed, "| lowest energy (units g^2 M_s^4/48 pi^2)", round(best.fun, 3), "at sum phi^2", round(u.sum(), 3), "sizes", dict(zip(on, u.round(3).tolist(), strict=True)), "| along the same ray", ray)
        print("       m_k^2 + p_k . D", dict(zip(on, np.round(mk + P @ D, 1).tolist(), strict=True)))
        print("       twins: origin -> there without D -> there with D", {k: (round(float(mu[a]), 1), round(float(grad(u, a)), 1), round(float(grad(u, a) + st.p[a] @ D), 1)) for k, a in follow}, flush=True)


def reach(n, *free):
    """over every D of the U(1)s that the neutral fields feel: greatest t with m^2 + p . D >= t for all the charged twins (Q, u, e, d) when every neutral scalar has m^2 + p . D >= -s, s = the least that is possible; the same leaving out the twins named in FREE; masses of the origin, units"""
    from scipy.optimize import linprog
    h = Here(n)
    st, mu = h.st, h.e[h.row] / UNIT
    N = st.neutral
    B = np.linalg.svd(st.p[N], full_matrices=False)
    B = B[2][B[1] > 1e-9]
    tw = {k: a for k, a in light(h) if not k.startswith("H")}

    r = linprog(np.r_[np.zeros(len(B)), 1], A_ub=np.c_[-st.p[N] @ B.T, -np.ones(len(N))], b_ub=mu[N], bounds=[(None, None)] * (len(B) + 1), method="highs")
    s = float(r.x[-1])
    print("string", n, "| no D leaves all the neutral scalars above", round(-s, 2), ": group that forbids it", {(int(a), round(float(mu[a]), 1)): round(float(-v), 2) for a, v in zip(N, r.ineqlin.marginals, strict=True) if v < -1e-6})

    def go(names, what):
        ids = [tw[k] for k in names]
        A = np.vstack([np.c_[-st.p[ids] @ B.T, np.ones(len(ids))], np.c_[-st.p[N] @ B.T, np.zeros(len(N))]])
        r = linprog(np.r_[np.zeros(len(B)), -1], A_ub=A, b_ub=np.r_[mu[ids], mu[N] + s + .01], bounds=[(None, None)] * (len(B) + 1), method="highs")
        if r.x is None:
            print("    ", what, r.message)
            return
        y = -r.ineqlin.marginals
        D = r.x[:-1] @ B
        print("    ", what, "| best worst mass^2", round(float(r.x[-1]), 1), "| what stops it", {k: round(float(v), 2) for k, v in zip(names, y, strict=False) if v > 1e-6}, {(int(a), st.born(st.box[a], st.z[a]), round(float(mu[a]), 1)): round(float(v), 2) for a, v in zip(N, y[len(ids):], strict=True) if v > 1e-6}, "| twins there", {k: round(float(mu[a] + st.p[a] @ D), 1) for k, a in tw.items()} if len(names) > 1 else "")
    go(list(tw), "all the charged twins")
    for k in tw:
        go([k], "only " + k)
    for one in free:
        go([k for k in tw if k not in one.split(",")], "without " + one)


def odd(n, one, sizes, names, g2=".39", scale="1,2"):
    """odd scalars at the SIZES phi^2 of the SET (and times SCALE): mass^2 = start + sum K phi^2 (units g^2 M_s^2) and what the twins NAMES still get from them (units g^2 M_s^2/48 pi^2), each faded with its own mass"""
    h = Here(n)
    Q = h.Q
    on, u = [int(x) for x in one.split(",")], np.array([float(x) for x in sizes.split(",")])
    K, H, _ = fade(float(g2))
    zero = [j for j in np.flatnonzero(Q.hand == 0) if j < Q.conj[j]]
    A = np.array([Q.contact(j, h.row[on]) for j in zero])
    tw = dict(light(h))
    for s in (float(x) for x in scale.split(",")):
        m = h.e[zero] + A @ u * s
        print("  sizes times", s, "sum phi^2", round(float(u.sum() * s), 3), "| odd scalars mass^2 (units g^2 M_s^2)", dict(sorted(C(np.round(m, 2).tolist()).items())))
        for k in names.split(","):
            c = Q.contact(int(h.row[tw[k]]), zero)
            print("     ", k, "gets from them at the origin", round(float(c.sum()), 1), "| faded", round(float(c @ np.interp(np.maximum(m, 0), K, H)), 1), "| only the negative contacts", round(float(c[c < 0].sum()), 1))


def forces(seconds="", g=".62"):
    """one loop from M_Z to 5.27e17 g GeV with the content left in the direction of string 34; masses above 1 TeV free, k_Y = 5/3: (1/alpha) at the string and the least mismatch"""
    from scipy.optimize import linprog
    top = 5.27e17 * float(g)
    up = np.array([.6 * 127.95 * (1 - .2312), 127.95 * .2312, 1 / .118]) - np.array([41 / 10, -19 / 6, -7]) * np.log(top / 91.19) / 2 / np.pi
    lg = np.log(top / 1e3) / 2 / np.pi
    w = lambda c, k, y, r, n=1: n * np.array([.6 * y * y * c * k, (.5 if k == 2 else 0) * c, (.5 if c == 3 else 0) * k]) * r  # r = 2/3 per Weyl fermion, 1/3 per complex scalar
    d, L, Qp = w(3, 1, 1 / 3, 4 / 3), w(1, 2, 1 / 2, 4 / 3), w(3, 2, 1 / 6, 4 / 3)
    lost, h = w(3, 2, 5 / 6, 4 / 3), w(1, 2, 1 / 2, 1 / 3)
    print("SM alone: 1/alpha_1,2,3 at", f"{top:.2g}", "GeV", np.round(up, 2).tolist(), "| step of one unit of b over all the range", round(lg, 2))
    sets = {"2 d pairs, 1 L pair": [(d, 2), (L, 1)], "and the (3,2) pair of the lost force": [(d, 2), (L, 1), (lost, 1)], "and 6 more Higgs scalars": [(d, 2), (L, 1), (lost, 1), (h, 6)], "without the (3,2) pair, with the Q pair free": [(d, 2), (L, 1), (Qp, 1), (h, 6)], "all, with the Q pair free": [(d, 2), (L, 1), (lost, 1), (h, 6), (Qp, 1)]}
    for k, v in sets.items():
        b, n = np.array([x for x, _ in v]).T, len(v)
        # 1/alpha_i(string) = up_i - sum b_i x; all equal to a within t
        r = linprog(np.r_[np.zeros(n + 1), 1], A_ub=np.vstack([np.c_[-b, -np.ones(3), -np.ones(3)], np.c_[b, np.ones(3), -np.ones(3)]]), b_ub=np.r_[-up, up], bounds=[(0, c * lg) for _, c in v] + [(1, None), (0, None)], method="highs")
        print("    ", k, "| least mismatch +-", round(float(r.fun), 2), "| 1/alpha", round(float(r.x[n]), 1), "| pairs x (log of mass range) used", np.round(r.x[:n] / lg, 2).tolist(), "| all at 1 TeV:", np.round(up - b @ np.array([c * lg for _, c in v]), 1).tolist())


def _rows(A):
    """independent rows"""
    from scipy.linalg import qr
    _, r, p = qr(A.T, mode="economic", pivoting=True)
    return p[:int((np.abs(np.diag(r)) > 1e-8).sum())]


if __name__ == "__main__":
    {"masses": masses, "pieces": pieces, "absorbed": absorbed, "well": well, "reach": reach, "odd": odd, "forces": forces}[sys.argv[1]](*sys.argv[2:])
