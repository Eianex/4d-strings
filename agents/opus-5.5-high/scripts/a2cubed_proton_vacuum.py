# ruff: noqa: E501
"""Tests of one candidate symmetry of a2cubed_proton_sym.py on its own set of vevs (a2cubed-proton).

1 one component of each hidden multiplet, largest D-flat set, exact rational |v|^2, no root left besides colour and weak;
2 the whole group Hom(G0 / <S>) kept by the vevs, by exact integers, and what it forbids; exchange of heavy triplets;
3 mass terms with k <= K vevs (all rules, random hidden-invariant coefficients: a2cubed_rank_tests.py), numerical ranks;
4 the Yukawa matrices of the light fields by order; 5 discrete anomalies.
Run: python FILE DEFINITIONS.json CHECK.jsonl SCAN.jsonl OUT.jsonl K ROW[:N:INDEX] ...
"""

import itertools
import json
import sys
import time
import types
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, least_squares, linprog, milp

sys.modules.setdefault("a2cubed_check_flat", types.ModuleType("unused"))  # it loads sympy (35 MB) and nothing here uses it
import a2cubed_rank_tests as rt  # noqa: E402


def choose(g, on, rng):
    """One component of each multiplet, random."""
    by = defaultdict(list)
    for p in on:
        by[g.comp[g.s[p]][0]].append(p)
    return sorted(int(rng.choice(v)) for v in by.values())


def roots_left(g, pos):
    """Roots besides colour and weak that annihilate every vev."""
    f = g.f
    sm = {tuple(s * (i * f.sm[0] + j * f.sm[1])) for s in (1, -1) for i, j in ((1, 0), (0, 1), (1, 1))}
    sm |= {tuple(f.sm[2]), tuple(-f.sm[2])}
    left = 0
    comps = [g.comp[g.s[p]] for p in pos]
    q = np.array([f.mult[i]["high"][c] for i, c in comps])
    for r in f.roots:
        if tuple(r) in sm:
            continue
        if np.abs(f.lat.ip(q, r)).max() > 1e-3:
            continue
        have = [{tuple(x) for x in f.mult[i]["high"].tolist()} for i, _ in comps]
        left += not any(tuple((x + r).tolist()) in h or tuple((x - r).tolist()) in h for x, h in zip(q, have, strict=True))
    return left


def point(g, on, tries=20):
    """Positions of a D-flat set, one component of each multiplet, that leaves the Standard Model alone. Random choices
    first (the largest is kept), then integer programmes. None: not found."""
    rng, best = np.random.default_rng(0), None
    for _ in range(tries):
        c = choose(g, on, rng)
        s = g.flat(c)
        if s and not roots_left(g, s) and (best is None or len(s) > len(best)):
            best = s
        if len(c) == len(on):
            return best
    if best:
        return best
    for _ in range(4):
        s = programme(g, on, rng)
        s = s and g.flat(s)
        if s and not roots_left(g, s):
            return s
    return None


def programme(g, on, rng, big=60.0, low=0.05):
    """Largest number of components with |v|^2 in [low, big] (units of the Fayet-Iliopoulos scale), one a multiplet."""
    n, by = len(on), defaultdict(list)
    for k, p in enumerate(on):
        by[g.comp[g.s[p]][0]].append(k)
    one = np.zeros((len(by), 2 * n))
    for r, v in enumerate(by.values()):
        one[r, [n + k for k in v]] = 1
    eye = np.eye(n)
    z = milp(np.r_[np.zeros(n), -1 - 0.2 * rng.random(n)], integrality=np.r_[np.zeros(n), np.ones(n)],
             bounds=Bounds(np.zeros(2 * n), np.r_[np.full(n, big), np.ones(n)]), options={"time_limit": 60},
             constraints=[LinearConstraint(np.c_[g.A[:, on], np.zeros((len(g.A), n))], g.b, g.b),
                          LinearConstraint(np.c_[eye, -big * eye], -np.inf, 0),
                          LinearConstraint(np.c_[eye, -low * eye], 0, np.inf), LinearConstraint(one, -np.inf, 1)])
    return None if z.x is None else [p for p, y in zip(on, z.x[n:], strict=True) if y > 0.5]


def hidden_action(g):
    """[(list of raising matrices on the neutral positions)] for every positive hidden root: from the simple ones."""
    f, n, at = g.f, len(g.s), {g.comp[p]: k for k, p in enumerate(g.s)}
    ops = []
    for a, fac in enumerate(f.factors):
        cur = []
        for r in range(fac.rank):
            m = np.zeros((n, n))
            for i in sorted({i for i, _ in at}):
                dims = [len(x.irrep(y)[0]) for x, y in zip(f.factors, f.mult[i]["hid"], strict=True)]
                e = fac.irrep(f.mult[i]["hid"][a])[1][r]
                full = np.kron(np.kron(np.eye(int(np.prod(dims[:a]))), e), np.eye(int(np.prod(dims[a + 1:]))))
                for x, y in zip(*np.nonzero(full), strict=True):
                    m[at[i, int(x)], at[i, int(y)]] = full[x, y]
            cur.append(m)
        seen, new = list(cur), list(cur)
        while new:  # commutators with the simple roots
            nxt = []
            for x, y in itertools.product(cur, new):
                c = x @ y - y @ x
                if np.abs(c).max() < 1e-9:
                    continue
                c /= np.abs(c).max()
                if not any(np.abs(np.abs(c) - np.abs(z / np.abs(z).max())).max() < 1e-9 for z in (*seen, *nxt)):
                    nxt.append(c)
            seen += nxt
            new = nxt
        ops += seen
    return ops


def solve_d(g, on, tries=12):
    """D = 0 for all generators, hidden off-diagonal ones included, with every component of `on` free: numerical.
    Returns (complex vevs, residual, dimension of the unbroken Cartan and hidden algebra) or None."""
    ops = [m[np.ix_(on, on)] for m in hidden_action(g)]
    every = hidden_action(g)
    ops = [m for m in ops if np.abs(m).max() > 0]
    a, n, rng = g.A[:, on], len(on), np.random.default_rng(0)
    size = np.linalg.norm(g.b)
    start = np.array(g.flat(on) or [])
    if not len(start):
        return None

    def fun(z):
        v = z[:n] + 1j * z[n:]
        out = [(a @ abs(v) ** 2 - g.b) / size]
        for m in ops:
            d = v.conj() @ (m @ v) / size
            out.append([d.real, d.imag])
        return np.concatenate(out)

    scale = np.sqrt(size / max(1e-9, np.linalg.norm(a, axis=0).mean()) / n)
    for _ in range(tries):
        z = least_squares(fun, rng.normal(size=2 * n) * scale, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
        res = float(np.abs(fun(z.x)).max())
        if res > 1e-10:
            continue
        v = np.zeros(len(g.s), complex)
        v[on] = z.x[:n] + 1j * z.x[n:]
        gen = [q * v for q in g.A] + [m @ v for m in every] + [m.T @ v for m in every]
        sv = np.linalg.svd(np.array(gen), compute_uv=False)
        jac = np.linalg.svd(z.jac, compute_uv=False)
        return v, res, len(gen) - int((sv > 1e-7 * sv[0]).sum()), float(jac[-1] / jac[0])
    return None


def exact(g, s):
    """Rational |v|^2 > 0 with sum |v|^2 q = - Tr q, all in integers."""
    f, n = g.f, len(s)
    basis = np.round(6 * f.lat.I).astype(int).astype(object)
    gram = f.spec.gram
    a = np.array([f.mult[g.comp[g.s[p]][0]]["high"][g.comp[g.s[p]][1]] for p in s]).astype(object) @ gram @ basis.T
    t = np.array(f.t, dtype=object) @ gram @ basis.T
    af = a.astype(float) / 2592
    z = linprog(np.r_[np.zeros(n), -1], A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n),
                A_eq=np.c_[af.T, np.zeros(af.shape[1])], b_eq=-t.astype(float) / 2592,
                bounds=[(0, None)] * n + [(0, 1)], method="highs")
    if z.status or z.x[-1] <= 1e-9:
        return None
    x = z.x[:n]
    piv, q = [], np.zeros((0, a.shape[1]))
    for i in np.argsort(-x):
        w = af[i] - (q.T @ (q @ af[i]) if len(q) else 0)
        if np.linalg.norm(w) > 1e-7:
            piv.append(int(i))
            q = np.vstack([q, w / np.linalg.norm(w)])
    free = [i for i in range(n) if i not in piv]
    for den in (12, 1000, 10**6):
        val = {i: Fr(float(x[i])).limit_denominator(den) for i in free}
        rhs = [-Fr(int(t[k])) - sum(val[i] * int(a[i][k]) for i in free) for k in range(len(t))]
        sol = rt.solve([[Fr(int(a[i][k])) for i in piv] for k in range(len(t))], rhs)
        if sol is None:
            return None
        val |= dict(zip(piv, sol, strict=True))
        if min(val.values()) > 0:
            y = [val[i] for i in range(n)]
            assert all(sum(v * int(a[j][k]) for j, v in enumerate(y)) == -int(t[k]) for k in range(len(t)))
            return y
    return None


def kept(g, s):
    """Generators [(chi, n)] of Hom(G0 / <S>, U(1)): exact."""
    m = len(g.div)
    rel = [[int(x) for x in g.co[g.s[p]]] for p in s] + [[d * (i == j) for j in range(m)] for i, d in enumerate(g.div) if d]
    d, v = ps.smith(rel, m)
    assert all(d), "a continuous symmetry is left"
    return [(np.array([row[k] % d[k] for row in v], dtype=object), d[k]) for k in range(m) if d[k] > 1]


def exchange(g, gens):
    """Colour-triplet pairs: does some Dbar couple to Q Q (or to u e) and its partners D to Q L (or u d)? The product
    A M^-1 B is allowed for some light fields only if the direct term is; checked here pair by pair on the light fields."""
    lt, x, w, mod = g.light(gens)
    add = lambda *v: tuple(sum(c) % n for c, n in zip(zip(*v, strict=True), mod, strict=True))  # noqa: E731
    lq, lu, ld, le = (sorted(set(lt[t])) for t in (ps.Q, ps.U, ps.D, ps.E))
    out = Counter()
    for h in g.test(gens):
        if h["grade"] not in ("A", "B", "C6", "C3"):
            continue
        ll = sorted(set(h["phases"]["L"]))
        for i, j in itertools.product(g.set[ps.bar(ps.D)], g.set[ps.D]):
            if add(x[i], x[j]) != w:
                continue
            out["pairs D Dbar with a mass"] += 1
            qq = any(add(a, b, x[i]) == w for a in lq for b in lq)
            ql = any(add(a, b, x[j]) == w for a in lq for b in ll)
            ue = any(add(a, b, x[i]) == w for a in lu for b in le)
            ud = any(add(a, b, x[j]) == w for a in lu for b in ld)
            out["Dbar with Q Q"] += qq
            out["D with Q L"] += ql
            out["Dbar with u e"] += ue
            out["D with u d"] += ud
            out["both, QQQL"] += any(add(a, b, x[i]) == w and add(c, e, x[j]) == w for a in lq for b in lq for c in lq for e in ll)
            out["both, uude"] += any(add(a, b, x[i]) == w and add(c, e, x[j]) == w for a in lu for b in le for c in lu for e in ld)
        break
    return dict(out)


def anomalies(g, gens):
    """Colour, weak and gravitational sums over all massless fermions, gauginos included (phase w / 2), modulo n.
    Free of anomaly by itself: colour = weak = 0. Cancelled by the universal axion (levels 2, 2): colour = weak."""
    idx = {(0, 0): (1, 0), (1, 0): (3, 1), (0, 1): (3, 1), (1, 1): (8, 6), (2, 0): (6, 5), (0, 2): (6, 5)}  # dim, 2 T
    out = []
    for chi, n in gens:
        def ph(r, chi=chi, n=n):
            return int(sum(int(a) * int(b) for a, b in zip(r, chi, strict=True))) % n
        w = ph(g.w)
        if w % 2 and n % 2:
            w += n
        half, c3, c2, gr = Fr(w, 2), Fr(w, 2) * 6, Fr(w, 2) * 4, Fr(0)
        rows = [(t, ph(r) - half) for t, r in zip(g.type, g.co, strict=True)]
        rows += [(t, ph(r) + half) for t, r in zip(g.eat_type, g.eat, strict=True)]
        for t, y in rows:
            (d3, t3), d2 = idx[t[0], t[1]], t[2] + 1
            c3 += y * t3 * d2
            c2 += y * (d2 * (d2 * d2 - 1) // 6) * d3
            gr += y * d3 * d2
        out.append({"n": n, "W": w, "colour": str(c3 % n), "weak": str(c2 % n), "gravity, chiral fields": str(gr % n)})
    return out


class Vacuum:
    def __init__(self, f, g, s, y, kmax):
        self.f, self.g, self.s, self.k = f, g, s, kmax
        st = self.st = rt.Study(f, 0)
        st.set_vevs([g.comp[g.s[p]] for p in s])
        x = np.array([float(v) for v in y])
        self.v = np.sqrt(np.clip(x / x.max(), 0.05, 1)) * 0.3  # sizes only matter for generic ranks
        st.tables()
        if kmax > 4:  # triples, for five and six vevs
            h, n = st.S[1][0], len(st.v)
            i, j, k = (np.array(z) for z in zip(*itertools.combinations_with_replacement(range(n), 3), strict=True))
            with np.errstate(over="ignore"):
                st.S.append((h[i] + h[j] + h[k], np.stack([i, j, k], 1)))
            st.O.append(np.argsort(st.S[3][0], kind="stable"))

    def matrix(self, A, B, sym=False):
        """{k: matrix} for the component lists A, B (types t and bar t)."""
        f, st = self.f, self.st
        out = [np.zeros((len(A), len(B)), complex) for _ in range(self.k + 1)]
        for (r, (i, a)), (c, (j, b)) in itertools.product(enumerate(A), enumerate(B)):
            if sym and (j, b) < (i, a):
                continue
            qa, qb = f.mult[i]["high"][a], f.mult[j]["low"][b]
            for m in st.monomials((i, j), -(qa + qb), self.k):
                z = self.term((i, j), (a, b), m, [qa, qb])
                out[len(m)][r, c] += z
                if sym and r != c:
                    out[len(m)][c, r] += z
        return out

    def cone(self, q):
        """Can vevs with non-negative powers cancel the charge q (22 integers) at any order? Necessary condition."""
        a = self.st.vq.astype(float).T / rf.en.U
        z = linprog(np.zeros(a.shape[1]), A_eq=a, b_eq=-np.asarray(q, float) / rf.en.U, bounds=(0, None), method="highs")
        return z.status == 0

    def term(self, ids, comps, m, q):
        f, st = self.f, self.st
        full = (*ids, *(st.v[n][0] for n in m))
        if q is not None and not f.rule_n(full, [*q, *(st.vq[n] for n in m)]):
            return 0
        o = sorted(range(len(full)), key=lambda n: full[n])
        cc = (*comps, *(st.v[n][1] for n in m))
        return st.ten(tuple(full[n] for n in o), tuple(cc[n] for n in o)) * np.prod(self.v[list(m)])

    def masses(self):
        st, out, self.lt = self.st, {}, {}
        for a, b in self.g.pairs():
            A, B = st.comps(a) if a in st.by else [], st.comps(b) if b in st.by else []
            if not A or not B:
                self.lt[a], self.lt[b] = np.eye(len(A)), np.eye(len(B))
                continue
            ms = self.matrix(A, B, a == b)
            rk = [rt.rank(sum(ms[: k + 1])) for k in range(self.k + 1)]
            _, x, w, mod = self.g.light(kept(self.g, self.s))
            at = {c: k for k, c in enumerate(self.g.comp)}
            ok = np.array([[all((u + v - t) % n == 0 for u, v, t, n in zip(x[at[i]], x[at[j]], w, mod, strict=True))
                            and self.cone(self.f.mult[i[0]]["high"][i[1]] + self.f.mult[j[0]]["low"][j[1]]) for j in B] for i in A])
            low = np.full(ok.shape, 99)
            for k in range(self.k, -1, -1):
                low[np.abs(ms[k]) > 0] = k
            out[rt.name(b)] = {"pairs": min(len(A), len(B)), "rank up to k vevs": rk, "rank at any order, at most":
                               ps.rank(range(len(A)), range(len(B)), lambda y, z, ok=ok: ok[y, z]),
                               "lowest orders of the entries": dict(sorted(Counter(low.ravel().tolist()).items()))}
            tot = sum(ms)
            self.lt[a], self.lt[b] = rt.null(tot), rt.null(tot.T)
            if ps.HU in (a, b):
                self.dbl = ms
        return out

    def yukawas(self, kmax):
        """Ranks by order of the up, down and lepton matrices between the light fields. Higgs pair: the lightest one."""
        st, f = self.st, self.f
        U, sv, V = np.linalg.svd(sum(self.dbl))
        H, Ls = st.comps(ps.HU), st.comps(ps.L)
        if len(H) != self.dbl[0].shape[0]:
            U, V = V.T, U.T
        hu = U[:, len(H) - 1].conj()
        null = V[len(H) - 1:].conj()  # partner of the lightest H_u, then the massless L
        res = {"doublet singular values, relative": [float(f"{x:.1e}") for x in sv / sv[0]], "weights of the light H_u": {
            str(H[i]): round(float(abs(hu[i]) ** 2), 3) for i in np.argsort(-abs(hu))[:4]}}
        Q, Uc, D, E = (st.comps(t) for t in (ps.Q, ps.U, ps.D, ps.E))
        light = {t: self.lt[t] for t in (ps.Q, ps.U, ps.D, ps.E)}

        def tensor(A, B, C, anti=False):
            out = [np.zeros((len(A), len(B), len(C)), complex) for _ in range(kmax + 1)]
            for (r, a), (s, b), (c, d) in itertools.product(enumerate(A), enumerate(B), enumerate(C)):
                if anti and s <= r:
                    continue
                p = sum(f.mult[i]["perp"][j] for i, j in (a, b, d))
                if (p % 6).any():
                    continue
                for m in st.monomials((a[0], b[0], d[0]), -(p // 6), kmax, 0):
                    if not m and not st.sm_n((a[0], b[0], d[0]), (a[1], b[1], d[1])):
                        continue
                    z = self.term((a[0], b[0], d[0]), (a[1], b[1], d[1]), m, None)
                    out[len(m)][r, s, c] += z
                    if anti:
                        out[len(m)][s, r, c] -= z
            return out

        def ranks(ms):
            return [rt.rank(sum(ms[: k + 1]), 1e-9) for k in range(len(ms))]

        t = tensor(Q, Uc, H)
        up = [light[ps.Q].T @ np.tensordot(x, hu, (2, 0)) @ light[ps.U] for x in t]
        res["cubic Q u H_u"] = [[list(Q[i]), list(Uc[j]), list(H[k])] for i, j, k in zip(*np.nonzero(t[0]), strict=True)]
        res["up: rank up to k vevs"] = ranks(up)
        res["up, k = 0, singular values"] = [round(float(v), 3) for v in np.linalg.svd(up[0], compute_uv=False)]
        # H_d: the combination of the light L that gives the larger bottom mass; for the ranks a random one is generic
        rng = np.random.default_rng(1)
        hd = null[0] if len(null) == 4 else rng.normal(size=len(null)) @ null
        t = tensor(Q, D, Ls)
        res["down: rank up to k vevs"] = ranks([light[ps.Q].T @ np.tensordot(x, hd, (2, 0)) @ light[ps.D] for x in t])
        t = tensor(Ls, Ls, E, True)
        res["lepton: rank up to k vevs"] = ranks([null[1:] @ np.tensordot(hd, x, (0, 0)) @ light[ps.E] for x in t])
        return res


def candidates(path, row):
    for line in open(path, encoding="utf8"):
        r = json.loads(line)
        if r["row"] == row:
            return r["kept"]
    return []


def main(defs, check, scan, out, kmax, *which):
    known, kmax = ps.rows(check), int(kmax)
    for w in which:
        row, *sel = (int(x) for x in w.split(":"))
        t0 = time.time()
        f = rf.load(defs, row, *known[row][:2])
        g = ps.Group(f)
        cand = [c for c in candidates(scan, row) if ps.ORDER.index(c[2]) < (2 if kmax == 0 else 4)]
        if sel:
            cand = [cand[sel[0]]]
        for n, chi, gr in cand:
            on = g.even([(chi, n)])
            s = point(g, on)
            res = {"row": row, "n": n, "chi": chi, "grade": gr, "neutral even": len(on)}
            if s is None:
                z = solve_d(g, on)
                res["numerical D-flat"] = z and {"largest residual": z[1], "hidden generators left": z[2],
                                                 "least / largest singular value of the Jacobian": z[3]}
                if z is None or z[2]:
                    print(row, gr, n, len(on), "no D-flat point found", res["numerical D-flat"], flush=True)
                    continue
                s, y = on, [abs(x) ** 2 for x in z[0][on]]
            else:
                y = exact(g, s)
            gens = kept(g, s)
            opts = g.test(gens)
            res |= {"vevs": len(s), "exact D-flat": "numerical D-flat" not in res and y is not None, "group kept": [k for _, k in gens],
                    "grade of the group": ps.best(opts) if opts else None}
            if opts and y is not None and ps.ORDER.index(ps.best(opts)) < 4:
                o = min(opts, key=lambda q: (ps.ORDER.index(q["grade"]), q["mu"]))
                res |= {"allowed": {k: o[k] for k in ("mu", *ps.OPS)}, "ranks at any order": o["ranks"],
                        "phases": {k: str(v) for k, v in o["phases"].items()}, "exchange": exchange(g, gens),
                        "anomalies": anomalies(g, gens)}
                if kmax:
                    v = Vacuum(f, g, s, y, kmax)
                    res["masses"] = v.masses()
                    res["yukawas"] = v.yukawas(min(kmax, 3))
                res["set"] = [[int(g.comp[g.s[p]][0]), int(g.comp[g.s[p]][1])] for p in s]
                res["|v|^2"] = [str(q) for q in y]
            print(json.dumps({k: v for k, v in res.items() if k not in ("set", "|v|^2")}), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
            with open(out, "a", encoding="utf8") as h:
                h.write(json.dumps(res, separators=(",", ":"), default=int) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
