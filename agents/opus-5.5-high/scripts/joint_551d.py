# ruff: noqa: E501
"""551D40AD725A, 34-field support, W cut at degree 7: the F equations solved in closed form, D by convex minimisation (task 551d-joint).

On the support every F equation belongs to a field that is off, and there are eleven. They are solved one after another, each linear in the field it fixes:
  (115,1) -> (67,1); (110,0) -> (73,0); (116,0) -> (90,0); (58,0) -> (79,0); (28,1) -> (31,1); (10,1) -> (4,1); (1,0) -> (57,0); (23,2) -> (87,1); (124,0) -> (113,0); (20,0) -> (60,0); (62,0) -> (9,0).
The other 23 vevs are free; 13 of them are gauge (complexified U(1)s), 10 complex moduli are left. D = 0 is reached inside the gauge orbit: the
minimum of sum |v|^2 exp(2 q.t) / 2 - xi.t over the 13 broken directions t (convex, one solution). So the whole zero set of the support is covered, not a path on it.

  flat    CERT QUOTED OUT.json                            number of flat directions in exact terms of the definition used
  relations CERT QUOTED OUT.json                          the eleven equations, what follows from them, the D cone
  search  CERT DIR THR.json QUOTED OUT.json [SECONDS]     everything in the cost, m_S up to 10^13.8 GeV, global (evolution strategy in the 20 real moduli)
The masses and checks are those of s551d_levers.Fast / judge.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
import s551d_levers as lv
import s551d_unify as u

ck, bt, s = u.ck, u.bt, u.s
N = u.N
say = bt.say
CHAIN = (("(115, 1)", "(67, 1)"), ("(110, 0)", "(73, 0)"), ("(116, 0)", "(90, 0)"), ("(58, 0)", "(79, 0)"), ("(28, 1)", "(31, 1)"), ("(10, 1)", "(4, 1)"),
         ("(1, 0)", "(57, 0)"), ("(23, 2)", "(87, 1)"), ("(124, 0)", "(113, 0)"), ("(20, 0)", "(60, 0)"), ("(62, 0)", "(9, 0)"))


def quoted(path):
    q = json.loads(Path(path).read_text())["points"]
    return {k: (p, np.array([complex(float(a), float(b)) for a, b in p["v (re, im)"]])) for k, p in q.items()}


class Moduli:
    def __init__(self, z, names):
        self.z, self.names = z, names
        self.on = np.flatnonzero(z.v0 != 0)
        on = set(self.on.tolist())
        pos = {n: i for i, n in enumerate(names)}
        eq = {}
        for cnt, co in z.w:
            off = [i for i in cnt.elements() if i not in on]
            assert off, "a monomial of W lies inside the support"
            if len(off) == 1:
                eq.setdefault(off[0], []).append((co, sorted(i for i in cnt.elements() if i != off[0])))
        self.eq = eq
        assert sorted(eq) == sorted(pos[a] for a, _ in CHAIN)
        self.chain = []
        for a, b in CHAIN:
            k = pos[b]
            lin = [(co, [i for i in m if i != k]) for co, m in eq[pos[a]] if k in m]
            assert all(m.count(k) <= 1 for _, m in eq[pos[a]])
            self.chain.append((k, self.pack(lin), self.pack([(co, m) for co, m in eq[pos[a]] if k not in m])))
        self.dep = [k for k, _, _ in self.chain]
        self.free = np.array([i for i in self.on if i not in self.dep])
        uu, sv, _ = np.linalg.svd(z.q[self.on])
        self.rank = int((sv > 1e-9).sum())
        _, _, vq = np.linalg.svd(z.q[self.on])
        self.t = vq[: self.rank]                                          # broken U(1) directions
        self.qt = z.q @ self.t.T
        self.xt = self.t @ z.xi
        q, sf, _ = np.linalg.svd(self.qt[self.free])
        r = int((sf > 1e-9).sum())
        self.basis = q[:, r:]                                             # 23 x 10: moduli directions of ln(free vevs), orthogonal to the gauge ones

    @staticmethod
    def pack(ts):
        w = max([len(m) for _, m in ts] + [1])
        return np.array([co for co, _ in ts]), np.array([m + [N] * (w - len(m)) for _, m in ts], int).reshape(len(ts), w)

    def solve_f(self, lnfree, x9=None):
        v = np.zeros(N + 1, complex)
        v[N] = 1
        v[self.free] = np.exp(lnfree)
        k9 = self.dep[-1]
        v[k9] = 0 if x9 is None else x9
        for it in range(60):
            for k, (cl, ml), (cr, mr) in self.chain[:-1]:
                v[k] = -(cr * v[mr].prod(1)).sum() / (cl * v[ml].prod(1)).sum()
            _, (cl, ml), (cr, mr) = self.chain[-1]
            new = -(cr * v[mr].prod(1)).sum() / (cl * v[ml].prod(1)).sum()
            if not np.isfinite(new):
                return None
            d = abs(new - v[k9])
            v[k9] = new
            if it and d <= 1e-15 * abs(new):
                return v[:N]
        return None

    def solve_d(self, v):
        on = self.on
        m0, q = np.abs(v[on]) ** 2, self.qt[on]
        t = np.zeros(self.rank)
        phi = lambda t_: 0.5 * (m0 * np.exp(np.minimum(2 * q @ t_, 300))).sum() - self.xt @ t_  # noqa: E731
        f = phi(t)
        for _ in range(200):
            m = m0 * np.exp(np.minimum(2 * q @ t, 300))
            g = q.T @ m - self.xt
            if np.linalg.norm(g) < 1e-15:
                break
            h = 2 * (q.T * m) @ q
            try:
                st = -np.linalg.solve(h + 1e-300 * np.eye(len(h)), g)
            except np.linalg.LinAlgError:
                return None
            big = np.abs(q @ st).max()
            a = min(1.0, 3.0 / big) if big > 0 else 1.0
            for _ in range(30):
                fn = phi(t + a * st)
                if fn <= f + 1e-14 * abs(f):
                    break
                a /= 2
            t, f = t + a * st, fn
        else:
            if np.linalg.norm(g) > 1e-12:
                return None
        w = v.copy()
        w[on] *= np.exp(q @ t)
        return w

    def point(self, lnfree):
        with np.errstate(all="ignore"):
            v = self.solve_f(lnfree)
            return None if v is None or not np.isfinite(v).all() else self.solve_d(v)


class Neutral:
    """Neutral odd states to 5 vevs (couplings to 4), double precision, same draws as s551d_checks.count: the coupling of the massless neutral N (95,0) and the seesaw of the massive ones.
    Eaten directions are kept out by Lagrange multipliers; the 12 charged N do not couple to L H_u."""

    def __init__(self, cert, out, names, w, z):
        import gzip

        c, _, f62, _, _ = bt.setup(cert)
        with gzip.open(Path(out) / "check_terms.json.gz", "rt", encoding="utf8") as h:
            tt = json.load(h)
        leg, r2 = tt["legs"], tt["rows"]
        st = [i for _, i, _ in leg["MN"][0]]
        lab = [tuple(k) for k, _, _ in leg["MN"][0]]
        amap = np.linalg.lstsq(c.q[f62].astype(float), z.q, rcond=None)[0]
        qn = np.array([float(c.q[i].astype(float) @ amap @ w) for i in st])
        neu = [k for k in range(len(st)) if abs(qn[k]) < 1e-9 * np.abs(qn).max()]
        self.i95 = lab.index((95, 0))
        assert self.i95 in neu
        self.keep = [k for k in neu if k != self.i95]
        at = {k: a for a, k in enumerate(self.keep)}
        on = set(np.flatnonzero(z.v0 != 0).tolist())
        tab, fa = s.exact_table(), np.array(f62)
        shy = tuple(len(a) for a in leg["yn"])
        self.n2 = len(r2)
        rows = {"MN": [], "yn": [], "y95": []}
        for a, (n, e, k, _fl, kp, row) in enumerate(r2):
            if n not in ("MN", "yn") or not kp or (2 if n == "MN" else 3) + k > 7 or not set(row) <= on:
                continue
            idx = tuple(int(t) for t in np.unravel_index(e, (len(st),) * 2 if n == "MN" else shy))
            ex = np.nan
            if (2 if n == "MN" else 3) + k <= 4:
                ex = tab.get(tuple(sorted(([st[idx[0]], st[idx[1]]] if n == "MN" else [leg["yn"][q][i][1] for q, i in enumerate(idx)]) + fa[row].tolist())), np.nan)
                if not abs(np.nan_to_num(ex)) > 1e-9:
                    continue
            rec = (a, ex, list(row) + [N] * (5 - len(row)))
            if n == "MN":
                assert self.i95 not in idx, "(95,0) has a mass term at this order"
                if idx[0] in at and idx[1] in at:
                    rows["MN"].append((*rec, at[idx[0]], at[idx[1]], 0))
            elif idx[2] == self.i95:
                rows["y95"].append((*rec, idx[0], idx[1], 0))
            elif idx[2] in at:
                rows["yn"].append((*rec, idx[0], idx[1], at[idx[2]]))
        self.r = {k: (np.array([t[0] for t in v]), np.array([t[1] for t in v]), np.array([t[2] for t in v]), np.array([t[3:] for t in v])) for k, v in rows.items()}
        self.shy, self.n = shy, len(self.keep)
        ops, _ = s.hidden_ops(c)
        pos, npos = {t: k for k, t in enumerate(f62)}, {i: k for k, i in enumerate(st)}
        self.gold = []
        for pair in ops.values():
            for lk in pair.values():
                g = [(npos[a], pos[b], zz) for a, b, zz in lk if a in npos and b in pos and pos[b] in on]
                if g and all(t[0] in at for t in g):
                    self.gold.append([(at[a], b, zz) for a, b, zz in g])
                assert not any(t[0] == self.i95 for t in g)

    def coefs(self, law, dr, n1):
        rng = u.RNG(7740 + dr)
        rng.uniform(0, 1, n1), rng.uniform(0, 1, n1)                       # the draws of the mass tensors come first
        u2, ph2 = rng.uniform(0, 1, self.n2), rng.uniform(0, 2 * np.pi, self.n2)
        c = (0.5 + u2 if law == "A" else 3.0 ** (2 * u2 - 1)) * np.exp(1j * ph2)
        return {k: np.where(np.isnan(ex), c[a] if len(a) else 0, ex) for k, (a, ex, _, _) in self.r.items()}

    def eval(self, v, cc, ll, hu):
        """(Dirac mass of (95,0), the three seesaw masses) in eV. ll: light L columns (5, 3); hu: light H_u (4)."""
        ve = np.append(v, 1.0)
        val = {k: cc[k] * ve[self.r[k][2]].prod(1) for k in self.r}
        m = np.zeros((self.n, self.n), complex)
        ix = self.r["MN"][3]
        np.add.at(m, (ix[:, 0], ix[:, 1]), val["MN"])
        m = m + m.T
        y = np.zeros(self.shy[:2] + (self.n,), complex)
        ix = self.r["yn"][3]
        np.add.at(y, (ix[:, 0], ix[:, 1], ix[:, 2]), val["yn"])
        y0 = np.zeros(self.shy[:2], complex)
        ix = self.r["y95"][3]
        np.add.at(y0, (ix[:, 0], ix[:, 1]), val["y95"])
        dirac = float(np.linalg.norm(ll.T @ y0 @ hu) * 174e9)
        yn = np.einsum("abc,ai,b->ic", y, ll, hu)
        g = np.zeros((len(self.gold), self.n), complex)
        for k, t in enumerate(self.gold):
            for a, b, zz in t:
                g[k, a] += zz * v[b]
        q_, r_, _ = np.linalg.svd(g.T, full_matrices=False)
        g = q_[:, r_ > 1e-9].T if len(g) else g
        k = len(g)
        big = np.zeros((self.n + k,) * 2, complex)
        big[: self.n, : self.n], big[self.n :, : self.n], big[: self.n, self.n :] = m, g.conj(), g.conj().T
        rhs = np.zeros((self.n + k, 3), complex)
        rhs[: self.n] = yn.T
        d = np.ones(self.n + k)
        for _ in range(6):                                                 # symmetric equilibration of a strongly graded matrix
            d /= np.sqrt(np.maximum(np.abs(big * d[:, None] * d[None]).max(1), 1e-300))
        sol = d[:, None] * np.linalg.solve(big * d[:, None] * d[None], d[:, None] * rhs)
        see = yn @ sol[: self.n]
        return dirac, np.sort(np.linalg.svd(see, compute_uv=False)) * 174.0**2 / s.MS * 1e9



def cma(f, x0, sigma, evals, rng, stop=0.0, patience=60):
    """Plain (mu/mu_w, lambda) CMA-ES with rank-one and rank-mu updates; returns the best point, its value and the evaluations used."""
    n = len(x0)
    lam = 4 + int(3 * np.log(n)) + 4
    mu = lam // 2
    w = np.log(mu + 0.5) - np.log(np.arange(1, mu + 1))
    w /= w.sum()
    me = 1 / (w**2).sum()
    cc, cs = (4 + me / n) / (n + 4 + 2 * me / n), (me + 2) / (n + me + 5)
    c1 = 2 / ((n + 1.3) ** 2 + me)
    cm = min(1 - c1, 2 * (me - 2 + 1 / me) / ((n + 2) ** 2 + me))
    ds = 1 + 2 * max(0, np.sqrt((me - 1) / (n + 1)) - 1) + cs
    chi = np.sqrt(n) * (1 - 1 / 4 / n + 1 / 21 / n**2)
    pc, ps, cov, m = np.zeros(n), np.zeros(n), np.eye(n), np.array(x0, float)
    best, fb, used, last = m.copy(), f(m), 1, 0
    gen = 0
    while used < evals and fb > stop and sigma > 1e-7:
        gen += 1
        d2, b = np.linalg.eigh((cov + cov.T) / 2)
        d = np.sqrt(np.maximum(d2, 1e-30))
        ys = (rng.normal(size=(lam, n)) * d) @ b.T
        xs = m + sigma * ys
        fs = np.array([f(x) for x in xs])
        used += lam
        o = np.argsort(fs)
        if fs[o[0]] < fb - 1e-6:
            last = gen
        if fs[o[0]] < fb:
            best, fb = xs[o[0]].copy(), float(fs[o[0]])
        yw = w @ ys[o[:mu]]
        m = m + sigma * yw
        ps = (1 - cs) * ps + np.sqrt(cs * (2 - cs) * me) * (b @ ((b.T @ yw) / d))
        hs = np.linalg.norm(ps) / np.sqrt(1 - (1 - cs) ** (2 * gen)) < (1.4 + 2 / (n + 1)) * chi
        pc = (1 - cc) * pc + hs * np.sqrt(cc * (2 - cc) * me) * yw
        cov = (1 - c1 - cm) * cov + c1 * (np.outer(pc, pc) + (1 - hs) * cc * (2 - cc) * cov) + cm * (ys[o[:mu]].T * w) @ ys[o[:mu]]
        sigma *= np.exp((cs / ds) * (np.linalg.norm(ps) / chi - 1))
        if gen - last > patience:
            break
    return best, fb, used


class World:
    """Point -> every number and every check, with one m_S (grid to 10^13.8 GeV) for forces, dimension 5 and mu."""

    def __init__(self, cert, out, thr, top=13.8):
        self.z, self.names, self.w = lv.start(cert, "")
        root = Path(__file__).resolve().parents[1] / "data"
        u.DROP.update(r[0] for r in json.loads((root / "s551d_levers_zero_rule.json").read_text())["rows"] if r[5] == "zero")
        ck.FMS = 10 ** np.arange(3.4, top + 0.01, 0.4)
        self.fa = ck.base_grid(2) - u.thr_shift(thr)
        self.fast, self.neu, self.mod = lv.Fast(cert, out), Neutral(cert, out, self.names, self.w, self.z), Moduli(self.z, self.names)
        self.cc = {}

    def draw(self, law, dr):
        if (law, dr) not in self.cc:
            self.cc[law, dr] = self.fast.coefs(law, dr), self.neu.coefs(law, dr, self.fast.nrows)
        return self.cc[law, dr]

    def numbers(self, v, law, dr):
        a, b = self.draw(law, dr)
        o = self.fast.eval(v, a)
        o["Dirac eV"], o["seesaw eV"] = self.neu.eval(v, b, *o["light L, H_u"])
        return o

    def judge(self, o, skip=()):
        cost, items, info = lv.judge(o, self.fa, False)
        vi = info["violations"]
        nu = max(o["Dirac eV"], o["seesaw eV"][-1])
        vi["13 neutrinos"] = max(0.0, float(np.log10(nu / 0.5))) + max(0.0, float(np.log10(0.03 / max(nu, 1e-300))))
        vi["3 mu too small"] = max(0.0, 3.0 - info["log10 mu"])            # the charged higgsino: the floor of a colourless pair
        items["13"] = bool(0.03 <= nu <= 0.5)
        items["3"] = bool(items["3"] and info["log10 mu"] >= 3)
        info["Dirac eV"], info["seesaw eV"] = o["Dirac eV"], [float(x) for x in o["seesaw eV"]]
        cost += vi["13 neutrinos"] + vi["3 mu too small"]
        for k in skip:
            cost -= vi[k] * (2 if k == "4-5 forces" else 1)
        return cost, items, info

    def split(self, x):
        k = len(x) // 2
        return self.mod.basis @ (x[:k] + 1j * x[k:])

    def cost(self, x, law, dr, skip=()):
        v = self.mod.point(self.split(x))
        if v is None:
            return 1e3
        big = float(np.abs(v).max())
        pen = 40 * max(0.0, big - 0.45)
        if big > 0.8:
            return 200 + pen
        try:
            return self.judge(self.numbers(v, law, dr), skip)[0] + pen
        except np.linalg.LinAlgError:
            return 1e3


KEYS = ("3", "4-5", "6", "7", "8", "9", "10", "11", "12", "13")


def bits(it):
    return "".join(str(int(it[k])) for k in KEYS)


def search(cert, out, thr, quote, dest, seconds="1800", laws="A0,B0,A1,B1,A2,B2,A3,B3", skip=""):
    w = World(cert, out, thr)
    skip = tuple(x for x in skip.split(";") if x)
    m = w.mod
    coord = lambda v: np.r_[(m.basis.T @ np.log(np.abs(v[m.free]))), (m.basis.T @ np.angle(v[m.free]))]  # noqa: E731
    starts = {"stored point": w.z.v0} | {k: v for k, (_, v) in quoted(quote).items()}
    t0, res, rnd = time.time(), [], 0
    f0 = Path(dest)
    pairs = [(x[0], int(x[1:])) for x in laws.split(",")]
    while time.time() - t0 < float(seconds):
        for law, dr in pairs:
            rng = np.random.default_rng(79300 + 1000 * rnd + 10 * dr + (law == "B"))
            tags = ["end point 26", "end point 28", "end point 23", "A2", "stored point"]
            mine = sorted([r for r in res if (r["law"], r["draw"]) != (law, dr)], key=lambda r: r["cost"])[:3]
            tag = tags[rnd % 5] if rnd % 2 == 0 or not mine else "best of the other draws"
            x0 = coord(starts[tag]) if tag in starts else np.array(mine[rng.integers(len(mine))]["x"])
            x0 = x0 + rng.normal(size=len(x0)) * (0.5 if rnd else 0.05)
            x, f, n = cma(lambda x, law=law, dr=dr: w.cost(x, law, dr, skip), x0, 0.6, 9000, rng)
            v = m.point(w.split(x))
            _, it, info = w.judge(w.numbers(v, law, dr))
            res.append({"law": law, "draw": dr, "start": tag, "cost": f, "evaluations": n, "items": it, "numbers": info, "x": x.tolist(), "vevs": {w.names[i]: float(abs(v[i])) for i in m.on}, "residual": float(np.linalg.norm(w.z.res(v)))})
            say(round(time.time() - t0), law, dr, tag, "cost", round(f, 3), n, bits(it), sum(it.values()), "miss", round(info["miss at the m_S used"], 2), "mS", round(info["log10 m_S used"], 1), "need", round(info["need"], 1), "mu", round(info["log10 mu"], 1), "p6", round(info["p6"], 1),
                "nu", f"{info['Dirac eV']:.1e} {info['seesaw eV'][-1]:.1e}", "viol", {k[:9]: round(x_, 2) for k, x_ in info["violations"].items() if x_ > 0})
            f0.write_text(json.dumps(res, default=float) + "\n")
            if time.time() - t0 > float(seconds):
                break
        rnd += 1


def relations(cert, quote, dest):
    """The eleven F equations of the support as monomials, the relations that follow from them, checked at the known points of the same support, and the D cone (linear programs in |v|^2)."""
    from scipy.optimize import linprog

    z, names, _ = lv.start(cert, "")
    m = Moduli(z, names)
    p = {n: i for i, n in enumerate(names)}
    pts = {"stored point": z.v0} | {k: v for k, (_, v) in quoted(quote).items() if (np.delete(v, m.on) == 0).all()}
    status = {3: "exact", 4: "exact", 5: "computed", 6: "drawn", 7: "drawn"}
    res = {"equations (field that is off: terms [degree of W, coefficient modulus, status, vevs])": {names[i]: [[len(k) + 1, abs(co), status[len(k) + 1], [names[a] for a in k]] for co, k in ts] for i, ts in m.eq.items()}}
    co = lambda off, *vs: next(c_ for c_, k in m.eq[p[off]] if sorted(k) == sorted(p[x] for x in vs))  # noqa: E731
    c0, l1, l2 = co("(58, 0)", "(2, 0)", "(9, 0)", "(33, 1)", "(33, 1)", "(111, 0)", "(123, 0)"), co("(58, 0)", "(2, 0)", "(61, 1)", "(73, 0)", "(79, 0)", "(123, 0)", "(131, 0)"), co("(58, 0)", "(3, 0)", "(61, 1)", "(72, 0)", "(79, 0)", "(123, 0)", "(131, 0)")
    a0, a1 = co("(110, 0)", "(2, 0)", "(73, 0)"), co("(110, 0)", "(3, 0)", "(72, 0)")
    k79 = -c0 / (l2 - l1 * a1 / a0)
    e1, e2, e3, e4 = co("(28, 1)", "(2, 0)", "(48, 0)", "(73, 0)", "(80, 0)"), co("(28, 1)", "(3, 0)", "(48, 0)", "(72, 0)", "(80, 0)"), co("(28, 1)", "(0, 2)", "(2, 0)", "(31, 1)", "(33, 1)", "(123, 0)"), co("(28, 1)", "(2, 0)", "(33, 1)", "(80, 0)", "(91, 0)", "(94, 0)")
    k48 = e2 - e1 * a1 / a0
    chk = {}
    for tag, v in pts.items():
        g = lambda *n, v=v: np.prod([v[p[x]] for x in n])  # noqa: E731
        up = g("(54, 0)", "(79, 0)", "(131, 0)")
        up2 = k79 * g("(54, 0)", "(9, 0)", "(33, 1)", "(33, 1)", "(2, 0)", "(111, 0)") / g("(61, 1)", "(3, 0)", "(72, 0)")
        x = e3 * g("(0, 2)", "(31, 1)", "(123, 0)") + e4 * g("(80, 0)", "(91, 0)", "(94, 0)")
        chk[tag] = {"(54)(79)(131) / its value from (9)(33)^2 minus 1": float(abs(up / up2 - 1)), "(3)(72)(48)(80) k + (2)(33) X, over the first term": float(abs(1 + g("(2, 0)", "(33, 1)") * x / (k48 * g("(3, 0)", "(72, 0)", "(48, 0)", "(80, 0)")))),
                    "|X| over the sum of its two moduli (1 = no cancellation)": float(abs(x) / (abs(e3 * g("(0, 2)", "(31, 1)", "(123, 0)")) + abs(e4 * g("(80, 0)", "(91, 0)", "(94, 0)")))),
                    "mu monomial / (Lb Lc (35) / ((2)(61)(80)(94))) minus 1": float(abs(g("(3, 0)", "(35, 1)", "(64, 0)", "(65, 0)", "(131, 0)") * g("(2, 0)", "(61, 1)", "(80, 0)", "(94, 0)") / (g("(61, 1)", "(64, 0)", "(94, 0)", "(131, 0)") * g("(2, 0)", "(3, 0)", "(65, 0)", "(80, 0)") * g("(35, 1)")) - 1))}
    res["constants"] = {"up: (54)(79)(131) = K (54)(9)(33)^2 (2)(111) / ((61)(3)(72)), |K| (drawn, degree 7)": abs(k79), "k of the (28,1) equation (computed, degree 5)": abs(k48), "coefficients inside X (drawn, degree 6)": [abs(e3), abs(e4)]}
    res["relations at the known points"] = chk
    a, b = m.qt[m.on].T, m.xt
    lp = lambda c_, ub: linprog(c_, A_eq=a, b_eq=b, bounds=[(0, x) for x in ub], method="highs")  # noqa: E731
    cone = {}
    for bound in (0.5, 0.6):
        for k, i in enumerate(m.on):
            c_ = np.zeros(len(m.on))
            c_[k] = 1
            r = lp(c_, np.full(len(m.on), bound**2))
            if r.fun > 1e-12:
                cone.setdefault(f"largest vev {bound}", {})[names[i]] = float(np.sqrt(r.fun))
    res["D cone: fields of the support that cannot vanish, least |vev|"] = cone
    res["least sum of |v|^2"] = float(lp(np.ones(len(m.on)), np.full(len(m.on), 0.25)).fun)
    Path(dest).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: v for k, v in res.items() if not k.startswith("equations")}, indent=1))


def flat(cert, quote, dest):
    z, names, _ = lv.start(cert, "")
    res = {}
    cases = {"stored point": z.v0} | {k: v for k, (_, v) in quoted(quote).items()}
    for tag, v in cases.items():
        live = np.flatnonzero(v != 0)
        lr = np.r_[live, N + live]
        lv.set_off(z, np.flatnonzero(v == 0))
        g = z.gauge(v)
        gin = g.copy()
        gin[:, np.setdiff1d(np.arange(2 * N), lr)] = 0
        h = z.fh(v)[1]
        sv = np.linalg.svd(z.jac(v)[:, lr], compute_uv=False)
        rk, null = int((sv > 1e-12).sum()), len(lr) - int((sv > 1e-12).sum())
        gf, gi = int(np.linalg.matrix_rank(g, 1e-9)), int(np.linalg.matrix_rank(gin, 1e-9))
        hs, ha = np.linalg.svd(h[:, live], compute_uv=False), np.linalg.svd(h, compute_uv=False)
        root = z.roots[0]
        res[tag] = {"fields on": len(live), "broken generators, all fields": gf, "of them moving fields of the support": gi, "rank of the F equations on the support (complex)": int((hs > 1e-12).sum()), "least non-zero, largest zero singular value": [float(hs[hs > 1e-12].min()), float(hs[hs <= 1e-12].max(initial=0))],
                    "real null directions of (F, D) on the support": null, "rank": rk, "flat real directions, gauge ones inside the support removed": null - gi, "the subtraction of s551d_unify.local (all broken generators)": null - gf,
                    "all 62 fields free: rank of the second derivatives of W": int((ha > 1e-12).sum()), "all 62 fields free: complex flat directions": N - int((ha > 1e-12).sum()) - gf,
                    "hidden root D term: |sum conj(a) b|, doublets with both components on": [float(abs(sum(np.conj(v[a]) * v[b] for a, b, _ in root))), int(sum(v[a] != 0 and v[b] != 0 for a, b, _ in root))]}
    Path(dest).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    {"flat": flat, "relations": relations, "search": search}[sys.argv[1]](*sys.argv[2:])
