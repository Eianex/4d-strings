# ruff: noqa: E501
"""Walk along the vacua (F = D = 0) of a content of a2cubed inside an exact matter parity (task b565-walk).

Method and most of the code: a2cubed_alist_walk.py (which does this for a Z3) and a2cubed_b8_walk.py. New here: order 2, octet and W3 pairs, the vector with the charges of e,
Majorana masses of the N (all odd neutral fields, those eaten by odd hidden vectors taken out), proton decay by exchange of all even triplets (a2cubed_28_qqql.py),
the H_u of the top kept light by one tuned number (`tuned`), and the forces with the octet and W3 chosen by hand.
`table`: every term of W (degree <= KW), masses (<= KM vevs), Yukawas and couplings of the triplets (<= KC), direct QQQL and uude (<= KD), N N and L H_u N (<= KN).
Coefficients random of modulus 0.5 to 1.5, cubic ones with the modulus of a2cubed_couplings.py; hidden invariance only among the neutral fields. Units 1/sqrt(alpha').
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE table CLASSES.json CLASS OUT.pkl [KW KM KC KD KN]
     ... python FILE walk TABLE.pkl SEED SECONDS OUT.json [K] [SCAN SECONDS] [SUPPORTS.json] [tuned]
     ... python FILE higher TABLE.pkl OUT.json NAME K1 DRAWS
     ... python FILE summary OUT.json
"""

import itertools
import json
import pickle
import sys
import time
from collections import Counter
from math import pi

import a2cubed_28_joint as jt
import a2cubed_28_joint_walk as wk
import a2cubed_51_check_rules as ru
import a2cubed_alist_ceiling as ce
import a2cubed_alist_walk as aw
import a2cubed_b8_walk as bw
import a2cubed_filters_all as al
import numpy as np

U = 432
W10 = 10


def table(source, cls, out, kw=8, km=6, kc=4, kd=3, kn=4, single=None, more=None):
    """single(Content) gives the test of neutrality under a hidden group that must stay (all vevs and N obey it); more(c, x, fill) adds tensors (su3_551d_walk.py)."""
    t0, kw, km, kc, kd, kn = time.time(), int(kw), int(km), int(kc), int(kd), int(kn)
    r = json.loads(open(source, encoding="utf8").read())[int(cls)]
    key, chi = r["key"], np.array(r["chi"])
    v = ce.pr.Vac(key)
    val, even = al.even(v.c, chi, 2)
    c, x = v.ru, {k: int(val[i]) for k, i in v.c.top.items()}
    ok = single(c) if single else lambda k: True
    keys = sorted((a for a, _ in even if ok(a)), key=lambda k: c.neutral[k])
    ids = np.array([c.neutral[k] for k in keys])
    n, pos = len(ids), {int(i): a for a, i in enumerate(ids)}
    f, size = ru.Finder(c, ids, (max(kw, km) + 1) // 2), bw.Size(c)
    ph = ce.phases(v.c, val, 2)
    names, shape, ten, ent, row, mod = [], {}, [], [], [], []

    def put(t, e, q, z):
        ten.append(names.index(t))
        ent.append(e)
        row.append([*(pos[i] for i in q), *[n] * (W10 - len(q))])
        mod.append(z)

    def fill(t, legs, k0, k1, skip=lambda z: False):
        names.append(t)
        shape[t] = tuple(len(a) for a in legs)
        for e, z in enumerate(itertools.product(*legs)):
            if sum(x[k] for k, _ in z) % 2 or skip(z):
                continue
            for k in range(k0, k1 + 1):
                for q in f.terms([i for _, i in z], k):
                    put(t, e, q, size([*(i for _, i in z), *q]) if len(z) + k == 3 else 0.0)
        print(t, shape[t], sum(a == names.index(t) for a in ten), round(time.time() - t0), "s", flush=True)

    names.append("W")
    shape["W"] = (1,)
    for d in range(3, kw + 1):
        w = f.terms([], d)
        for q in w:
            put("W", 0, q, size(q) if d == 3 else 0.0)
        print("W of degree", d, len(w), round(time.time() - t0), "s", flush=True)
    kinds = [t for t, (a, b, _) in ce.PAIR.items() if c.by.get(a) and c.by.get(b)]
    assert "X" not in kinds and "six" not in kinds
    for t in kinds:
        fill("M" + t, ru.legs(c, ce.PAIR[t][2]), 1, km, (lambda z: z[0][0] > z[1][0]) if ce.PAIR[t][0] == ce.PAIR[t][1] else (lambda z: False))
    q, uu, h = ru.legs(c, "Q u H")
    fill("yu", (q, uu, [z for z in h if x[z[0]] == ph["Hu"]]), 0, kc)
    q, dd, el = ru.legs(c, "Q d L")
    fill("yd", (q, [z for z in dd if x[z[0]] == ph["d"]], [z for z in el if x[z[0]] == ph["Hd"]]), 0, kc)
    l1, l2, ee = ru.legs(c, "L L e")
    fill("ye", ([z for z in l1 if x[z[0]] == ph["L"]], ee, [z for z in l2 if x[z[0]] == ph["Hd"]]), 0, kc)
    # exchange of even triplets D (db) and d, and the direct operators
    g = lambda t, w, p=None: [(k, c.comp(k, *w)) for k in c.by[t] if p is None or x[k] == p % 2]  # noqa: E731
    pd, sym = ph["d"] + 1, lambda z: z[0][0] > z[1][0]
    fill("A", (g("Q", (0, 1, 1)), g("Q", (1, -1, -1)), g("db", (-1, 0, 0), pd)), 0, kc, sym)
    fill("Ap", (g("u", (0, -1, 0)), g("e", (0, 0, 0)), g("db", (0, 1, 0), pd)), 0, kc)
    fill("B", (g("Q", (0, 1, 1)), g("L", (0, 0, -1), ph["L"]), g("d", (0, -1, 0), pd)), 0, kc)
    fill("Bp", (g("u", (1, 0, 0)), g("d", (-1, 1, 0), ph["d"]), g("d", (0, -1, 0), pd)), 0, kc)
    fill("F", (g("Q", (0, 1, 1)), g("Q", (1, -1, -1)), g("Q", (-1, 0, 1)), g("L", (0, 0, -1), ph["L"])), 0, kd, sym)
    fill("R", (g("u", (1, 0, 0)), g("u", (-1, 1, 0)), g("d", (0, -1, 0), ph["d"]), g("e", (0, 0, 0))), 0, kd)
    nu = [(k, c.neutral[k]) for k in c.by["1"] if x[k] and ok(k)]
    fill("MN", (nu, nu), 1, kn, lambda z: z[0][0] > z[1][0])
    h, el = ru.legs(c, "H L")
    fill("yn", ([z for z in el if x[z[0]] == ph["L"]], [z for z in h if x[z[0]] == ph["Hu"]], nu), 0, kn)
    if more:
        more(c, x, fill)
    rt, comps = aw.roots(c)
    at = {k: i for i, k in enumerate(comps)}
    inv, odd = [at[k] for k in keys], [at[k] for k, _ in nu]
    ops, vec, gold = [], [], []
    neutral = [(tuple(z), m) for z, y, m in rt if not y]
    for z, m in neutral:
        s = m[np.ix_(inv, inv)]
        whole = np.abs(m[:, inv]).sum() == np.abs(s).sum() and np.abs(m[inv]).sum() == np.abs(s).sum()
        simple = not any(tuple(np.subtract(z, w)) in dict(neutral) for w, _ in neutral)
        if s.any():
            ops.append((s, bool(whole and simple)))
        gold += [w for w in (m[np.ix_(odd, inv)], m.T[np.ix_(odd, inv)]) if w.any()]
    for _, y, m in rt:
        if y:
            assert abs(y) == 6
            up = m if y == 6 else m.T
            vec.append((up[np.ix_([at[k] for k, _ in ee], inv)], up.T[np.ix_([at[k] for k, _ in ru.legs(c, "eb e")[0]], inv)]))
    chol = np.linalg.cholesky(c.g.astype(float))
    a = c.q / U @ chol
    b = np.linalg.svd(a[[c.neutral[k] for k in c.by["1"] if ok(k)]], full_matrices=False)
    w = b[2][: int((b[1] > 1e-8).sum())].T
    d = {"key": key, "line": int(cls), "symmetry": "matter parity", "net N": 0, "chi": r["chi"], "n": n, "keys": keys, "ids": ids, "names": names, "shape": shape, "ten": np.array(ten, np.int8), "ent": np.array(ent, np.int32),
         "pos": np.array(row, np.int8), "size": np.array(mod), "phase": ph, "trial": False, "rows": {t: [x[k] for k in c.by[ce.PAIR[t][0]]] for t in kinds}, "cols": {t: [x[k] for k in c.by[ce.PAIR[t][1]]] for t in kinds},
         "Q": a[ids] @ w, "xi": -(a.sum(0) @ w) / 48 / pi**2, "ops": ops, "vec": vec, "vec N": gold, "kinds": kinds, "kw": kw, "km": km, "kc": kc, "kd": kd, "kn": kn, "set": list(range(n)), "charges": c.q[ids],
         "other D": float(np.abs(a.sum(0) - (a.sum(0) @ w) @ w.T).max())}
    d["cubic"] = aw.one_top(d)
    with open(out, "wb") as h:
        pickle.dump(d, h)
    print(key, "class", cls, "even", n, "terms", len(ten), "phases", ph, "cubic H_u", d["cubic"], "roots", len(ops), "for W", sum(o[1] for o in ops), "eaten e", len(vec), "odd root maps", len(gold), "rank", w.shape[1], "Tr q outside the neutral charges", d["other D"], round(time.time() - t0), "s", flush=True)


def drop(m, y):
    """m with its rows orthogonal to the columns of y."""
    return m - (m @ y) @ y.conj().T


class Phys:
    """Masses, Yukawas, proton, neutrinos and forces at the vevs v; one tuned entry of the Higgs masses if `tuned`."""

    def __init__(self, d, m, tuned=False):
        self.d, self.m, self.f, self.tuned = d, m, bw.Loops(), tuned
        self.kinds, ph = d["kinds"], d["phase"]
        self.r, self.co = ({t: np.array(q) for t, q in d[k].items()} for k in ("rows", "cols"))
        self.one8 = self.f.shift("8", self.f.free[:, None])
        self.oh, self.ol = np.flatnonzero(self.r["L"] == ph["Hu"]), np.flatnonzero(self.co["L"] == ph["Hd"])
        self.top = self.oh[d["cubic"][0]]

    def draw(self, rng):
        bw.Phys.draw(self, rng)
        self.k = {t: np.flatnonzero(self.d["ten"] == i) for i, t in enumerate(self.d["names"])}

    def tensors(self, v):
        d, out = self.d, {}
        w = self.c1(v)
        for t, k in self.k.items():
            if t != "W":
                s = int(np.prod(d["shape"][t]))
                out[t] = (np.bincount(d["ent"][k], w[k].real, s) + 1j * np.bincount(d["ent"][k], w[k].imag, s)).reshape(d["shape"][t])
        return out

    def higgs(self, a):
        """(light H_u, light H_d, mu, other masses, factor of the tuned entry) from the block of the Higgs doublets."""
        z = np.random.default_rng(6).normal(size=a.shape)
        z[self.d["cubic"]] = 0                                           # picks the H_u of the top if several pairs are massless
        n, fac = min(a.shape), None
        if self.tuned:
            t, best = self.d["cubic"][0], None
            for j in range(a.shape[1]):
                if abs(a[t, j]) < 1e-14:
                    continue
                o = [i for i in range(a.shape[0]) if i != t]
                lo = [i for i in range(a.shape[1]) if i != j]
                h = np.linalg.lstsq(a[np.ix_(o, lo)].T, -a[t, lo], rcond=1e-12)[0]    # rows of the others that cancel the row of the top
                b = a.copy()
                b[t, j] = -h @ a[o, j]
                if np.abs(b[t, lo] + h @ a[np.ix_(o, lo)]).max() > 1e-9 * np.abs(a).max():
                    continue
                w, q = 1 / (1 + np.linalg.norm(h) ** 2), float(abs(b[t, j] / a[t, j]))
                if best is None or (1 / 3 <= q <= 3, w) > best[0]:
                    best = (1 / 3 <= q <= 3, w), b, q
            if best:
                a, fac = best[1], best[2]
        u, s, w = np.linalg.svd(a + 1e-15 * z)
        return u[:, n - 1].conj(), w[n - 1].conj(), float(s[n - 1]), s[:n - 1], fac

    def numbers(self, v, full=False):
        d, t = self.d, self.tensors(v)
        ph, out = d["phase"], {}
        sv = lambda m: np.sort(np.linalg.svd(m, compute_uv=False))        # noqa: E731
        od, ev = self.co["d"] == ph["d"], self.co["d"] != ph["d"]
        ob, eb = self.r["d"] == ph["d"], self.r["d"] != ph["d"]
        lq = bw.null(t["MQ"], 3)
        mo, me = t["Md"][np.ix_(ob, od)], t["Md"][np.ix_(eb, ev)]
        ld = bw.null(mo, 3)
        out["Q"], out["octet"], out["W3"] = sv(t["MQ"]), np.abs(2 * t["Moctet"]).ravel(), np.abs(2 * t["MW3"]).ravel()
        ua, st, vb = np.linalg.svd(me)
        out["d"], out["even d"] = np.sort(np.r_[sv(mo), st]), np.sort(st)
        g1, g2 = [a @ v for a, _ in d["vec"]], [b @ v for _, b in d["vec"]]
        m = t["Me"]
        eaten = min((int((np.linalg.svd(np.array(g), compute_uv=False) > 1e-9).sum()) for g in (g1, g2)), default=0) if g1 else 0
        p2, p1 = aw.perp(g1, m.shape[1], eaten), aw.perp(g2, m.shape[0], eaten)
        m = p1.T @ m @ p2
        out["e"], le = sv(m), p2 @ bw.null(m, m.shape[1] - m.shape[0])
        if le.shape[1] > 3:                                              # nothing eaten: an e pair more
            le = le[:, -3:]
        out["vector"] = np.array([np.sqrt((np.linalg.norm(a) ** 2 + np.linalg.norm(b) ** 2) / 2) for a, b in zip(g1, g2, strict=True)])
        ml = t["ML"]
        hu, hd, mu, rest, fac = self.higgs(ml[np.ix_(self.oh, self.ol)])
        la, lb = self.r["L"] != ph["Hu"], self.co["L"] == ph["L"]
        mm = ml[np.ix_(la, lb)]
        out["L"], ll = np.sort(np.r_[rest, np.linalg.svd(mm, compute_uv=False)]), bw.null(mm, 3)
        yu = np.einsum("abc,ai,c->ib", t["yu"], lq, hu)
        yd = np.einsum("abc,ai,bj,c->ij", t["yd"], lq, ld, hd)
        ye = np.einsum("abc,ai,bj,c->ij", t["ye"], ll, le, hd)
        out |= {"mu": mu, "top weight": float(abs(hu[d["cubic"][0]]) ** 2), "tuned entry times": fac, "yu": sv(yu), "yd": sv(yd), "ye": sv(ye)}
        pairs = {aw.TYPE[k]: aw.MS * np.maximum(out[k], 1e-15) for k in self.kinds}
        f = self.f.f0 - sum(self.f.shift(k, np.log(x)) for k, x in pairs.items() if k not in "8T")
        if len(out["vector"]):
            f = f + 2 * self.f.shift("e", np.log(aw.MS * np.maximum(out["vector"], 1e-15)))
        g = f - sum(self.f.shift(k, np.log(pairs[k])) for k in "8T")
        out["forces"] = np.abs(g).max(2).min(0)
        # proton
        a = t["A"] + t["A"].transpose(1, 0, 2) * (1 - np.eye(len(t["A"]))[:, :, None])
        ff = t["F"] + t["F"].transpose(1, 0, 2, 3) * (1 - np.eye(len(t["F"]))[:, :, None, None])
        rot, y = {}, {}
        for k, x in (("u", yu), ("d", yd), ("e", ye)):
            q, s, b = np.linalg.svd(x)
            rot[k], y[k] = (q[:, ::-1].conj(), b[::-1].conj().T), s[::-1]
        z = {"A": np.einsum("abd,ai,bj,ds->ijs", a, lq, lq, ua.conj()), "Ap": np.einsum("ued,eb,ds->ubs", t["Ap"], le, ua.conj()), "B": np.einsum("qld,qi,la,sd->ias", t["B"], lq, ll, vb.conj()),
             "Bp": np.einsum("ucd,ca,sd->uas", t["Bp"], ld, vb.conj()), "F": np.einsum("abcl,ai,bj,ck,lm->ijkm", ff, lq, lq, lq, ll), "R": np.einsum("uvde,da,eb->uvab", t["R"], ld, le), "S": np.maximum(st, 1e-15), "rot": rot, "y": y}
        with np.errstate(all="ignore"):
            out["p5, p6"] = proton(z)
        # neutrinos
        n, gold = t["MN"] + t["MN"].T, [x for a in d["vec N"] if np.linalg.norm(x := a @ v) > 1e-9]
        out["odd vectors with mass"] = len(gold) == len(d["vec N"]) and (not gold or int((np.linalg.svd(np.array(gold), compute_uv=False) > 1e-9).sum()) == len(gold))
        p = np.linalg.svd(np.array(gold))[2] if gold else np.eye(len(n))
        r = np.linalg.matrix_rank(np.array(gold), 1e-9) if gold else 0
        p = p[r:].conj().T                                              # N orthogonal to the eaten ones
        n = p.T @ n @ p
        yn = np.einsum("abc,ai,b->ic", t["yn"], ll, hu) @ p
        q, s, b = np.linalg.svd(n)
        kn = yn @ b.conj().T
        zero = s < 1e-13
        out["N without mass"], out["lightest N"] = int(zero.sum()), float(s[~zero].min(initial=1))
        out["N pairs without mass"] = out["N without mass"]
        see = kn[:, ~zero] @ np.diag(1 / s[~zero]) @ (yn @ q.conj())[:, ~zero].T
        dirac = sv(kn[:, zero])[-1] * aw.VH * 1e9 if zero.any() else 0.0
        out["neutrinos, eV"] = sorted((sv(see) * aw.VH**2 / aw.MS * 1e9).tolist())[-3:]
        out["Dirac, eV"], out["L H_u N"] = float(dirac), sv(yn)[-3:]
        if full:
            h = f[None]
            for one in (self.one8, self.f.one["T"]):
                h = (h[:, None] - one[None]).reshape(-1, *f.shape)
            out["forces, octet and W3 chosen"] = float(np.abs(h).max(3).min())
            out["QQQL and uude, direct"] = [float(np.abs(z["F"]).max()), float(np.abs(z["R"]).max())]
        return out

    def c1(self, v):
        return self.c * np.append(v, 1)[self.d["pos"]].prod(1)


def proton(z):
    """log10 of the worst rate over its limit at m_S = 1e10 GeV, dimensions 5 and 6 (a2cubed_28_joint.proton)."""
    return jt.proton(z)


def points(r):
    """2 passes, 1 nearly, 0 fails: points 2 to 13 (point 9 of one draw)."""
    up, dn, le = r["yu"], r["yd"], r["ye"]
    rk = lambda y: y[0] > 1e-12  # noqa: E731
    low = lambda *t: sum(int((np.array(r[k]) < r.get("least", 1e-12)).sum()) for k in t)  # noqa: E731
    f, (p5, p6) = float(np.min(r["forces"])), r["p5, p6"]
    need, nu = 10 + p5 / 2, max(r["neutrinos, eV"][2], r["Dirac, eV"])
    ok = [(r["mu"] * aw.MS <= 1e10, r["mu"] * aw.MS <= 1e12), (r["top weight"] >= .9, r["top weight"] >= .3), *((low(*t) == 0, low(*t) <= 1) for t in (("Q", "d", "octet"), ("e",), ("L", "W3"))), (f <= .5, f <= 1.5),
          (need <= 10, need <= 11.3), (p6 <= 0, p6 <= 0), (rk(up) and up[1] <= .03 * up[2] and up[0] <= 1e-3 * up[2], rk(up)), (rk(dn) and 1e-3 <= dn[2] / up[2] <= .1, rk(dn)),
          (rk(le) and .1 <= le[2] / max(dn[2], 1e-30) <= 10, rk(le)), (.03 <= nu <= .5, nu <= 50)]
    return [2 if a else int(b) for a, b in ok]


def judge(r):
    lg = lambda x: float(np.log10(x + 1e-30))  # noqa: E731
    kinds = [k for k in aw.TYPE if k in r]
    p5, p6 = r["p5, p6"]
    lm, need = np.log10(jt.FMS), 10 + p5 / 2
    c = {"massless": 0.5 * sum(min(max(0, -11 - lg(x)), 8) for k in kinds for x in r[k]), "forces and dim5": float((0.5 * np.minimum(r["forces"], 25) + 0.7 * np.maximum(0, need - lm)).min()) + 0.7 * min(max(0, need - 10.3), 4),
         "dim6": 0.5 * min(max(0, p6 / 2), 6), "mu": 0 if r["tuned entry times"] else 0.6 * max(0, lg(r["mu"] * aw.MS) - 10), "top": 7 * max(0, 0.9 - r["top weight"]) + 1.5 * min(max(0, -0.5 - lg(r["yu"][2])), 6),
         "neutrinos": 0.3 * max(0, lg(max(r["neutrinos, eV"][2], r["Dirac, eV"])) + 0.3)}
    top, fl = max(r["yu"][2], 1e-3), 0.0
    for t, s in jt.WANT.items():
        for x, (g, h) in zip(r[t], s, strict=True):
            fl += min(max(0, abs(lg(max(x, 1e-30) / top) - g) - h), 7)
    c["flavour"] = 0.4 * fl
    return c


def brief(r):
    g = lambda x: [float(f"{t:.1e}") for t in np.atleast_1d(x)]  # noqa: E731
    return {"mu GeV": g(r["mu"] * aw.MS)[0], "tuned": r["tuned entry times"] and round(r["tuned entry times"], 2), "top w": round(r["top weight"], 2), "forces": round(float(np.min(r["forces"])), 1), "m_S": float(f"{jt.FMS[int(np.argmin(r['forces']))]:.0e}"), "p5 p6": [round(z, 1) for z in r["p5, p6"]],
            **{k: g(r[k]) for k in (*(q for q in aw.TYPE if q in r), "vector", "yu", "yd", "ye")}, "nu eV": g(r["neutrinos, eV"]), "Dirac": g(r["Dirac, eV"])[0], "N zero": r["N without mass"]}


def setup(path, k=0, tuned=False):
    with open(path, "rb") as h:
        d = pickle.load(h)
    d["cubic"] = aw.one_top(d)
    m = aw.Pot(d, int(k) or min(d["kw"], 8))
    p = Phys(d, m, tuned)
    bw.PAIRS = {q: None for q in d["kinds"]}
    bw.points, bw.judge, bw.cost, wk.project, bw.brief = points, judge, aw.cost, aw.snap, brief
    aw.points, aw.judge, aw.brief = points, judge, brief
    wk.GOOD = bw.GOOD = 1e-30
    return d, m, p


def scan(m, p, rng, seconds, supports=(), jump=(1, 2, 3)):
    """Vacua near the D-flat points of SUPPORTS and near random ones; F and D to V < 1e-30, one degree more at a time. Sorted by cost."""
    t0, out, n, tab = time.time(), [], 0, Counter()
    while time.time() - t0 < seconds:
        n += 1
        only, k = None, m.k
        if supports and n % 4:
            on, y0, k = supports[rng.integers(len(supports))]
            y = np.zeros(m.n)
            y[on] = y0
            only = on if n % 2 else None
        else:
            y = bw.flat_point(m.Q, m.xi, 0.01 * np.exp(rng.choice(jump) * rng.normal(size=m.n)))
            if y is None or y.max() > 0.25:
                continue
        j = min(k, m.k)
        try:
            v = m.solve(np.sqrt(y) * np.exp(2j * pi * rng.random(m.n)), j, only, 200)[0]
            v, V = wk.project(m, np.where(np.abs(v) > 1e-7, v, 0) if only else v, j, 60, wk.CUT / 100)
            while V < wk.GOOD and j < m.k:
                j += 1
                v, V = wk.project(m, v, j, 80, wk.CUT / 100)
                if V > wk.GOOD:
                    tab[f"lost at degree {j}"] += 1
        except np.linalg.LinAlgError:
            continue
        if V > wk.GOOD or np.abs(v).max() > 0.6:
            tab["F or D not zero"] += 1
            continue
        a, b = m.broken(np.where(np.abs(v) > aw.TINY, v, 0))
        rank = int(np.linalg.matrix_rank(m.Q[np.abs(v) > aw.TINY], 1e-6))
        tab[f"{a} of {b} generators, U(1) rank {rank}"] += 1
        if rank == m.Q.shape[1]:
            c, r = aw.cost(p, v, (0,))
            out.append((c, v, r[0]))
    out.sort(key=lambda z: z[0])
    count = lambda f: {str(k): z for k, z in Counter(f(r) for _, _, r in out).most_common(6)}  # noqa: E731
    stat = {"starts": n, "outcomes": dict(tab.most_common(8)), "with every U(1) broken": len(out), "massless by type": count(lambda r: str({k: int((r[k] < 1e-12).sum()) for k in p.kinds if (r[k] < 1e-12).any()})),
            "Yukawa ranks": count(lambda r: str([int((r[k] > 1e-12).sum()) for k in ("yu", "yd", "ye")])), "all pairs massive": sum(all((r[k] > 1e-12).all() for k in p.kinds) for _, _, r in out),
            "top weight above 0.9": sum(r["top weight"] > 0.9 for _, _, r in out), "least miss of the forces": min((float(np.min(r["forces"])) for _, _, r in out), default=None)}
    print("  scan", stat, flush=True)
    return out, stat


def finish(d, m, p, c, v, out, name, more):
    aw.finish(d, m, p, c, v, out, name, more)
    q = json.loads(open(out, encoding="utf8").read())
    p.draw(np.random.default_rng(100))
    r = p.numbers(v, True)
    q[name] |= {k: r[k] for k in ("forces, octet and W3 chosen", "QQQL and uude, direct", "odd vectors with mass", "vector")} | {"tuned": p.tuned}
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(q, separators=(",", ":"), default=lambda z: z.tolist() if hasattr(z, "tolist") else float(z)) + "\n")


def supports(path, d):
    out = []
    if path and path != "-":
        for s in map(json.loads, open(path, encoding="utf8")):
            if s["key"] == d["key"] and s["class"] == d["line"] and s["on"]:
                out.append((s["on"], np.array(s["|v|^2"]), s["degree"]))
    return out


def walk(path, seed, seconds, out, k=0, starts=0, sup="-", tuned=""):
    d, m, p = setup(path, k, bool(tuned))
    rng = np.random.default_rng(int(seed))
    m.draw(rng)
    seconds = float(seconds)
    vac, stat = scan(m, p, rng, float(starts) or seconds / 4, supports(sup, d))
    name = f"{d['key']} class {d['line']}, seed {seed}, degree {m.k}{', tuned' if tuned else ''}"
    print(name, "best starts", [round(z[0], 1) for z in vac[:5]], flush=True)
    for z in vac[:2]:
        print("   ", points(z[2]), brief(z[2]), flush=True)
    if vac and seconds > 1:
        ends = [aw.walk(m, p, z[1], seconds / 6, rng) for z in vac[:3]]
        c, v, _ = aw.walk(m, p, min(ends, key=lambda z: z[0])[1], seconds / 2, rng)
        finish(d, m, p, c, v, out, name, {"seed": int(seed), "scan": stat})


def med(rows):
    f = {"mu GeV": lambda r: r["mu"] * aw.MS, "top weight": lambda r: r["top weight"], "tuned entry times": lambda r: r["tuned entry times"] or 0, "forces": lambda r: np.min(r["forces"]), "m_S": lambda r: jt.FMS[int(np.argmin(r["forces"]))],
         "forces, octet and W3 chosen": lambda r: r.get("forces, octet and W3 chosen", np.nan), "y_t": lambda r: r["yu"][2], "charm/top": lambda r: r["yu"][1] / r["yu"][2], "up/top": lambda r: r["yu"][0] / r["yu"][2], "bottom/top": lambda r: r["yd"][2] / r["yu"][2],
         "strange/bottom": lambda r: r["yd"][1] / r["yd"][2], "tau/bottom": lambda r: r["ye"][2] / r["yd"][2], "log m_S needed, dim 5": lambda r: 10 + r["p5, p6"][0] / 2, "log rate over limit, dim 6": lambda r: r["p5, p6"][1], "nu3 eV": lambda r: r["neutrinos, eV"][2],
         "Dirac eV": lambda r: r["Dirac, eV"], "N without mass": lambda r: r["N without mass"], "lightest N": lambda r: r["lightest N"], "vector": lambda r: np.min(r["vector"]), **{f"lightest {k}": lambda r, k=k: np.min(r[k]) for k in aw.TYPE if k in rows[0]}}
    p = np.array([r["points"] for r in rows])
    with np.errstate(all="ignore"):
        return {"pass, points 2 to 13": (p == 2).mean(0).round(2).tolist(), "pass or nearly": (p > 0).mean(0).round(2).tolist(), **{k: float(f"{np.median([g(r) for r in rows]):.2g}") for k, g in f.items()}}


def rows_of(p, v, seeds=range(100, 112)):
    out = []
    for s in seeds:
        p.draw(np.random.default_rng(s))
        r = p.numbers(v, True)
        out.append({k: (x.tolist() if isinstance(x, np.ndarray) else x) for k, x in r.items()} | {"points": points(r)})
    return out


def again(path, out, name, k1=0, draws=2):
    """A stored vacuum once more: its numbers without and with the tuned H_u, and its shift when the terms of degree K1 are added (drawn) and it is solved again."""
    q = json.loads(open(out, encoding="utf8").read())
    rec = q[name]
    k, v = rec["degree of W"], np.array([complex(*z) for z in rec["v"]])
    res = {}
    for tuned in (False, True):
        d, m, p = setup(path, k, tuned)
        m.draw(np.random.default_rng(rec["seed"]))
        V = float((m.residual(wk.real(v), k)[0] ** 2).sum())
        res["tuned" if tuned else "as it is"] = med(rows_of(p, v)) | {"V": V, "least mass that counts": max(1e-12, 10 * np.sqrt(V))}
        print(name, "tuned" if tuned else "as it is", res["tuned" if tuned else "as it is"], flush=True)
    if int(k1):
        old = {tuple(a): b for a, b in zip(m.x.tolist(), m.c, strict=True)}
        d, big, p = setup(path, int(k1), False)
        res["higher degree"] = []
        for s in range(int(draws)):
            big.draw(np.random.default_rng(1000 + s))
            big.c = np.array([old.get(tuple(a), b) for a, b in zip(big.x.tolist(), big.c, strict=True)])
            big.seen = None
            assert np.abs(big.f(v, k)[0]).max() < 1e-9
            x = big.solve(v, big.k, None, 300)[0]
            x, V = wk.project(big, x, big.k, 60, wk.CUT / 100, 1e-32)
            a, b = big.broken(np.where(np.abs(x) > aw.TINY, x, 0))
            h = {"degree": big.k, "V": V, "largest shift": float(np.abs(np.abs(x) - np.abs(v)).max()), "largest vev": float(np.abs(x).max()), "generators broken": [a, b], "as it is": med(rows_of(p, x, range(100, 106)))}
            p.tuned = True
            h["tuned"] = med(rows_of(p, x, range(100, 106)))
            p.tuned = False
            res["higher degree"].append(h)
            print(name, "to degree", big.k, h, flush=True)
    rec["again"] = res
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(q, separators=(",", ":"), default=lambda z: z.tolist() if hasattr(z, "tolist") else float(z)) + "\n")


if __name__ == "__main__":
    {"table": table, "walk": walk, "again": again}[sys.argv[1]](*sys.argv[2:])
