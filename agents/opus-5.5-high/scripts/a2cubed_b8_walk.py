# ruff: noqa: E501
"""Walk along the vacua (F = D = 0) of content B8CDD4279DA2 that keep an exact Z3 (task a2cubed-b8-walk).

Fields and rules: a2cubed_51_check_rules.py with data/a2cubed_B8CDD4279DA2_fields.json; characters and starting sets:
data/a2cubed_filters_B8CD.json and ..._F.json. All neutral components with phase 0 are free, both members of hidden doublets too.
`table`: every term of W (degree <= KW), of the pair masses and N Nbar, of the Yukawas and L H N (<= KM vevs).
`walk`: as a2cubed_28_joint_walk.py; one draw of W is fixed, the masses and Yukawas are averaged over two draws.
Coefficients: random of modulus 0.5 to 1.5; cubic ones have the exact modulus of a2cubed_couplings.py. Units 1/sqrt(alpha').
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE classes
     ... python FILE adopt protected_two_sets.json F_masses
     ... python FILE table DIR SOURCE INDEX [KW KM]     (SOURCE: B8CD, B8CD_F or chars)
     ... python FILE walk DIR SOURCE INDEX SEED SECONDS OUT.json [NAME of a stored vacuum to start from, or the file of `fromset`]
     ... python FILE fromset DIR chars 4 OUT.json
     ... python FILE bound DIR SOURCE INDEX
     ... python FILE polish DIR OUT.json
     ... python FILE summary|loops OUT.json
"""

import ast
import itertools
import json
import os
import pickle
import sys
import time
from collections import Counter
from math import pi
from pathlib import Path
from types import SimpleNamespace

import a2cubed_28_joint as jt
import a2cubed_28_joint_walk as wk
import a2cubed_51_check_rules as ru
import a2cubed_couplings as co
import a2cubed_rules as rr
import a2cubed_solve as so
import a2cubed_two_loops as tl
import numpy as np

DELTA = (-7.79886, -7.59485, -7.98617)                                   # string thresholds Delta / k of this content (local-b8-hidden)
NU = float(os.environ.get("B8_NU", 0.4))                                 # weight of the neutrinos for each decade above 0.5 eV
GOOD = float(os.environ.get("B8_GOOD", 1e-26))                              # largest V of a vacuum; the runs of the report that kept all pairs massive had 1e-20
KEY, U, MS, VH = "B8CDD4279DA2", 432, jt.MS, 174.0
PAIRS = {"Q": ("Qb", "Q", "Qb Q"), "u": ("ub", "u", "ub u"), "d": ("db", "d", "db d"), "e": ("eb", "e", "eb e"), "L": ("H", "L", "H L")}
KIND = {"Q": "Q", "u": "u", "d": "d", "e": "e", "L": "L"}


def source(name, index):
    if name == "chars":                                                  # one character of each class (`classes`)
        s = json.loads((ru.DATA / "a2cubed_b8_walk_characters.json").read_text())[int(index)]
        return s, {ast.literal_eval(k): v for k, v in s["phases"].items()}
    s = json.loads((ru.DATA / f"a2cubed_filters_{name}.json").read_text())["sets"][int(index)]
    return s, {ast.literal_eval(k): v for k, v in s["phases"].items()}


class Size:
    """Modulus of a cubic coupling (a2cubed_couplings.Odd)."""

    def __init__(self, c):
        fl = rr.Fields(28)                                               # only for the metric of the right movers: the same torus
        self.c, self.o = c, co.Odd(SimpleNamespace(lat=SimpleNamespace(gram=c.g), m=fl.m))

    def __call__(self, idx):
        return float(self.o.coefficient([(int(self.c.n[i, 0] % 2), (*self.c.odd[i].tolist(), *self.c.ro[i].tolist())) for i in idx]))


def classes():
    """One character of every class of flat B + L - 2Y and baryon triality: same number of invariant fields and of terms of W by degree."""
    import a2cubed_51_neutrinos_scan as sc
    import a2cubed_filters_second as se

    c, con = se.case(KEY)[0], ru.Content(ru.DATA / f"a2cubed_{KEY}_fields.json")
    out = {}
    for chi in c.characters(3):
        for x, h, el in c.light(chi, 3):
            name = sc.KNOWN.get((3, h, el))
            if name in ("baryon triality", "B+L-2Y") and tuple(x) < tuple(-x % 3):
                val = c.co @ x % 3
                inv = [k for k, i in c.neutral if not val[i]]
                f = ru.Finder(con, [con.neutral[k] for k in inv], 3)
                key = f"{name}, {len(inv)} invariant fields, terms of W of degree 3 to 6: {[len(f.terms([], n)) for n in range(3, 7)]}"
                out.setdefault(key, {"name": key, "characters": 0, "chi": x.tolist(), "phases": {str(k): int(val[i]) for k, i in c.top.items()}, "set": [list(k) for k in inv], "|v|^2": [], "H_u": None})["characters"] += 1
    out = sorted(out.values(), key=lambda z: z["name"])
    (ru.DATA / "a2cubed_b8_walk_characters.json").write_text(json.dumps(out, separators=(",", ":")) + "\n")
    for i, z in enumerate(out):
        print(i, z["name"], z["characters"])


def adopt(path, name):
    """Add a set of data/protected_two_sets.json (local-protected-two) to the characters: the Z3 of B + L - 2Y that leaves all its fields invariant."""
    import a2cubed_51_neutrinos_scan as sc
    import a2cubed_filters_second as se

    s = next(z for z in json.loads(Path(path).read_text()) if z["name"] == name)
    con, on = ru.Content(ru.DATA / f"a2cubed_{KEY}_fields.json"), {}
    for z in s["fields"]:                                                # the numbering differs there: the charges, P_R and r_B fix the field
        k, = [k for k, i in con.neutral.items() if [con.q[i].tolist(), (6 * con.pr[i]).tolist(), (-con.r[i]).tolist()] == [z["charges"], z["P_R"], z["6r_B"]]]
        on[k] = float(z["|v|^2"])
    c, p = se.case(KEY)[0], ru.DATA / "a2cubed_b8_walk_characters.json"
    old = [z for z in json.loads(p.read_text()) if z["name"] != name]
    for chi in c.characters(3):
        for x, h, el in c.light(chi, 3):
            val = c.co @ x % 3
            if sc.KNOWN.get((3, h, el)) == "B+L-2Y" and not any(val[c.top[k]] for k in on):
                old.append({"name": name, "characters": 1, "chi": x.tolist(), "phases": {str(k): int(val[i]) for k, i in c.top.items()}, "set": [list(k) for k in on], "|v|^2": list(on.values()), "H_u": s["H_u"]})
                p.write_text(json.dumps(old, separators=(",", ":")) + "\n")
                print(name, "is source chars", len(old) - 1, "invariant fields", sum(not val[i] for _, i in c.neutral))
                return
    print("no character leaves these fields invariant")


def table(out, name, index, kw=8, km=8, ky=8):
    t0, kw, km = time.time(), int(kw), int(km)
    c = ru.Content(ru.DATA / f"a2cubed_{KEY}_fields.json")
    s, x = source(name, index)
    keys = sorted(k for k in c.by["1"] if not x[k])
    ids = np.array([c.neutral[k] for k in keys])
    o = np.argsort(ids)
    keys, ids = [keys[i] for i in o], ids[o]
    n, pos = len(ids), {int(i): a for a, i in enumerate(ids)}
    f, size = ru.Finder(c, ids, (max(kw, km) + 1) // 2), Size(c)
    names, shape, ten, ent, row, mod = [], {}, [], [], [], []

    def put(t, e, r, z):
        ten.append(names.index(t))
        ent.append(e)
        row.append([*(pos[i] for i in r), *[n] * (10 - len(r))])
        mod.append(z)

    def fill(t, legs, k0, k1):
        names.append(t)
        shape[t] = tuple(len(a) for a in legs)
        for e, z in enumerate(itertools.product(*legs)):
            if sum(x[k] for k, _ in z) % 3:
                continue
            for k in range(k0, k1 + 1):
                for r in f.terms([i for _, i in z], k):
                    put(t, e, r, size([*(i for _, i in z), *r]) if len(z) + k == 3 else 0.0)
        print(t, shape[t], sum(a == names.index(t) for a in ten), round(time.time() - t0), "s", flush=True)

    names.append("W")
    shape["W"] = (1,)
    for d in range(3, kw + 1):
        w = f.terms([], d)
        for r in w:
            put("W", 0, r, size(r) if d == 3 else 0.0)
        print("W of degree", d, len(w), round(time.time() - t0), "s", flush=True)
    for t, (_, _, op) in PAIRS.items():
        fill("M" + t, ru.legs(c, op), 1, km)
    net = {t: [sum(x[k] == p for k in c.by[b]) - sum(x[k] == -p % 3 for k in c.by[a]) for p in range(3)] for t, (a, b, _) in PAIRS.items()}
    ph = {t: int(np.argmax(v)) for t, v in net.items()}
    hu = -(ph["Q"] + ph["u"]) % 3
    ph |= {"Hu": hu, "Hd": -hu % 3, "N": -(ph["L"] + hu) % 3}
    q, uu, h = ru.legs(c, "Q u H")
    fill("yu", (q, uu, [z for z in h if x[z[0]] == hu]), 0, km)
    q, dd, el = ru.legs(c, "Q d L")
    hd = [z for z in el if x[z[0]] == ph["Hd"]]
    fill("yd", (q, dd, hd), 0, km)
    l1, _, ee = ru.legs(c, "L L e")
    fill("ye", ([z for z in l1 if x[z[0]] == ph["L"]], ee, hd), 0, km)
    nu = [(k, c.neutral[k]) for k in c.by["1"] if x[k] == ph["N"]]
    nb = [(k, c.neutral[k]) for k in c.by["1"] if x[k] == -ph["N"] % 3]
    if ph["N"]:
        fill("MN", (nb, nu), 1, km)
    h, el = ru.legs(c, "H L")
    fill("yn", ([z for z in el if x[z[0]] == ph["L"]], [z for z in h if x[z[0]] == hu], nu), 0, ky)
    up = {}
    for r in c.hroots:
        for a, b in itertools.permutations(range(n), 2):
            if keys[a][0] == keys[b][0] and (c.q[ids[b]] - c.q[ids[a]] == r).all():
                up[a] = b
    chol = np.linalg.cholesky(c.g.astype(float))
    al = c.q / U @ chol
    b = np.linalg.svd(al[[c.neutral[k] for k in c.by["1"]]], full_matrices=False)
    v = b[2][: int((b[1] > 1e-8).sum())].T
    cubic = [sorted({int(e // shape["yu"][2] // shape["yu"][1]) for e, t, r in zip(ent, ten, row, strict=True) if names[t] == "yu" and r[0] == n}),
             sorted({int(e % shape["yu"][2]) for e, t, r in zip(ent, ten, row, strict=True) if names[t] == "yu" and r[0] == n})]
    d = {"n": n, "keys": keys, "ids": ids, "names": names, "shape": shape, "ten": np.array(ten), "ent": np.array(ent), "pos": np.array(row), "size": np.array(mod), "phase": ph, "net": net,
         "rows": {t: [x[k] for k in c.by[a]] for t, (a, _, _) in PAIRS.items()}, "cols": {t: [x[k] for k in c.by[b]] for t, (_, b, _) in PAIRS.items()},
         "Q": al[ids] @ v, "xi": -(al.sum(0) @ v) / 48 / pi**2, "up": up, "cubic": cubic, "set": [keys.index(tuple(k)) for k in s["set"]], "|v|^2": s["|v|^2"], "H_u of the set": s["H_u"], "kw": kw, "km": km,
         "spin": [int(np.abs(c.hw[i]).sum()) for i in ids]}
    Path(out).mkdir(exist_ok=True)
    with open(f"{out}/{name}_{index}.pkl", "wb") as h:
        pickle.dump(d, h)
    print("invariant fields", n, "terms", len(ten), "net", net, "phases", ph, "cubic H_u", cubic[1], "SU(2) pairs", up, "rank", v.shape[1], "of the set", np.linalg.matrix_rank(d["Q"][d["set"]], 1e-7), flush=True)


def load(path, name, index):
    with open(f"{path}/{name}_{index}.pkl", "rb") as h:
        return pickle.load(h) | {"x": source(name, index)[1]}


class Pot(wk.Fast):
    """V of the invariant fields, from a table."""

    def __init__(self, d, k):
        self.n, self.k, self.Q, self.xi, self.pairs = d["n"], k, d["Q"], d["xi"], list(d["up"].items())
        dg = (d["pos"] < d["n"]).sum(1)
        self.part = []
        for j in range(3, k + 1):
            t = np.flatnonzero((d["ten"] == d["names"].index("W")) & (dg == j))
            if len(t):
                rows = [tuple(r[:j]) for r in d["pos"][t].tolist()]
                self.part.append((np.array([np.bincount(r, minlength=self.n) for r in rows]), so.invariants(rows, d["up"]), d["size"][t]))

    def draw(self, rng):
        x, c = [], []
        for m, s, z in self.part:
            a = s.T @ (s @ so.zs.coefficient(rng, s.shape[1]))
            if m[0].sum() == 3:
                k = np.abs(a) > 1e-12
                a[k] *= z[k] / np.abs(a[k])
            x.append(m)
            c.append(a)
        x, c = np.vstack(x), np.concatenate(c)
        ok = np.abs(c) > 1e-12
        self.x, self.c = x[ok], c[ok]
        return self.x, self.c

    def f(self, v, k):
        g, h = super().f(v, k)
        return np.where(np.abs(g) > 1e-60, g, 0), np.where(np.abs(h) > 1e-60, h, 0)   # denormal numbers stop LAPACK


class Loops(jt.Forces):
    """The same running without the string thresholds of content 28."""

    def __init__(self):
        old = tl.Model.__init__
        tl.Model.__init__ = lambda s, *a, **k: old(s, *a, **{**k, "delta": (0, 0, 0)})
        try:
            super().__init__()
        finally:
            tl.Model.__init__ = old

    def __call__(self, pairs):
        f = self.f0 - sum(self.shift(t, np.log(np.maximum(m, 1.0))) for t, m in pairs.items())
        return np.abs(f).max(2).min(0)


def null(m, k):
    """Orthonormal vectors (columns) of the k smallest singular directions on the right."""
    return np.linalg.svd(m)[2].conj().T[:, m.shape[1] - k:]


class Phys:
    def __init__(self, d):
        self.d, self.f = d, Loops()
        self.on = d["ten"] != d["names"].index("W")
        c, p = ru.Content(ru.DATA / f"a2cubed_{KEY}_fields.json"), d["phase"]["N"]
        self.eaten = []                                                  # (hidden root, N or Nbar, invariant field): root vector times vevs
        for side in (p, -p % 3):
            f = [k for k in c.by["1"] if d["x"][k] == side]
            self.eaten.append(np.array([[[a[0] == k[0] and (c.q[c.neutral[k]] - c.q[i] == r).all() for a, i in zip(d["keys"], d["ids"], strict=True)] for k in f] for h in c.hroots for r in (h, -h)], float))

    def draw(self, rng):
        z = self.d["size"]
        self.c = np.where(z != 0, z, rng.uniform(0.5, 1.5, len(z))) * np.exp(2j * pi * rng.random(len(z)))

    def tensors(self, v):
        d, out = self.d, {}
        w = self.c * np.append(v, 1)[d["pos"]].prod(1)
        for i, t in enumerate(d["names"]):
            if t != "W":
                k = d["ten"] == i
                s = int(np.prod(d["shape"][t]))
                out[t] = (np.bincount(d["ent"][k], w[k].real, s) + 1j * np.bincount(d["ent"][k], w[k].imag, s)).reshape(d["shape"][t])
        return out

    def numbers(self, v):
        d, t = self.d, self.tensors(v)
        ph, tiny = d["phase"], 1e-15
        sv = {k: np.linalg.svd(t["M" + k], compute_uv=False) for k in PAIRS}
        r, c = np.array(d["rows"]["L"]), np.array(d["cols"]["L"])
        same = ph["L"] == ph["Hd"]                                       # baryon triality: H_d and the leptons mix
        a = t["ML"][np.ix_(r == ph["Hu"], c == ph["Hd"])]
        z = np.random.default_rng(6).normal(size=a.shape)
        z[d["cubic"][1]] = 0                                             # picks the H_u of the top if several pairs are massless
        ua, sa, va = np.linalg.svd(a + tiny * z)
        rest = [np.linalg.svd(t["ML"][np.ix_(r == p, c == -p % 3)], compute_uv=False) for p in range(3) if p != ph["Hu"]]
        el = np.concatenate([sa[:-1], *rest])
        hu, hd = ua[:, -1].conj(), va[len(a) - 1].conj()                 # light: sum conj(h_i) H_i
        li = {k: null(t["M" + k], t["M" + k].shape[1] - t["M" + k].shape[0]) for k in "Qude"}
        ml = t["ML"][np.ix_(r == -ph["L"] % 3, c == ph["L"])]
        ll = va[len(a):].conj().T if same else null(ml, ml.shape[1] - ml.shape[0])
        yu = np.einsum("abc,ai,bj,c->ij", t["yu"], li["Q"], li["u"], hu)
        yd = np.einsum("abc,ai,bj,c->ij", t["yd"], li["Q"], li["d"], hd)
        ye = np.einsum("abc,ai,bj,c->ij", t["ye"], ll, li["e"], hd)
        if ph["N"]:
            m, (y, x) = t["MN"], (np.einsum("rin,n->ir", z, v) for z in self.eaten)
            x, y = (z @ np.linalg.svd(z, full_matrices=False)[2].conj().T for z in (x, y))     # orthogonal columns: Goldstone directions of the hidden vectors that carry Z3 charge
            x, y = (z[:, np.linalg.norm(z, axis=0) > 1e-9] for z in (x, y))
            x, y = (z / np.linalg.norm(z, axis=0) for z in (x, y))
            m = m - x.conj() @ (x.T @ m)                                 # F = 0 and gauge invariance: no mass from W along them
            m = np.vstack([m - (m @ y) @ y.conj().T, y.conj().T])        # the gauginos take the ones among the N
            mn = np.linalg.svd(m, compute_uv=False)
            bad = m.shape[1] - int((mn > 1e-13).sum()) - (t["MN"].shape[1] - t["MN"].shape[0])   # more than three light N
            ln = null(m, m.shape[1] - int((mn > 1e-13).sum()))
        else:                                                            # the N are the invariant fields: only those that stay massless in W
            hs = self.pot.f(v, self.pot.k)[1]
            hs = np.r_[hs, np.sqrt(2) * (self.pot.Q * np.conj(v)[:, None]).T]   # and that no gaugino takes
            mn = np.linalg.svd(hs, compute_uv=False)
            bad = int((mn < 1e-9).sum())
            ln = null(hs, bad) if bad else np.zeros((len(v), 1))
            mn = mn[mn >= 1e-9]
        yn = np.einsum("abc,ai,b,cj->ij", t["yn"], ll, hu, ln)
        s = lambda m: np.r_[np.zeros(max(0, 3 - min(m.shape))), np.sort(np.linalg.svd(m, compute_uv=False))]   # noqa: E731
        out = {"d": np.sort(sv["d"]), "Q": np.sort(sv["Q"]), "u": np.sort(sv["u"]), "e": np.sort(sv["e"]), "L": np.sort(el), "mu": float(sa[-1]),
               "top weight": float((np.abs(hu[d["cubic"][1]]) ** 2).sum()), "yu": s(yu)[-3:], "yd": s(yd)[-3:], "ye": s(ye)[-3:], "N pairs without mass": bad, "lightest N pair": float(mn[mn >= 1e-13].min(initial=1)),
               "neutrinos, eV": (s(yn)[-3:] * VH * 1e9).tolist(), "yn": s(yn)[-3:]}
        if same:
            out["Q L d, L L e"] = [float(np.abs(np.einsum("abc,ai,bj,ck->ijk", t["yd"], li["Q"], li["d"], ll)).max()), float(np.abs(np.einsum("abc,ai,bj,ck->ijk", t["ye"], ll, li["e"], ll)).max())]
        out["forces"] = self.f({k: MS * np.maximum(out[k], 1e-15) for k in PAIRS})
        return out


def points(r):
    """2 passes, 1 nearly, 0 fails: points 2 to 13 of the report; 8 and 9 hold by symmetry (checked in `exact`)."""
    up, dn, le, nu = r["yu"], r["yd"], r["ye"], r["neutrinos, eV"]
    rk = lambda y: y[0] > 1e-12  # noqa: E731
    col = sum(int((r[k] < 1e-12).sum()) for k in "dQu")
    e, el, f = int((r["e"] < 1e-12).sum()), int((r["L"] < 1e-12).sum()), float(r["forces"].min())
    ok = [(r["mu"] * MS <= 1e10, r["mu"] * MS <= 1e12), (r["top weight"] >= .9, r["top weight"] >= .3), (col == 0, col <= 1), (e == 0, e <= 1), (el == 0, el <= 1), (f <= .5, f <= 1.5), (True, True), (True, True),
          (rk(up) and up[1] <= .03 * up[2] and up[0] <= 1e-3 * up[2], rk(up)), (rk(dn) and 1e-3 <= dn[2] / up[2] <= .1, rk(dn)), (rk(le) and .1 <= le[2] / max(dn[2], 1e-30) <= 10, rk(le)),
          (.03 <= nu[2] <= .5 and nu[1] > 1e-4, nu[2] <= 50)]
    return [2 if a else int(b) for a, b in ok]


def judge(r):
    """Sum of penalties of one draw."""
    lg = lambda x: float(np.log10(x + 1e-30))  # noqa: E731
    c = {"massless": 1.2 * sum(min(max(0, -11 - lg(x)), 4) for k in PAIRS for x in r[k]), "forces": 0.5 * min(float(r["forces"].min()), 25), "mu": 0.6 * max(0, lg(r["mu"] * MS) - 10),
         "top": 7 * max(0, 0.9 - r["top weight"]), "margin": 0.6 * min(max(0, -4.5 - lg(r["L"].min())), 6) * 0.5, "neutrinos": NU * max(0, lg(r["neutrinos, eV"][2]) + 0.3)}
    top, fl = max(r["yu"][2], 1e-3), 0.0
    for t, s in jt.WANT.items():
        for x, (g, h) in zip(r[t], s, strict=True):
            fl += min(max(0, abs(lg(max(x, 1e-30) / top) - g) - h), 7)
    c["flavour"] = 0.4 * fl
    return c


def cost(ph, v, seeds):
    tot, num = 0.0, []
    for s in seeds:
        ph.draw(np.random.default_rng(s))
        r = ph.numbers(v)
        num.append(r)
        tot += sum(judge(r).values()) / len(seeds)
    return tot + 25 * max(0, np.abs(v).max() - 0.3), num


def brief(r):
    g = lambda x: [float(f"{t:.1e}") for t in np.atleast_1d(x)]  # noqa: E731
    return {"mu GeV": g(r["mu"] * MS)[0], "top w": round(r["top weight"], 2), "forces": round(float(r["forces"].min()), 1), "m_S": float(f"{jt.FMS[r['forces'].argmin()]:.0e}"), **{k: g(r[k]) for k in ("Q", "u", "d", "e", "L", "yu", "yd", "ye")},
            "nu eV": g(r["neutrinos, eV"]), "N light": r["N pairs without mass"]}


def flat_point(q, xi, y0):
    """|v|^2 >= 0 near y0 with D = 0 (exponentiated, as a2cubed_28_joint.Joint.flat)."""
    j = SimpleNamespace(q=q, t=-xi, y0=0.01)
    return jt.Joint.flat(j, np.arange(len(q)), y0)


def settle(m, v, nfev=300):
    """The vacuum that least squares and Newton reach from v, or None."""
    try:
        v = m.solve(v, m.k, None, nfev)[0]
        v, V = wk.project(m, v, m.k, 40, wk.CUT / 100, 1e-28)
    except np.linalg.LinAlgError:
        return None
    if V > GOOD or np.abs(v).max() > 0.6 or np.linalg.matrix_rank(m.Q[np.abs(v) > 1e-6], 1e-6) < m.Q.shape[1]:
        return None
    return v


def scan(m, ph, d, rng, seconds, like=None):
    """Vacua near random D-flat points; F = 0 switches off different fields in each (different branches). Sorted by cost."""
    t0, out, n = time.time(), [], 0
    while time.time() - t0 < seconds:
        n += 1
        y = 0.01 * np.exp(rng.choice([1, 2, 3]) * rng.normal(size=m.n))
        if rng.random() < 0.5:                                           # the stored set large, the rest smaller
            y[np.setdiff1d(np.arange(m.n), d["set"])] *= 0.1
        if like is not None:                                             # the sizes of a vacuum of another draw, changed a little
            y = np.abs(like) ** 2 * np.exp(rng.choice([0.1, 0.5, 1]) * rng.normal(size=m.n)) + 1e-6
        y = flat_point(d["Q"], d["xi"], y)
        if y is None or y.max() > 0.25:
            continue
        turn = 2 * pi * rng.random(m.n) if like is None else np.angle(like) + (0.3 if np.iscomplex(like).any() else 9) * rng.normal(size=m.n)
        v = settle(m, np.sqrt(y) * np.exp(1j * turn))
        if v is not None:
            c, r = cost(ph, v, (0,))
            out.append((c, v, r[0]))
    out.sort(key=lambda z: z[0])
    count = lambda f: {str(k): z for k, z in Counter(f(r) for _, _, r in out).most_common(6)}  # noqa: E731
    stat = {"starts": n, "vacua": len(out), "massless Q u d e L": count(lambda r: tuple(int((r[k] < 1e-12).sum()) for k in PAIRS)), "rank up down lepton": count(lambda r: tuple(int((r[k] > 1e-12).sum()) for k in ("yu", "yd", "ye"))),
            "all pairs massive": sum(all((r[k] > 1e-12).all() for k in PAIRS) for _, _, r in out), "least miss of the forces": min((float(r["forces"].min()) for _, _, r in out), default=None)}
    print("  scan", stat, flush=True)
    return out, stat


def jump(m, v, rng):
    """Another branch: a few fields take a new size and the equations are solved again."""
    y = np.abs(v) ** 2 + 1e-6
    k = rng.choice(m.n, int(rng.integers(1, 5)), replace=False)
    y[k] = 0.01 * np.exp(1.5 * rng.normal(size=len(k)))
    y = flat_point(m.Q, m.xi, y)
    if y is None or y.max() > 0.25:
        return None
    return settle(m, np.sqrt(y) * np.exp(1j * np.where(np.abs(v) > 1e-9, np.angle(v), 2 * pi * rng.random(m.n))), 150)


def walk(m, ph, v, seconds, rng, seeds=(0, 1), show=True):
    t0, n, ok, k = time.time(), 0, 0, m.k
    last = t0
    c, num = cost(ph, v, seeds)
    best, step, base = (c, v, num), 0.05, wk.flat(m, v, k)
    print("  start cost", round(c, 2), "flat directions", len(base), "of which broken gauge phases", m.Q.shape[1], points(num[0]), flush=True)
    while (t := time.time() - t0) < seconds:
        temp = 0.7 * (1 - t / seconds) ** 2 + 0.02
        n += 1
        if c > best[0] + 3 or step < 2e-3:                               # lost or stuck: back to the best vacuum
            v, c, step = best[1], best[0], 0.05
            base = wk.flat(m, v, k)
        far = rng.random() < 0.08
        w = np.tile(np.abs(v) + 1e-3, 2)
        z = wk.real(v) + step * (base.T @ (base @ (w * rng.normal(size=2 * m.n))))
        if far:
            x = jump(m, v, rng)
            if x is None:
                continue
        else:
            try:
                x, V = wk.project(m, z[: m.n] + 1j * z[m.n:], k, 12, wk.CUT, GOOD / 100)
            except np.linalg.LinAlgError:                                # LAPACK fails now and then on matrices with entries of 1e-50
                continue
            if V > GOOD or np.linalg.matrix_rank(m.Q[np.abs(x) > 1e-6], 1e-6) < m.Q.shape[1]:
                step *= 0.9
                continue
        cx, nx = cost(ph, x, seeds)
        if cx < c - temp * np.log(rng.random() + 1e-300):
            try:
                new = wk.flat(m, x, k)
            except np.linalg.LinAlgError:
                continue
            v, c, ok, base = x, cx, ok + 1, new
            step = step if far else min(step * 1.15, 0.5)
            if c < best[0]:
                best = c, v, nx
        elif not far:
            step *= 0.96
        if show and time.time() - last > 60:
            last = time.time()
            print("  ", round(t), "s", n, ok, "step", round(step, 4), "cost", round(c, 2), "best", round(best[0], 2), points(best[2][0]), brief(best[2][0]), "|v|", round(np.abs(best[1]).max(), 2), flush=True)
    return best


def two_loops(r, delta=(0, 0, 0)):
    """(least miss, m_S) with the two-loop code, every pair at its own mass (at least 1 TeV)."""
    import a2cubed_two_loops_heavy as hv

    best = (99.0, 0.0)
    num = {k: len(r[k]) for k in PAIRS}
    ln = np.log(np.concatenate([np.maximum(MS * np.array(r[k]), 1e3) for k in PAIRS]))
    x = np.arange(5.6, 30, 0.1)
    for ms in jt.FMS:
        m = hv.Heavy(ms, content=num, split=True, delta=delta)
        z = np.column_stack([x, np.full(len(x), np.log(ms)), np.tile(ln, (len(x), 1))])
        with np.errstate(all="ignore"):
            f = np.abs(m.miss(z)).max(1)
        best = min(best, (float(np.nanmin(f)), float(ms)))
    return best


def loops(out):
    """Two-loop check of the stored vacua, first six draws: miss at one loop with the average shift; two loops; two loops with thresholds."""
    for n, q in json.loads(Path(out).read_text()).items():
        print(n, [(round(min(r["forces"]), 2), *(float(f"{y:.2g}") for y in (*two_loops(r), *two_loops(r, DELTA)))) for r in q.get("solved", q)["draws of masses"][:6]], flush=True)


def scaled(d):
    """|v|^2 of the starting set, scaled to cancel the D term."""
    y = np.zeros(d["n"])
    y[d["set"]] = d["|v|^2"]
    a = y @ d["Q"]
    y *= (a @ d["xi"]) / (a @ a)
    print("  the scaled set misses D = 0 by", np.abs(y @ d["Q"] - d["xi"]).max(), "largest |v|", np.sqrt(y.max()))
    y[d["set"]] = np.maximum(y[d["set"]], 1e-4)
    return y


def fromset(path, name, index, out, starts=25):
    """F = D = 0 solved from the starting set (V < 1e-26), the other fields starting at a small size: what is left, whatever the rank of broken charges."""
    d = load(path, name, index)
    y0, rows = scaled(d), []
    for s in (1, 2, 3, 4, 5):
        m, ph, rng = Pot(d, d["kw"]), Phys(d), np.random.default_rng(s)
        m.draw(rng)
        ph.pot = m
        ph.draw(np.random.default_rng(100))
        for small in (1e-6, 1e-4, 1e-3):
            for _ in range(int(starts)):
                y = flat_point(d["Q"], d["xi"], y0 * np.exp(rng.choice([0.1, 0.5, 1]) * rng.normal(size=m.n)) + small * np.exp(rng.normal(size=m.n)))
                if y is None:
                    continue
                try:
                    v = m.solve(np.sqrt(y) * np.exp(2j * pi * rng.random(m.n)), m.k, None, 300)[0]
                    v, V = wk.project(m, v, m.k, 40, wk.CUT / 100, GOOD / 100)
                except np.linalg.LinAlgError:
                    continue
                a = np.abs(v)
                if V > GOOD or a.max() > 0.4:
                    continue
                r, dead = ph.numbers(v), (m.x @ (a <= 1e-9)) == 0
                rows.append({"draw of W": s, "small": small, "V": V, "largest vev": float(a.max()), "rank": int(np.linalg.matrix_rank(m.Q[a > 1e-6], 1e-6)), "fields on": int((a > 1e-9).sum()), "terms of W made of the vevs": int(dead.sum()),
                             "massless Q u d e L": [int((r[k] < 1e-12).sum()) for k in PAIRS], "Q": r["Q"].tolist(), "ranks up down lepton": [int((r[k] > 1e-12).sum()) for k in ("yu", "yd", "ye")], "nu3 eV": r["neutrinos, eV"][2], "forces": float(r["forces"].min()), "points": points(r),
                             "v": [[float(z.real), float(z.imag)] for z in v]})
        print("draw", s, "vacua", len(rows), Counter((r["rank"], *r["massless Q u d e L"]) for r in rows).most_common(8), flush=True)
    Path(out).write_text(json.dumps(rows) + "\n")
    print("second Q pair massive", [(r["draw of W"], r["rank"], r["fields on"], r["terms of W made of the vevs"], r["massless Q u d e L"], r["ranks up down lepton"], f"Q {r['Q'][0]:.0e} V {r['V']:.0e} nu3 {r['nu3 eV']:.0e}") for r in rows if r["massless Q u d e L"][0] == 0][:40])
    print("rank 14", sum(r["rank"] == 14 for r in rows), "fewest massless pairs with rank 14", min((sum(r["massless Q u d e L"]) for r in rows if r["rank"] == 14), default=None), "largest vev", max(r["largest vev"] for r in rows))


def record(ph, v, seeds):
    out = []
    for s in seeds:
        ph.draw(np.random.default_rng(s))
        r = ph.numbers(v)
        out.append({k: (x.tolist() if isinstance(x, np.ndarray) else x) for k, x in r.items()} | {"points": points(r)})
    return out


def run(path, name, index, seed, seconds, out, like="", k=0):
    d = load(path, name, index)
    k, rng = int(k) or d["kw"], np.random.default_rng(int(seed))
    m, ph = Pot(d, k), Phys(d)
    m.draw(rng)
    ph.pot = m
    tag = ", like " + Path(like).stem if like else ""
    like = np.array([complex(*z) for z in json.loads(Path(out).read_text())[like]["solved"]["v"]]) if like and not like.endswith(".json") else like or None
    if like is None:
        out1, stat = scan(m, ph, d, rng, float(seconds) / (4 if like is None else 10), like)
    elif isinstance(like, str):                                          # the vacua of `fromset` with every charge broken
        out1 = [np.array([complex(*z) for z in r["v"]]) for r in json.loads(Path(like).read_text()) if r["draw of W"] == int(seed) and r["rank"] == m.Q.shape[1]]
        out1, stat = sorted(((cost(ph, v, (0,))[0], v) for v in out1), key=lambda z: z[0]), {"starts": len(out1)}
    else:
        out1, stat = scan(m, ph, d, rng, float(seconds) / (4 if like is None else 10), like)
    print(name, index, "seed", seed, "best starts", [round(z[0], 1) for z in out1[:5]], flush=True)
    ends = [walk(m, ph, z[1], float(seconds) * (0.25 if like is None else 0.3), rng) for z in out1[:3]]
    c, v, _ = min(ends, key=lambda z: z[0])
    ends = [round(float(z[0]), 2) for z in ends]
    x, V = wk.project(m, v, k, 60, wk.CUT / 100, 1e-28)
    if np.abs(np.abs(x) - np.abs(v)).max() < 0.02 and V < (m.residual(wk.real(v), k)[0] ** 2).sum():
        v = x
    a = np.abs(v)
    lone = [int((r > 0).sum()) for r in m.x[(m.x @ (a <= 1e-9)) == 0]]
    deg = m.x[(m.x @ (a <= 1e-9)) == 0].sum(1)
    rec = {"source": name, "index": int(index), "seed": int(seed), "degree of W": k, "V": float((m.residual(wk.real(v), k)[0] ** 2).sum()), "cost": c, "scan": stat, "costs of the three walks": ends, "largest vev": float(a.max()), "median vev": float(np.median(a[a > 1e-3])),
           "fields on": np.flatnonzero(a > 1e-9).tolist(), "rank": int(np.linalg.matrix_rank(m.Q[a > 1e-6], 1e-6)), "terms of W made of the vevs": len(lone), "first degree": int(deg.min()) if len(deg) else None,
           "v": [[float(z.real), float(z.imag)] for z in v], "draws of masses": record(ph, v, range(100, 112))}
    p = Path(out)
    old = json.loads(p.read_text()) if p.exists() else {}
    aim = "" if NU == 0.4 else f", neutrino weight {NU}"
    old[f"{name} {index}, seed {seed}, degree {k}{tag}{aim}"] = rec
    p.write_text(json.dumps(old, separators=(",", ":")) + "\n")
    show(f"{name} {index} seed {seed}", rec)


def show(name, q):
    rows = q["draws of masses"]
    p = np.array([r["points"] for r in rows])
    f = {"mu GeV": lambda r: r["mu"] * MS, "top weight": lambda r: r["top weight"], "forces": lambda r: min(r["forces"]), "m_S": lambda r: jt.FMS[int(np.argmin(r["forces"]))], "charm/top": lambda r: r["yu"][1] / r["yu"][2], "up/top": lambda r: r["yu"][0] / r["yu"][2],
         "bottom/top": lambda r: r["yd"][2] / r["yu"][2], "strange/bottom": lambda r: r["yd"][1] / r["yd"][2], "tau/bottom": lambda r: r["ye"][2] / r["yd"][2], "nu3 eV": lambda r: r["neutrinos, eV"][2], "nu2 eV": lambda r: r["neutrinos, eV"][1],
         "N light": lambda r: r["N pairs without mass"], "order of the second Q pair": lambda r: np.log(r["Q"][0]) / np.log(q["median vev"]), "order of L Hu N, heaviest": lambda r: np.log(max(r["yn"][2], 1e-300)) / np.log(q["median vev"]),
         "median vev": lambda r: q["median vev"], **{f"lightest {k}": lambda r, k=k: min(r[k]) for k in PAIRS}}
    print(name, "| cost", round(q["cost"], 2), "V", f"{q['V']:.0e}", "largest vev", round(q["largest vev"], 2), "on", len(q["fields on"]), "rank", q["rank"], "W of vevs", q["terms of W made of the vevs"], "first degree", q["first degree"])
    print("   pass (2-13)", (p == 2).mean(0).round(2).tolist(), "\n   or nearly  ", (p > 0).mean(0).round(2).tolist())
    with np.errstate(all="ignore"):
        print("  ", {k: float(f"{np.median([g(r) for r in rows]):.2g}") for k, g in f.items()}, flush=True)


def bound(path, name, index):
    """Rank of every matrix with all invariant fields on at random sizes: no vacuum with this symmetry does better up to KM vevs."""
    d = load(path, name, index)
    ph, rng = Phys(d), np.random.default_rng(0)
    ph.draw(rng)
    t = ph.tensors(rng.uniform(0.5, 1.5, d["n"]) * np.exp(2j * pi * rng.random(d["n"])))
    rank = {k: int(np.linalg.matrix_rank(z, 1e-7)) for k, z in t.items() if z.ndim == 2}
    low = {k: int((d["pos"][d["ten"] == d["names"].index(k)] < d["n"]).sum(1).min()) for k in d["names"] if k != "W"}
    print(name, index, "invariant", d["n"], "massless at every vacuum up to", d["km"], "vevs", {k: min(t[k].shape) - r - (k == "ML") for k, r in rank.items()}, "(ML: one Higgs pair left out) | lowest number of vevs", low, flush=True)


def polish(path, out, most=4000):
    """Damped least squares from every stored vacuum down to V < 1e-28: does the second Q pair keep its mass when F = 0 is really solved?"""
    old = json.loads(Path(out).read_text())
    for tag, q in old.items():
        q.pop("solved", None)
        d = load(path, q["source"], q["index"])
        m, ph, k = Pot(d, q["degree of W"]), Phys(d), q["degree of W"]
        m.draw(np.random.default_rng(q["seed"]))
        ph.pot = m
        ph.draw(np.random.default_rng(100))
        z = z0 = wk.real(np.array([complex(*x) for x in q["v"]]))
        r, jac = m.residual(z, k)
        V, lam, rows, goal, steps = float((r**2).sum()), 1e-12, [], 1e-20, int(most)
        print(tag, "| V of the file", f"{q['V']:.1e}", "computed", f"{V:.1e}", flush=True)
        for n in range(steps + 1):
            if V <= goal or n >= steps:
                v = z[: m.n] + 1j * z[m.n:]
                x = ph.numbers(v)
                rows.append([n, V, float(np.abs(z - z0).max()), float(x["Q"][0]), float(x["d"][0]), float(x["yd"][2]), float(x["neutrinos, eV"][2]), int((np.abs(v) > 1e-9).sum())])
                print("   step", n, dict(zip(("V", "moved", "second Q", "lightest d", "bottom", "nu3 eV", "fields above 1e-9"), (float(f"{a:.1e}") for a in rows[-1][1:]), strict=True)), flush=True)
                goal = min(goal, V) / 100
                if V < 1e-28 or n >= steps:
                    break
            u, s, vt = np.linalg.svd(jac, full_matrices=False)
            for _ in range(30):
                y = z - vt.T @ (s / (s**2 + lam) * (u.T @ r))
                r1, j1 = m.residual(y, k)
                if (r1**2).sum() < V:
                    z, r, jac, V, lam = y, r1, j1, float((r1**2).sum()), max(lam / 5, 1e-26)
                    break
                lam *= 4
            else:
                steps = n + 1                                            # no step helps: stop at the next turn
        q["polished"] = {"columns": "step, V, largest change of a vev, second Q pair, lightest d pair, bottom, heaviest neutrino in eV, fields above 1e-9", "rows": rows}
        v = z[: m.n] + 1j * z[m.n:]
        if V > 1e-24:                                                    # still not solved: the vevs below 1e-4 go to zero and Newton solves again
            v, V = wk.project(m, np.where(np.abs(v) < 1e-4, 0, v), k, 60, 1e-10, 1e-29)
        a = np.abs(v)
        dead = (m.x @ (a <= 1e-9)) == 0
        x = record(ph, v, range(100, 112))
        q["solved"] = {**q, "V": V, "largest vev": float(a.max()), "median vev": float(np.median(a[a > 1e-3])), "fields on": np.flatnonzero(a > 1e-9).tolist(), "rank": int(np.linalg.matrix_rank(m.Q[a > 1e-6], 1e-6)),
                       "terms of W made of the vevs": int(dead.sum()), "first degree": int(m.x[dead].sum(1).min()) if dead.any() else None, "v": [[float(y.real), float(y.imag)] for y in v], "draws of masses": x,
                       "cost": sum(sum(judge({**y, "forces": np.array(y["forces"]), **{c: np.array(y[c]) for c in PAIRS}}).values()) for y in x) / len(x)}
        show("   solved: " + tag, q["solved"])
    Path(out).write_text(json.dumps(old, separators=(",", ":")) + "\n")


def summary(out):
    for n, q in sorted(json.loads(Path(out).read_text()).items(), key=lambda z: z[1]["cost"]):
        show(n, q)


if __name__ == "__main__":
    {"classes": classes, "adopt": adopt, "fromset": fromset, "table": table, "walk": run, "summary": summary, "bound": bound, "loops": loops, "polish": polish}[sys.argv[1]](*sys.argv[2:])
