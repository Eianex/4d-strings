"""Vacuum tests of model 2790 (2, 0) of z3xz6-search (task z3xz6-2790); also A6-1-2.

`proton`  inside each matter parity: orders of Q Q D, Q L d, D u e, u d d, D d, and the size of
          Q Q Q L and u u d e from the direct term and from the exchange of colour triplets.
Run: PYTHONPATH=.:../../../src python FILE proton NAME [K]      NAME = 2790 or A6-1-2
"""

import functools
import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
import scipy.sparse as ss
import z3xz6_check_orders as zo
import z3xz6_rank as rk
import z3xz6_vacua as vc
import z3xz6_yukawas as yk
from scipy.optimize import Bounds, LinearConstraint, milp


@functools.cache
def load(name):
    if name != "2790":
        return yk.Model(name)
    rows = json.loads((yk.HERE / "z3xz6_search.json").read_text(encoding="utf8"))["models"]
    return rk.load(next(r for r in rows if r["name"] == "Ac2790t2l0h2y1"))


@functools.cache
def parities(m):
    """[(even positions in m.s, phases of all fields / 2, record)] without u d d, Q L d, L L e;
    phases: 0 even, 1 odd, made real with the torus of the Standard Model."""
    c = rk.Characters(vc.Monomials(m, 1))
    torus, out = vc.sm_torus(c), []
    for chis in vc.even_sets(c, 2).values():
        for chi in chis:
            y = vc.straighten(c, chi, 2, torus)
            r = c.test(*y) if y else None
            if r and not (r["udd"] or r["QLd"] or r["LLe"]):
                out.append((c.values(*y)[0], r))
    return sorted(out, key=lambda t: -len(t[1]["even"]))


def aligned(m):
    """Sets of components with one index for each copy: the colour components of 2790 are not
    stored in the same order."""
    f, par = m.f, list(range(len(m.f.f)))

    def find(i):
        while par[i] != i:
            i = par[i]
        return i

    for t in zo.lowering(f):
        i, j = next(iter(t.items()))
        if f.f[i].lab != f.f[j].lab:  # colour and weak roots only
            for a, b in t.items():
                par[find(a)] = find(b)
    g = m.sets()
    g["Q2"], g["Q3-"] = m.ids(1, -1, 1, 1), m.ids(-1, 0, -1, 1)
    for ref, names in (
        ("Q", ("Q-", "Q2", "Q3-")),
        ("u", ("u1", "u2")),
        ("d", ("d1", "d2")),
        ("Hu+", ("Hu-",)),
        ("L-", ("L+",)),
    ):
        for n in names:
            at = {find(i): i for i in g[n]}
            g[n] = [at[find(i)] for i in g[ref]]
    return g


class Parity:
    def __init__(self, m, x, rec, half=3):
        self.m, self.x, self.rec, self.n = m, x, rec, rec["n"]
        self.ids = [int(m.s[i]) for i in rec["even"]]
        self.mo = vc.Monomials(m, half, self.ids)
        g = self.g = aligned(m)
        q, u = x[g["Q"][0]], x[g["u"][0]]
        self.hu = [i for i, f in enumerate(g["Hu+"]) if (q + u + x[f]) % self.n == 0]
        ph = {int(-x[g["Hu+"][i]]) % self.n for i in self.hu}
        self.hd = [j for j, f in enumerate(g["L-"]) if x[f] % self.n in ph]
        self.lep = [j for j in range(len(g["L-"])) if j not in self.hd]
        low = {-(q + x[g["L-"][j]]) % self.n for j in self.hd}  # d of the families
        self.dodd = [j for j, f in enumerate(g["d"]) if x[f] % self.n in low]
        self.deven = [j for j in range(len(g["d"])) if j not in self.dodd]
        ev = {int(-x[g["d"][j]]) % self.n for j in self.deven}
        self.Deven = [i for i, f in enumerate(g["D"]) if x[f] % self.n in ev]

    def orders(self, lists, kmax):
        a = np.full([len(t) for t in lists], 99)
        for i in itertools.product(*map(range, a.shape)):
            f = tuple(t[k] for t, k in zip(lists, i, strict=True))
            for k in range(max(0, 3 - len(f)), kmax + 1):
                if any(vc.present(self.mo, f, r) for r in self.mo.find(f, k).tolist()):
                    a[i] = k
                    break
        return a


def sample(rng, orders, v):
    c = rng.uniform(1 / 3, 3, orders.shape) * np.exp(2j * np.pi * rng.random(orders.shape))
    return np.where(orders < 99, c * v ** np.minimum(orders, 99).astype(float), 0)


def tensors(p, k):
    """Orders of the operators that a colour triplet pair turns into Q Q Q L and u u d e, of the
    direct terms and of the Yukawa matrices, inside the parity."""
    g, dd = p.g, p.deven
    de = [g["D"][a] for a in p.Deven]
    d = [g["d"][a] for a in dd]
    odd = [g["d"][a] for a in p.dodd]
    lep = [g["L-"][a] for a in p.lep]
    return {
        "QQD": p.orders((g["Q2"], g["Q3-"], de), k),
        "QLd": p.orders((g["Q"], lep, d), k),
        "Due": p.orders((de, g["u"], g["e"]), k),
        "udd": p.orders((g["u1"], [g["d2"][a] for a in p.dodd], d), k),
        "Dd": p.orders((de, d), max(k, 6)),
        "QQQL": p.orders((g["Q"], g["Q2"], g["Q3-"], lep), k),
        "uude": p.orders((g["u1"], g["u2"], odd, g["e"]), k),
        "up": p.orders((g["Q"], g["u"], [g["Hu-"][a] for a in p.hu]), k),
        "down": p.orders((g["Q"], odd, [g["L-"][a] for a in p.hd]), k),
    }


def proton(name, k=5, draws=200):
    """Median size (units 1/M_s) in the basis of up-quark mass states 1, 2, 3 = top."""
    t0, k, m, out = time.time(), int(k), load(name), []
    print(name, "neutral", len(m.s), "pairs", {a: len(b[0]) for a, b in rk.types(m).items()})
    top = np.argwhere(rk.tensor(m, ("Q", "u", "Hu-")) > 0)
    print("cubic Q u H_u", top.tolist())
    for x, rec in parities(m):
        p = Parity(m, x, rec)
        t = tensors(p, k)
        print("\n== parity", len(p.ids), "even | H_u", p.hu, "H_d", p.hd, "| D even", p.Deven,
              "d even", p.deven, "d odd", p.dodd, "|", round(time.time() - t0), "s")  # fmt: skip
        for a, b in t.items():
            print("  ", a, b.shape, dict(sorted(Counter(b[b < 99].tolist()).items())), flush=True)
        print("   QQQL direct at the lowest order", np.argwhere(t["QQQL"] == 2).tolist())
        r = {"even": len(p.ids), "orders": {
            a: {int(o): n for o, n in sorted(Counter(b[b < 99].tolist()).items())}
            for a, b in t.items()}}  # fmt: skip
        for h in sorted({int(j) for _, _, j in top} & set(p.hu)):
            for v in (0.1, 0.2, 0.3):
                val, rng = {}, np.random.default_rng(3)
                for _ in range(draws):
                    z = {a: sample(rng, b, v) for a, b in t.items()}
                    s = np.triu(np.ones((3, 3)))[..., None]
                    z["QQD"] = z["QQD"] * s + (
                        z["QQD"] * np.triu(s[..., 0], 1)[..., None]
                    ).swapaxes(0, 1)
                    inv = np.linalg.inv(z["Dd"])
                    w = np.einsum("ija,da,kld->kijl", z["QQD"], inv, z["QLd"])
                    u, sv, _ = np.linalg.svd(z["up"][:, :, p.hu.index(h)])
                    u = u[:, ::-1].conj()  # light to heavy
                    for key, y in (("exchange", w), ("direct", z["QQQL"])):
                        y = np.abs(np.einsum("kijl,ka,ib,jc->abcl", y, u, u, u)).max(3)
                        for lab, fam in (
                            ("112", [(0, 0, 1), (0, 1, 0), (1, 0, 0)]),
                            ("no top", list(itertools.product((0, 1), repeat=3))),
                            ("any", list(itertools.product(range(3), repeat=3))),
                        ):
                            val.setdefault(f"{key} {lab}", []).append(max(y[f] for f in fam))
                    c = np.einsum("aue,da,wsd->wuse", z["Due"], inv, z["udd"])
                    val.setdefault("uude exchange", []).append(np.abs(c).max())
                    val.setdefault("uude direct", []).append(np.abs(z["uude"]).max())
                    val.setdefault("up masses", []).append(sv)
                med = {a: np.median(b, 0) for a, b in val.items()}
                r[f"H_u {h}, v {v}"] = {a: np.round(b, 6).tolist() for a, b in med.items()}
                print("   H_u", h, "v", v, {a: f"{b:.1e}" for a, b in med.items() if b.ndim == 0},
                      "up", med["up masses"].round(4).tolist(), flush=True)  # fmt: skip
        out.append(r)
    return out


def hidden(name, k=8):
    """Hidden SU(2)s: fields in doublets, and rank of every mass matrix by order inside each parity
    with all forces broken and with one hidden SU(2) kept (all its doublets without vev)."""
    t0, k, m, out = time.time(), int(k), load(name), []
    f, g = m.f.f, m.sets()
    up = [t for t in zo.lowering(m.f) if all(f[i].lab == f[j].lab for i, j in t.items())]
    dou = [set(t) | set(t.values()) for t in up]
    kinds = {a: g[a] for a in ("Q", "u", "d", "D", "Hu+", "L-", "e", "E")}
    kinds["neutral"] = m.s
    print(name, "components in doublets of each hidden SU(2)")
    for h, s in enumerate(dou):
        print("  ", h, {a: f"{sum(i in s for i in b)} of {len(b)}" for a, b in kinds.items()})
    for _, rec in parities(m):
        ids = [int(m.s[i]) for i in rec["even"]]
        r = {"even": len(ids)}
        for lab, on in [("all", ids)] + [
            (f"SU(2)_{h} kept", [i for i in ids if i not in s]) for h, s in enumerate(dou)
        ]:
            x = rk.masses(m, on, k if lab == "all" else min(k, 6))
            r[lab] = {
                t: v["order"] or f"{max(v['rank by order'].values())} of {v['needed']}"
                for t, v in x.items()
            }
            print("  ", len(ids), lab, len(on), r[lab], round(time.time() - t0), "s", flush=True)
        out.append(r)
    return out


def tables(p, h, km):
    """Supports of the terms with <= km vevs: masses, up matrix with the H_u number h, and the down
    and lepton matrices with any even H_d (necessary only)."""
    g, mo = p.g, p.mo
    tab = vc.doublet_table(mo, vc.mass_tables(mo, km))
    lep = [g["L-"][a] for a in p.lep]
    yuk = {
        "up": (g["Q"], g["u"], [g["Hu-"][h]]),
        "down": (g["Q"], [g["d"][a] for a in p.dodd], [g["L-"][a] for a in p.hd]),
        "lepton": (lep, g["e"], [g["L+"][a] for a in p.hd]),
    }
    for t, (a, b, c) in yuk.items():
        ent = {}
        for (i, u), (j, v) in itertools.product(enumerate(a), enumerate(b)):
            sup = []
            for w, k in itertools.product(c, range(km + 1)):
                for r in mo.find((u, v, w), k).tolist():
                    x = frozenset(r)
                    if not any(y <= x for y in sup) and vc.present(mo, (u, v, w), r):
                        sup.append(x)
            if sup:
                ent[i, j] = vc.least(sup)
        tab[t] = (len(a), len(b)), ent
    return tab


def higgs(name, which=0, h=0, km=3, limit=300, lack="", big=100.0):
    """Integer program: A even, D = 0, y . q >= 0 on A and y . (H_u + L) >= 1 for every even L, so
    that no power of A gives a mu term to the H_u number h; the matching of every mass matrix and
    of the three Yukawa matrices complete, minus `lack` (type=n;...)."""
    t0, m, h, km = time.time(), load(name), int(h), int(km)
    p = Parity(m, *parities(m)[int(which)], half=(km + 1) // 2)
    tab = tables(p, h, km)
    need = {t: min(s) for t, (s, _) in tab.items()}
    need["Hu L"] -= 1
    for x in filter(None, lack.split(";")):
        need[x.split("=")[0]] -= int(x.split("=")[1])
    q = vc.Program(p.mo, [], tab, need)
    lab = p.mo.lab.free.astype(float)
    lab /= np.abs(lab).max(0)
    v, w = q.size, q.size + 14  # y = v - w
    q.size += 28
    for i, f in enumerate(p.ids):
        row = {v + k: a for k, a in enumerate(lab[f])} | {w + k: -a for k, a in enumerate(lab[f])}
        q.add(row | {i: -float(big)}, -float(big), np.inf)
    for j in p.hd:
        c = lab[p.g["Hu+"][h]] + lab[p.g["L-"][j]]
        row = {v + k: a for k, a in enumerate(c)} | {w + k: -a for k, a in enumerate(c)}
        q.add(row, 0.01, np.inf)
    print(name, "parity", which, "H_u", h, "vevs <=", km, "need", need, "supports", len(q.sup))
    print("   variables", q.size, "rows", len(q.rows), round(time.time() - t0), "s", flush=True)
    a = ss.lil_matrix((len(q.rows), q.size))
    for r, (row, _, _) in enumerate(q.rows):
        for k, x in row.items():
            a[r, k] = x
    ub, integ, c = np.ones(q.size), np.zeros(q.size), np.zeros(q.size)
    ub[q.n : 2 * q.n], ub[v:] = np.inf, 10
    integ[: q.n] = integ[q.oz : v] = 1
    c[: q.n] = -1
    lo, hi = (np.array([r[k] for r in q.rows], float) for k in (1, 2))
    r = milp(
        c,
        constraints=LinearConstraint(a.tocsr(), lo, hi),
        integrality=integ,
        bounds=Bounds(np.zeros(q.size), ub),
        options={"time_limit": float(limit), "mip_rel_gap": 0.3},
    )
    on = None if r.x is None else [i for i in range(q.n) if r.x[i] > 0.5]
    return p, q, tab, (r.message, on, r.mip_dual_bound), t0


def show_higgs(*a):
    p, q, _, (msg, on, bound), t0 = higgs(*a)
    print("  ", msg, "|A|", on and len(on), "bound", bound, round(time.time() - t0), "s")
    if on:
        ids = [p.ids[i] for i in on]
        print("   A", ids, "rank", np.linalg.matrix_rank(p.mo.lab.free[ids]), q.ranks(on))


def cone(name, which=0, h=0, want="D d", limit=200, eps=0.02, block=None, big=150.0, bound=10.0):
    """As `higgs`, but at all orders: a mass term with any number of vevs of A needs
    y . (D + d) <= 0, so a complete matching with that property is necessary. Infeasible: no such
    A for any number of vevs. `want`: types with complete matching (Hu L: all but one).
    `block` = (H_u numbers, H_d numbers): the light H_u is a mixture of those, kept light by a zero
    block; default: h alone against every even L."""
    t0, m, h = time.time(), load(name), int(h)
    x, rec = parities(m)[int(which)]
    p = Parity(m, x, rec, half=1)
    g, n = p.g, len(p.ids)
    lab = p.mo.lab.free.astype(float)
    lab /= np.abs(lab).max(0)
    kinds = {a: (g[c], g[d]) for a, (c, d) in vc.TYPES.items()} | rk.types(m)
    w0 = int((x[g["Hu+"][p.hu[0]]] + x[g["L-"][p.hd[0]]]) % p.n)  # phase of W
    q = vc.Program(p.mo, [], {}, {}, eps=float(eps))
    v = q.size
    q.size += 14

    def dot(c, sign=1.0):
        return {v + k: sign * a for k, a in enumerate(c) if a}

    for i, f in enumerate(p.ids):
        q.add(dot(lab[f]) | {i: -big}, -big, np.inf)
    for i, j in itertools.product(*(block or ([h], p.hd))):
        q.add(dot(lab[g["Hu+"][i]] + lab[g["L-"][j]]), 0.01, np.inf)
    first = q.size
    trip = {
        "up": (g["Q"], g["u"], [g["Hu-"][a] for a in (block[0] if block else [h])]),
        "down": (g["Q"], [g["d"][a] for a in p.dodd], [g["L-"][a] for a in p.hd]),
        "lepton": ([g["L-"][a] for a in p.lep], g["e"], [g["L+"][a] for a in p.hd]),
    }
    for t in want.split(";"):
        a, b, c = trip[t] if t in trip else (*kinds[t], [None])
        same = {}
        if t == "D0":  # both weight components of a doublet are one copy
            for y in zo.lowering(m.f):
                same |= {j: i for i, j in y.items() if i in a and j in b}
                same |= {i: j for i, j in y.items() if j in a and i in b}
        by = {}
        for i, j, e in itertools.product(a, b, c):
            f = [i, j] + ([] if e is None else [e])
            if x[f].sum() % p.n != w0 or same.get(j) == i:
                continue
            z = q.size
            q.size += 1
            q.add(dot(lab[f].sum(0)) | {z: big}, -np.inf, big)
            by.setdefault(("r", i), []).append(z)
            by.setdefault(("r", same[j]) if t == "D0" else ("c", j), []).append(z)
        for r in by.values():
            q.add(dict.fromkeys(r, 1), -np.inf, 1)
        k = len(a) // 2 if t == "D0" else min(len(a), len(b)) - (t == "Hu L")
        z = {z for r in by.values() for z in r}
        q.add(dict.fromkeys(z, 1), k, np.inf)
    a = ss.lil_matrix((len(q.rows), q.size))
    for r, (row, _, _) in enumerate(q.rows):
        for k, y in row.items():
            a[r, k] = y
    lo, hi = (np.array([r[k] for r in q.rows], float) for k in (1, 2))
    lb, ub, integ = np.zeros(q.size), np.ones(q.size), np.zeros(q.size)
    ub[n : 2 * n], lb[v:first], ub[v:first] = np.inf, -bound, bound
    integ[:n] = integ[first:] = 1
    c = np.zeros(q.size)
    c[:n] = -1
    r = milp(
        c,
        constraints=LinearConstraint(a.tocsr(), lo, hi),
        integrality=integ,
        bounds=Bounds(lb, ub),
        options={"time_limit": float(limit), "mip_rel_gap": 0.5},
    )
    on = None if r.x is None else [p.ids[i] for i in range(n) if r.x[i] > 0.5]
    print(name, "parity", which, "H_u", block or h, want, "|", r.message[:60], "|", on and len(on),
          on, round(time.time() - t0), "s", flush=True)  # fmt: skip
    return r.status, on


def blocks(name, which=0, want="D d", limit=60):
    """`cone` for every zero block that leaves a light H_u with a part of the H_u of a cubic top."""
    m = load(name)
    p = Parity(m, *parities(m)[int(which)], half=1)
    a = rk.tensor(m, ("Q", "u", "Hu-"))
    top = [h for h in p.hu if a[:, :, h].any()]
    n, out = len(p.hu), []
    print("H_u with cubic top", top, "of", p.hu, "H_d", p.hd)
    for k in range(1, n + 1):
        for u in itertools.combinations(p.hu, k):
            for v in itertools.combinations(p.hd, n + 1 - k):
                for h in sorted(set(u) & set(top))[:1]:
                    r = cone(name, which, h, want, limit, block=(u, v))
                    out.append((u, v, h, *r))
    print("status", Counter(r[3] for r in out), "0 = found, 1 = time, 2 = impossible")
    return out


if __name__ == "__main__":
    {"proton": proton, "hidden": hidden, "higgs": show_higgs, "cone": cone, "blocks": blocks}[
        sys.argv[1]
    ](*sys.argv[2:])
