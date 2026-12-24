"""Vacuum tests of model 2790 (2, 0) of z3xz6-search (task z3xz6-2790); also A6-1-2.

`proton`  inside each matter parity: orders of Q Q D, Q L d, D u e, u d d, D d, and the size of
          Q Q Q L and u u d e from the direct term and from the exchange of colour triplets.
Run: PYTHONPATH=.:../../../src python FILE proton NAME [K]      NAME = 2790 or A6-1-2
"""

import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
import z3xz6_check_orders as zo
import z3xz6_rank as rk
import z3xz6_vacua as vc
import z3xz6_yukawas as yk


def load(name):
    if name != "2790":
        return yk.Model(name)
    rows = json.loads((yk.HERE / "z3xz6_search.json").read_text(encoding="utf8"))["models"]
    return rk.load(next(r for r in rows if r["name"] == "Ac2790t2l0h2y1"))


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


if __name__ == "__main__":
    {"proton": proton, "hidden": hidden}[sys.argv[1]](*sys.argv[2:])
