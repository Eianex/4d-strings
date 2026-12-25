# ruff: noqa: E501
"""Ceiling up to K vevs for every flat exact Z3 of a content: all invariant singlets on at once (a2cubed-alist-walk).

An entry of a mass or Yukawa matrix can be filled if some term with at most K vevs passes every rule of a2cubed_51_check_rules.py. The filled entries are
random numbers, so a rank is the largest one that any set of vevs inside the symmetry can have up to K vevs (hidden non-abelian relations can only lower it).
`pairs`: pairs that no set gives a mass, one H L pair left out for the light Higgs. `top` (only H_u with cubic rank 1): the same if the light H_u, Q and u have a component of one cubic
coupling Q u H_u (its row and columns are then combinations of the others and can be left out). Yukawas: rank of [[Y, M_Q^T], [M_u, 0]] minus the ranks of the
masses, with a generic light Higgs of the right class and with the H_u of that cubic coupling. `massless H_u`: its weight in cubic H_u if mu is absent with everything on.
Pairs with the charges of broken gauge bosons ("vectors" of a2cubed_filters_all.json) are eaten: they need no mass term and are not counted.
Run: python FILE OUT.jsonl K KEY [most characters]
"""

import itertools
import json
import sys
import time
from collections import Counter

import a2cubed_51_check_rules as ru
import a2cubed_filters_all as al
import a2cubed_filters_protect as pr
import numpy as np

PAIR = {"Q": ("Qb", "Q", "Qb Q"), "u": ("ub", "u", "ub u"), "d": ("db", "d", "db d"), "e": ("eb", "e", "eb e"), "L": ("H", "L", "H L"), "W3": ("W3", "W3", "W3 W3"), "octet": ("octet", "octet", "octet octet"),
        "six": ("sixb", "six", "sixb six"), "X": ("Xb", "X", "Xb X")}
TOL = 1e-8


def rank(m):
    if not min(m.shape):
        return 0
    s = np.linalg.svd(m, compute_uv=False)
    return int((s > TOL * max(1, s[0])).sum())


def phases(c, val, p=3):
    """Phase of the three light Q, u, d, e, L and of H_u, H_d."""
    out = {}
    for t, (a, b, _) in PAIR.items():
        if t in "QudeL":
            n = Counter(int(val[c.top[k]]) for k in c.top if c.name[k] == b)
            n.subtract(Counter(int(-val[c.top[k]] % p) for k in c.top if c.name[k] == a))
            out[t] = max(range(p), key=lambda z: n[z])
    out["Hu"] = -(out["Q"] + out["u"]) % p
    out["Hd"] = -out["Hu"] % p
    assert (out["Q"] + out["d"] + out["Hd"]) % p == 0 and (out["L"] + out["e"] + out["Hd"]) % p == 0
    return out


class Ceiling:
    def __init__(self, v, val, even, k, p=3, eaten=None):
        self.eaten = eaten or {}
        self.v, self.val, self.k, self.p, self.c = v, val, k, p, v.c
        self.f = ru.Finder(v.ru, [v.ru.neutral[a] for a, _ in even], (k + 1) // 2)
        self.ph = phases(v.c, val, p)
        self.rng = np.random.default_rng(0)
        self.x = {key: int(val[i]) for key, i in v.c.top.items()}

    def low(self, legs, start, k=None):
        """Least number of vevs of every entry, 99 if none up to k; legs: lists of (key, component)."""
        out = np.full([len(a) for a in legs], 99)
        for z in np.ndindex(*out.shape):
            e = [legs[a][i] for a, i in enumerate(z)]
            if sum(self.x[q] for q, _ in e) % self.p == 0:
                out[z] = next((m for m in range(start, (k or self.k) + 1) if self.f.terms([i for _, i in e], m, first=True)), 99)
        return out

    def fill(self, low):
        return np.where(low < 99, self.rng.normal(size=low.shape) + 1j * self.rng.normal(size=low.shape), 0)

    def cls(self, legs, q):
        return [z for z in legs if self.x[z[0]] == q % self.p]

    def study(self, tops, kn=4):
        r, ph, m, lo = self.v.ru, self.ph, {}, {}
        for t, (a, b, o) in PAIR.items():
            if r.by.get(a) and r.by.get(b):
                lo[t] = self.low(ru.legs(r, o), 1)
                m[t] = self.fill(lo[t])
                if a == b:
                    m[t] = m[t] + m[t].T
        n = {t: min(z.shape) - (t == "L") - self.eaten.get(t, 0) for t, z in m.items()}
        out = {"invariant": len(self.f.ids), "phases": ph, "pairs": {t: n[t] - min(n[t], rank(z)) for t, z in m.items() if rank(z) < n[t]}}
        out["pairs by order"] = {k: {t: n[t] - min(n[t], rank(np.where(lo[t] <= k, z, 0))) for t, z in m.items() if rank(np.where(lo[t] <= k, z, 0)) < n[t]} for k in range(3, self.k)}
        lq, lu, lh = ru.legs(r, "Q u H")
        lh = self.cls(lh, ph["Hu"])
        dq, ld, ll = ru.legs(r, "Q d L")
        hd = self.cls(ll, ph["Hd"])
        l1, l2, le = ru.legs(r, "L L e")
        l1, hd2 = self.cls(l1, ph["L"]), self.cls(l2, ph["Hd"])
        hl = ru.legs(r, "H L")
        cub = sorted({t[2] for t in tops})
        w = [k for k, _ in lh]
        # the light H_u with everything on
        block = m["L"][np.ix_([i for i, (k, _) in enumerate(hl[0]) if self.x[k] == ph["Hu"]], [j for j, (k, _) in enumerate(hl[1]) if self.x[k] == ph["Hd"]])]
        u, s, _ = np.linalg.svd(block)
        free = len(u) - int((s > TOL).sum())
        out["H_u without mass"] = free
        if free:
            z = u[:, -free:]
            out["massless H_u, weight in cubic H_u"] = [round(float((np.abs(z[w.index(h)]) ** 2).sum()), 3) for h in cub]
        yu, yd, ye = self.low([lq, lu, lh], 0), self.low([dq, ld, hd], 0), self.low([l1, le, hd2], 0)
        gu, gd = self.fill(yu), self.fill(yd)
        ge = self.fill(ye)
        if ph["L"] == ph["Hd"]:                                          # baryon triality: L L e is antisymmetric in the same list
            i, j = np.triu_indices(len(l1), 1)
            q = np.minimum(ye, ye.transpose(2, 1, 0))
            ge = self.fill(q)
            ge = np.where(np.arange(len(l1))[:, None, None] < np.arange(len(hd2))[None, None, :], ge, 0)
            ge = ge - ge.transpose(2, 1, 0)
        h1, h2 = self.rng.normal(size=len(lh)), self.rng.normal(size=len(hd))
        g = lambda t, b: m[t] if t in m else np.zeros((0, len(b)))       # noqa: E731

        def eff(y, a, b):
            """Rank of the Yukawa of the light fields; a: masses of the row fields, b: of the column fields."""
            return rank(np.block([[y, a.T], [b, np.zeros((len(b), len(a)))]])) - rank(a) - rank(b)
        hm = m["L"][np.ix_([i for i, (k, _) in enumerate(hl[0]) if self.x[k] == -ph["L"] % 3], [j for j, (k, _) in enumerate(hl[1]) if self.x[k] == ph["L"]])]
        if ph["L"] == ph["Hd"] and len(hm):                              # one H_u stays light
            hm = hm[[i for i, (k, _) in enumerate(z for z in hl[0] if self.x[z[0]] == ph["Hu"]) if k != (cub[0] if cub else w[0])]]
        out["rank up, down, lepton; generic Higgs"] = [eff(gu @ h1, g("Q", lq), g("u", lu)), eff(gd @ h2, g("Q", dq), g("d", ld)), eff(ge @ h2, hm, g("e", le))]
        out["the same up to order"] = {k: [eff(np.where(yu <= k, gu, 0) @ h1, g("Q", lq), g("u", lu)), eff(np.where(yd <= k, gd, 0) @ h2, g("Q", dq), g("d", ld)), eff(np.where(np.abs(ge) > 0, np.where((ye if ph["L"] != ph["Hd"] else np.minimum(ye, ye.transpose(2, 1, 0))) <= k, ge, 0), 0) @ h2, hm, g("e", le))] for k in (2, 4)}
        net = Counter(self.x[k] for k in r.by["1"])
        nu = self.cls([(k, r.neutral[k]) for k in r.by["1"]], -(ph["L"] + ph["Hu"]))
        q = -(ph["L"] + ph["Hu"]) % 3
        out["net N"] = net[q] - net[-q % 3]
        out["tops"] = {}
        for t in tops:
            iq, iu, ih = [k for k, _ in lq].index(t[0]), [k for k, _ in lu].index(t[1]), [k for k, _ in hl[0]].index(t[2])
            z = {o: np.delete(x, iq, 1) if o == "Q" else np.delete(x, iu, 1) if o == "u" else np.delete(x, ih, 0) if o == "L" else x for o, x in m.items()}
            mu = lo["L"][ih][[self.x[k] == ph["Hd"] for k, _ in hl[1]]]
            a = w.index(t[2])
            out["tops"][str(t)] = {"pairs": {o: n[o] - min(n[o], rank(x)) for o, x in z.items() if rank(x) < n[o]}, "mu order": int(mu.min()), "rank up with it": eff(gu[:, :, a], g("Q", lq), g("u", lu)),
                                   "rank up to 4": eff(np.where(yu <= 4, gu, 0)[:, :, a], g("Q", lq), g("u", lu))}
        lep = self.cls(hl[1], ph["L"])
        y = np.full((len(lep), len(cub)), 99)
        for i, j in itertools.product(range(len(lep)), range(len(cub))):
            hh = next(z for z in hl[0] if z[0] == cub[j])
            y[i, j] = min((next((b for b in range(kn + 1) if self.f.terms([lep[i][1], hh[1], s], b, first=True)), 99) for _, s in nu), default=99)
        out["least order of L H_u N, by cubic H_u"] = y.min(0).tolist() if y.size else []
        return out


def fallen(r):
    """The three reasons of the report: a, b, c."""
    out = ["a"] if r["pairs"] else []
    if not any(not t["pairs"] for t in r["tops"].values()):
        out.append("b")
    if min(r["rank up, down, lepton; generic Higgs"]) < 3:
        out.append("c")
    return out


def main(out, k, key, most=999):
    t0, v, k = time.time(), pr.Vac(key), int(k)
    c, seen, n = v.c, {}, 0
    # an H_u with cubic rank 2 would make two up families heavy: not a top of the report
    cubic = [t for t in v.cubic if all(q[2] != t[2] or q[0] == t[0] or q[1] == t[1] or q == t for q in v.cubic)]
    ch = [z for z in al.characters(c, 3) if al.TYPE.get((3, z[1], z[2]))]
    eaten = json.loads((ru.DATA / "a2cubed_filters_all.json").read_text())[key]["forces"]["vectors"]
    print(key, "eaten", eaten, "characters", len(ch), "cubic with rank 1", cubic, "of", len(v.cubic), f"{time.time() - t0:.0f} s", flush=True)
    for chi, h, el in ch:
        val, even = al.even(c, chi, 3)
        ph = phases(c, val)
        x = {q: int(val[i]) for q, i in c.top.items()}
        tops = [t for t in cubic if (x[t[0]], x[t[1]], x[t[2]]) == (ph["Q"], ph["u"], ph["Hu"])]
        if not tops:
            continue
        one = al.flat_one(c, even)
        if not one and (one is None or not al.flat_all(c, even)):
            continue
        n += 1
        same = tuple(sorted(a for a, _ in even)), tuple(x[q] for q in sorted(x) if c.name[q] != "1")
        t1 = time.time()
        if same not in seen:
            seen[same] = Ceiling(v, val, even, k, eaten=eaten).study(tops)
        r = {"key": key, "symmetry": al.TYPE[3, h, el], "chi": chi.tolist(), "flat": "one component" if one else "all generators", **seen[same]}
        r["fallen"] = fallen(r)
        with open(out, "a", encoding="utf8") as f:
            f.write(json.dumps(r, separators=(",", ":"), default=int) + "\n")
        print(n, r["symmetry"], "net N", r["net N"], "inv", r["invariant"], "| fallen", r["fallen"], "pairs", r["pairs"], "ranks", r["rank up, down, lepton; generic Higgs"], r["the same up to order"], "H_u free", r["H_u without mass"], r.get("massless H_u, weight in cubic H_u"),
              "tops", {t[-9:-1]: (z["pairs"], z["mu order"], z["rank up with it"]) for t, z in r["tops"].items()}, "LHN", r["least order of L H_u N, by cubic H_u"], f"{time.time() - t1:.0f} s", flush=True)
        if n >= int(most):
            break


if __name__ == "__main__":
    main(*sys.argv[1:])
