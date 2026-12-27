# ruff: noqa: E501
r"""Task tuned-higgs, honesty check: do invented contents pass points 5 to 9 as often as the real sets?

An invented content has 11 to 18 extra pairs of random types (d, Q, u, e, L), 2 to 5 doublets H_u and as many H_d (their number minus one is part of the L pairs), and one random
order for every entry of every matrix, drawn with replacement from the entries of the real sets given (absent entries included). One entry of Q u H_u is the cubic top. The common
size of the vevs is drawn once for each draw, uniform in the logarithm between 0.05 and 0.35. Then the same tuning, judge and force fit as tuned_higgs_draws.py.
Run: python FILE OUT.json CONTENTS DRAWS SEED TERMS.npz [TERMS.npz ...]
"""

import json
import sys

import numpy as np
import tuned_higgs_draws as td
from a2cubed_37_model import memory

KM = 10


def pool(paths):
    """{operator: least orders of all entries of the charge blocks that enter, 99 = absent}."""
    out = {}
    for p in paths:
        s = td.Set(p)
        for o in ("db d", "Qb Q", "ub u", "eb e", "H L", "Q u H", "Q d L", "L L e", "L H N"):
            if o not in s.t:
                continue
            _, e, k, shape = s.t[o]
            le = np.full(shape, 99)
            np.minimum.at(le, tuple(e.T), k)
            legs = [s.chi[s.z[f"{o} {a}"]] for a in range(len(shape))]
            tot = sum(np.ix_(*legs)) % 3
            use = tot == 0
            if o == "L H N":
                use = use & (legs[0][:, None, None] == 2) & (legs[1][None, :, None] == 2)
            if o == "L L e":
                use = use & (np.arange(shape[0])[:, None, None] < np.arange(shape[1])[None, :, None])
            out.setdefault(o, []).extend(le[use].tolist())
    return {o: np.array(v) for o, v in out.items()}


class Invented(td.Set):
    def __init__(self, rng, pl):
        n = rng.choice(["d", "Q", "u", "e", "L"], rng.integers(11, 19))
        n = {t: int((n == t).sum()) for t in ("d", "Q", "u", "e", "L")}
        h = int(min(rng.integers(2, 6), n["L"] + 1))
        rest = n["L"] - (h - 1)
        self.content, self.kind, self.n = n | {"H_u": h}, "B+L-2Y", 1
        chl = np.r_[np.full(h, 1), np.full(3, 2), np.zeros(rest, int)]
        chh = np.r_[np.full(h, 2), np.zeros(rest, int)]
        self.hu, self.hd = np.arange(h), np.arange(h)
        self.chi = np.array([0, 1, 2])
        self.z = {"H L 0": chh, "H L 1": chl, "N N 0": np.full(3, 2), "gaugino": np.zeros((0, 3), int)}
        q, u, d, e = (3 + n[t] for t in ("Q", "u", "d", "e"))
        self.t = {}
        self.add(rng, pl, "Qb Q", (n["Q"], q))
        self.add(rng, pl, "ub u", (n["u"], u))
        self.add(rng, pl, "db d", (n["d"], d))
        self.add(rng, pl, "eb e", (n["e"], e))
        self.add(rng, pl, "H L", (len(chh), len(chl)), lambda i: (chh[i[0]] + chl[i[1]]) % 3 == 0)
        self.add(rng, pl, "Q u H", (q, u, len(chh)), lambda i: chh[i[2]] == 2, top=True)
        self.add(rng, pl, "Q d L", (q, d, len(chl)), lambda i: chl[i[2]] == 1)
        self.add(rng, pl, "L L e", (len(chl), len(chl), e), lambda i: chl[i[0]] == 1 and chl[i[1]] == 2 or chl[i[0]] == 0 and chl[i[1]] == 0 and i[0] < i[1])
        self.add(rng, pl, "L H N", (len(chl), len(chh), 3), lambda i: chl[i[0]] == 2 and chh[i[1]] == 2)
        self.t["N N"] = np.zeros((0, KM), int), np.zeros((0, 2), int), np.zeros(0, int), (3, 3)
        self.ops = list(self.t)

    def add(self, rng, pl, o, shape, ok=lambda i: True, top=False):
        e = np.array([i for i in np.ndindex(*shape) if ok(i)], int).reshape(-1, len(shape))
        k = rng.choice(pl[o], len(e)) if len(e) else np.zeros(0, int)
        if top:
            k = np.where(k == 0, 1, k)
            k[rng.integers(len(e))] = 0
        e, k = e[k <= KM], k[k <= KM]
        t = np.where(np.arange(KM)[None] < k[:, None], 0, 1)
        self.t[o] = t, e, k, shape


def main(out, contents, draws, seed, *paths):
    rng = np.random.default_rng(int(seed))
    pl = pool(paths)
    print({o: (len(v), round(float((v > KM).mean()), 2)) for o, v in pl.items()}, "entries of the pool, share absent")
    res = []
    for i in range(int(contents)):
        s = Invented(rng, pl)
        js, tries = [], 0
        while len(js) < int(draws) and tries < 8 * int(draws):
            tries += 1
            eps = np.exp(rng.uniform(np.log(0.05), np.log(0.35)))
            r = td.draw(s, np.array([48 * np.pi**2 * eps**2]), rng, td.B8)
            if r["tunable"]:
                js.append(td.judge(r) | {"miss0": min(f[0] for f in r["forces"]), "miss1": min(f[1] for f in r["forces"])})
        z = {"content": s.content, "draws": tries, "tunable": len(js)}
        if js:
            keys = [k for k in js[0] if k[0] != "m"]
            z |= {"pass": {k: round(float(np.mean([j[k] for j in js])), 3) for k in keys}}
            z["5 to 7"] = float(np.mean([all(j[k] for k in keys if k[0] in "567") for j in js]))
            z["5 to 8"] = float(np.mean([all(j[k] for k in keys if k[0] in "5678") for j in js]))
            z["5 to 9"] = float(np.mean([all(j[k] for k in keys) for j in js]))
            z["median miss with 0 and 1 chosen"] = [round(float(np.median([j[f"miss{n}"] for j in js])), 2) for n in (0, 1)]
        res.append(z)
        td.forces.__defaults__[0].clear()
        memory()
        if i % 25 == 24:
            print(i + 1, "contents;", "some draw passes 5 to 8:", sum(z.get("5 to 8", 0) > 0 for z in res), "5 to 7:", sum(z.get("5 to 7", 0) > 0 for z in res), "forces alone:", sum(z.get("pass", {}).get("8 forces, 4 chosen", 0) > 0 for z in res), f"[{memory()} MB]", flush=True)
            json.dump(res, open(out, "w", encoding="utf8", newline="\n"))
    json.dump(res, open(out, "w", encoding="utf8", newline="\n"))


if __name__ == "__main__":
    main(*sys.argv[1:])
