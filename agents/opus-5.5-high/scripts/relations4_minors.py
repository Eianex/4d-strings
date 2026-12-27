# ruff: noqa: E501, E741
r"""Least number of vevs in each Yukawa eigenvalue, by integers (task relations-4, part 2b).

For a set ON of neutral fields every entry of a mass or Yukawa matrix has a least degree: the fewest vevs that fill W with the two or three fields (integer programme over charges, sectors, right momenta and the lower
bounds of the plane rotations; hidden tensors and the half-turn rule can only raise it).  With generic coefficients the light Yukawa matrix has determinant minors whose least degree is that of a matching:
    big matrix  rows Q and u~, columns u and Q~  (down: d, d~; leptons: L and e~ against e and H);   w(s) = least total degree of a matching of s rows,   H = largest matching of the mass part alone,
    degree of the k-th eigenvalue, largest first = w(H + k) - w(H + k - 1).
The light Higgs enters a matching through its component along every doublet, with the degree of the maximal minors of the doublet mass matrix.
Three choices of ON are compared: every neutral field; the class-0 fields of the character with t of order 3; a stored set.
Run: python FILE CACHE.jsonl HIDDEN.jsonl LABELDIR OUT.jsonl KEY,.. or all MOST [SET.json]      MOST: characters per pattern (those with most free directions)
"""

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np
from generic_count_lib import Model, inside
from relations3_order9 import HU, Content, L
from relations4_light import judge, left
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp

BIG, PEN = 1e6, 1e4
SECT = {"up": ("Q", "ub", "u", "Qb", "H"), "down": ("Q", "db", "d", "Qb", "L"), "lepton": ("L", "eb", "e", "H", "L")}


class Degrees:
    def __init__(self, m, on, logs=None, most=60):
        self.m, self.on, self.b, self.memo, self.most = m, list(on), m.lattice(on), {}, most
        self.cost = np.ones(len(self.on)) if logs is None else -np.asarray(logs, float)
        mod = np.array(m.mod)
        self.k, self.n, self.solved, self.late = np.flatnonzero(mod > 0), len(self.on), 0, 0
        a = np.zeros((len(mod) + 3, self.n + len(self.k)))
        a[: len(mod), : self.n] = np.array(m.x[self.on]).T
        a[self.k, self.n + np.arange(len(self.k))] = mod[self.k]
        a[len(mod) :, : self.n] = m.c.r[self.on].T
        self.a = a

    def __call__(self, *f):
        """Least cost of a product of vevs that goes with the fields F in W; BIG if none."""
        x, r = self.m.x[list(f)].sum(0), self.m.c.r[list(f)].sum(0)
        key = tuple(x.tolist()), tuple(r.tolist())
        if key not in self.memo:
            v = BIG
            if inside(self.b, self.m.t - x):
                self.solved += 1
                h = (self.m.t - x).astype(float)
                s = milp(np.r_[self.cost, np.zeros(len(self.k))], constraints=LinearConstraint(self.a, np.r_[h, np.full(3, -np.inf)], np.r_[h, -6 - r]), integrality=np.ones(self.n + len(self.k)),
                         bounds=Bounds(np.r_[np.zeros(self.n), np.full(len(self.k), -1e4)], np.r_[np.full(self.n, self.most), np.full(len(self.k), 1e4)]), options={"time_limit": 5})
                self.late += s.status == 1
                v = BIG if s.x is None else float(self.cost @ np.rint(s.x[: self.n]))
            self.memo[key] = v
        return self.memo[key]


def matching(c, s):
    """Least total cost of a matching of S rows (BIG entries forbidden), None if there is none."""
    n, m = c.shape
    if s > min(n, m):
        return None
    p = np.zeros((n + m - s, n + m - s))
    p[:n, :m] = c
    p[n:, m:] = BIG
    i, j = linear_sum_assignment(p)
    v = p[i, j].sum()
    return None if v >= BIG else float(v)


def rank(c):
    s = 0
    while matching(c, s + 1) is not None:
        s += 1
    return s


def higgs(m, g, mine, x):
    """Components of the light doublets among the fields MINE (one class): {field: cost}, over every choice of the fields left out of the matching with the partners of type X."""
    c = np.array([[g(i, j) for i in mine] for j in (n for n, t in enumerate(m.type) if t == x)]).reshape(-1, len(mine))
    r = min(rank(c), len(mine) - 1)                                          # relations4_light.py left one light doublet here: a full matching holds a pair eaten by broken vectors, massless in W by gauge symmetry
    k = len(mine) - r
    w = {}
    for s in itertools.combinations(range(len(mine)), k):
        v = matching(np.delete(c, s, 1), r) if r else 0.0
        if v is not None:
            for n in s:
                w[mine[n]] = min(w.get(mine[n], BIG), v)
    lo = min(w.values())
    return {j: v - lo for j, v in w.items()}


def eigen(m, g, hu, hd):
    """{sector: (degree of the three eigenvalues, largest first, least degree of one entry)}"""
    out, st = {}, {}
    for j, t in enumerate(m.type):
        st.setdefault(t, []).append(j)
    for name, (a, b, c, d, _) in SECT.items():
        h = hu if name == "up" else hd
        A, B, C, D = (st.get(k, []) for k in (a, b, c, d))
        y = np.array([[min((g(i, j, k) + v for k, v in h.items() if k not in (i, j)), default=BIG) for j in C] for i in A]).reshape(len(A), len(C))
        mQ = np.array([[g(i, j) for j in D] for i in A]).reshape(len(A), len(D))
        mu = np.array([[g(i, j) for j in C] for i in B]).reshape(len(B), len(C))
        z = np.full((len(B), len(D)), BIG)
        heavy = np.block([[np.full_like(y, BIG), mQ], [mu, z]])
        full = np.block([[y, mQ], [mu, z]])
        r = rank(heavy)
        w = [matching(full + PEN * np.block([[np.ones_like(y), 0 * mQ], [0 * mu, 0 * z]]), r + k) for k in range(4)]     # exactly k Yukawa entries: each one costs a factor of the Higgs vev
        w = [None if v is None or v >= BIG else v - k * PEN for k, v in enumerate(w)]
        out[name] = {"eigenvalues": [None if w[k + 1] is None or w[k] is None else round(w[k + 1] - w[k], 2) for k in range(3)], "least entry": round(float(y.min(initial=BIG)), 2), "total of the masses": w[0], "rank of the masses": r}
    out["masses by kind"] = {}
    for k, a, b in (("Q", "Q", "Qb"), ("u", "u", "ub"), ("d", "d", "db"), ("e", "e", "eb"), ("L", "L", "H"), ("W", "T0,0,2,0", "T0,0,2,0"), ("8", "T1,1,0,0", "T1,1,0,0")):
        if a in st and b in st:
            c = np.array([[g(i, j) for j in st[b]] for i in st[a]])
            r = rank(c)
            out["masses by kind"][k] = [r, matching(c, r)]                   # pairs with a mass from W, total degree
    return out


def study(m, on, up, down, logs=None):
    """UP, DOWN: the doublets of the class of H_u and H_d."""
    g = Degrees(m, on, logs)
    hu, hd = higgs(m, g, up, "L"), higgs(m, g, down, "H")
    return {"Hu, Hd": [{m.c.name[j]: v for j, v in z.items()} for z in (hu, hd)]} | eigen(m, g, hu, hd) | {"vevs": len(on), "programmes": g.solved, "undecided": g.late}


def main(cache, hidden, labels, out, keys, most, given=""):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    tab = {r["key"]: r for r in json.load(open(Path(__file__).resolve().parents[1] / "data" / "relations3_table.json"))["rows"] if r["stops at"] == "passes"}
    for r in map(json.loads, open(hidden)):
        if r["key"] not in tab or keys != "all" and r["key"] not in keys.split(","):
            continue
        t0 = time.time()
        if not Path(f"{labels}/L_{r['key']}.pkl").exists():
            print(r["key"], "no label file (no character of it is kept)")
            continue
        m = Model(f"{labels}/L_{r['key']}.pkl")
        name = [f"{i}.{h}" for i, h in cs[r["key"]]["comp"]]
        c, first = Content(cs[r["key"]]), None
        at = [m.c.name.index(n) for n in name]
        for p in tab[r["key"]]["patterns"]:
            kept = [z for z in r["kept"] if json.dumps(z["from K"], sort_keys=True) == p and z["D"] == "every charge broken" and z["free"] >= len(z["class t"]) and judge(left(c, np.array(z["x"])), z["classes"])[0] == "kept"]
            seen = []
            for z in sorted(kept, key=lambda z: len(z["class t"]) - z["free"]):
                s = sorted(z["zero"])
                if s in seen or len(seen) >= int(most):
                    continue
                seen.append(s)
                v = c.co[:, c.free] @ np.array(z["x"]) + 3 * c.s * c.co[:, c.tors[0]]
                ud = [[at[i] for i, t in enumerate(c.type) if t == h and (v[i] - q) % 9 == 0] for h, q in ((HU, z["classes"][5]), (L, z["classes"][6]))]
                first = first or ud
                e = study(m, [at[i] for i in s], *ud)
                o = {"key": r["key"], "light": json.loads(p), "free - F": z["free"] - len(z["class t"]), "choice": "class 0"} | e | {"seconds": round(time.time() - t0, 1)}
                print(o, flush=True)
                open(out, "a").write(json.dumps(o) + "\n")
        if given:
            z = json.load(open(given))
            on = [m.c.name.index(v) for v in z["on"]]
            v = z["draws"][0]["then"][-1]["vevs"] if "draws" in z else z["vevs"]
            for lab, lg in (("stored set, degrees", None), ("stored set, log(1/size) with the vevs of the zero, coefficients 2.5^(k-3)", np.array(v)[:, 0] + np.log(2.5))):
                o = {"key": r["key"], "choice": lab} | study(m, on, *first, lg)
                print(o, flush=True)
                open(out, "a").write(json.dumps(o) + "\n")
        if keys != "all" and given:
            o = {"key": r["key"], "choice": "every neutral field"} | study(m, m.one, *first)
            print(o, flush=True)
            open(out, "a").write(json.dumps(o) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
