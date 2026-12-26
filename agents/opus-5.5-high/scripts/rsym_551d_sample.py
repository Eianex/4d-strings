# ruff: noqa: E501
"""551D40AD725A, character 39 (task 551d-rsym): maximal supports with F identically zero to degree 10, sampled, with what they give without solving anything.

A support is `table-strong` if every W monomial of the table (3854 monomials, degree <= 10, all rules, the level-sum zeros NOT used) has total degree >= 2 in
off fields. The property passes to subsets, so maximal ones are built by greedy closure over a random order of the 62 fields (seed = order). For each maximal one:
  eff = the fields that can be non-zero at a D-flat point inside it (one linear program); the support is replaced by eff (a subset: still table-strong);
  unbroken U(1) directions that charge a state with Standard Model charge (must be 0); the pair blocks (generic rank with terms of at most 8 vevs);
  with random vevs on eff and random coefficients (controls, 2 seeds that must agree): the light states, the weight of the cubic Hu in the light Hu,
  mu (zero or not), and the generic ranks of the three Yukawa matrices on the light states with terms of at most 7 vevs.
Nothing here is a draw of a result: ranks and zeros only. The list is a sample, not complete.
sample X.pkl OUT.json [NUMBER] [FIRST SEED] [AROUND] [DROP]   AROUND = "file;file" of rsym_551d_milp.py (or of this command: its best rows): the closure starts from the fields of one of their
                                                              supports, each dropped to the end of the order with probability DROP (default 0.25)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE sample ...
"""

import json
import sys
import time

import numpy as np
import rsym_551d as rs
import structure_551d as st


class Generic:
    """Tensors of the table with random coefficients at a random point of a support (double precision), and the ranks on the light states."""

    def __init__(self, lb):
        d = self.d = lb.d
        self.n = d["n"]
        self.pos = np.asarray(d["pos"])
        self.nv = (self.pos < self.n).sum(1)
        ph, r, co = d["phase"], {t: np.array(q) for t, q in d["rows"].items()}, {t: np.array(q) for t, q in d["cols"].items()}
        self.oh, self.ol = np.flatnonzero(r["L"] == ph["Hu"]), np.flatnonzero(co["L"] == ph["Hd"])
        self.la, self.lb_ = np.flatnonzero(r["L"] != ph["Hu"]), np.flatnonzero(co["L"] == ph["L"])
        self.ob, self.od = np.flatnonzero(r["d"] == ph["d"]), np.flatnonzero(co["d"] == ph["d"])
        self.cut = {"MQ": 8, "Md": 8, "Me": 8, "ML": 8, "yu": 7, "yd": 7, "ye": 7}
        self.idx = {t: np.flatnonzero((np.asarray(d["ten"]) == d["names"].index(t)) & (self.nv <= k)) for t, k in self.cut.items()}

    def tensors(self, on, seed):
        d, rng = self.d, np.random.default_rng(seed)
        v = np.r_[np.where(on, rng.uniform(0.5, 1.5, self.n) * np.exp(2j * np.pi * rng.random(self.n)), 0), 1.0]
        out = {}
        for t, k in self.idx.items():
            w = np.prod(v[self.pos[k]], 1) * rng.uniform(0.5, 1.5, len(k)) * np.exp(2j * np.pi * rng.random(len(k)))
            a = np.zeros(int(np.prod(d["shape"][t])), complex)
            np.add.at(a, np.asarray(d["ent"])[k], w)
            out[t] = a.reshape(d["shape"][t])
        return out

    @staticmethod
    def rank(a):
        s = np.linalg.svd(a, compute_uv=False) if a.size else np.zeros(0)
        return int((s > 1e-9 * max(s.max(), 1e-300)).sum()) if len(s) and s.max() > 0 else 0

    @staticmethod
    def null(a, k):
        return np.linalg.svd(a)[2].conj().T[:, a.shape[1] - k:]

    def numbers(self, on, seed):
        t = self.tensors(on, seed)
        lq = self.null(t["MQ"], 3)
        ld = self.null(t["Md"][np.ix_(self.ob, self.od)], 3)
        le = self.null(t["Me"], 3)
        a = t["ML"][np.ix_(self.oh, self.ol)]
        u, s, w = np.linalg.svd(a)
        hu, hd = u[:, -1].conj(), w[-1].conj()
        ll = self.null(t["ML"][np.ix_(self.la, self.lb_)], 3)
        yu = np.einsum("abc,ai,c->ib", t["yu"], lq, hu)
        yd = np.einsum("abc,ai,bj,c->ij", t["yd"], lq, ld, hd)
        ye = np.einsum("abc,ai,bj,c->ij", t["ye"], ll, le, hd)
        big = max(s.max(), 1e-300)
        return {"Higgs rank": int((s > 1e-9 * big).sum()), "weight of the cubic Hu in the light Hu": float(abs(hu[self.d["cubic"][0]]) ** 2), "weights of the four Hd in the light Hd": (np.abs(hd) ** 2).round(6).tolist(),
                "rank yu": self.rank(yu), "rank yd": self.rank(yd), "rank ye": self.rank(ye),
                "largest Yukawa (yu, yd, ye) over the cubic 0.891": [float(np.abs(z).max() / 0.891) if z.size else 0.0 for z in (yu, yd, ye)]}


def sample(path, out, number=2000, first=0, around="", drop=0.25):
    lb = rs.Labels(path)
    starts, drop = [], float(drop)
    for f in [f for f in around.split(";") if f]:                        # files of rsym_551d_milp.py: every support in them is a start
        r = json.load(open(f))
        starts += [lb.mask(z["on"]) for z in r.get("found", r.get("best by (pairs short, cubic Hu in the light Hu, sum of the Yukawa ranks)", []))]
    dt = rs.Dterms(lb)
    ph = rs.Physical(lb, dt)
    ms, gen = st.Masses(lb.d), Generic(lb)
    want = {nm: min(len(rr), len(cc)) - (nm == "Higgs") for nm, (t, rr, cc) in ms.bl.items()}
    x = lb.x.astype(np.int64)
    deg = x.sum(1)
    n, t0 = lb.n, time.time()
    seen, rows, count = set(), [], {"orders": 0, "distinct maximal supports": 0, "with a D-flat point": 0, "and no unbroken U(1) on Standard Model states": 0, "and every pair block at the wanted rank": 0}
    for seed in range(int(first), int(first) + int(number)):
        rng = np.random.default_rng(seed)
        on = np.zeros(n, bool)
        offdeg = deg.copy()                                              # total degree in off fields of every monomial
        order = rng.permutation(n)
        if starts:                                                       # around a known support: its fields first, some of them dropped to the end
            base = starts[seed % len(starts)]
            keep = base & (rng.random(n) > drop)
            order = np.r_[rng.permutation(np.flatnonzero(keep)), rng.permutation(np.flatnonzero(~keep))]
        for j in order:
            if ((offdeg - x[:, j]) >= 2).all():
                on[j] = True
                offdeg = offdeg - x[:, j]
        count["orders"] += 1
        key = on.tobytes()
        if key in seen:
            continue
        seen.add(key)
        count["distinct maximal supports"] += 1
        eff = ph.eff(on)
        if eff is None:
            continue
        count["with a D-flat point"] += 1
        left = ph.covers(eff)
        if left:
            continue
        count["and no unbroken U(1) on Standard Model states"] += 1
        up, low = np.nonzero(lb.d["ops"][0][0])
        both = int(sum(eff[a] and eff[b] for a, b in zip(up, low, strict=True)))
        rk = {nm: ms.bound(nm, eff, 8) for nm in ms.bl}
        full = all(rk[nm] >= want[nm] for nm in ms.bl)
        row = {"seed": seed, "maximal support": int(on.sum()), "fields on (D-flat part)": int(eff.sum()), "on": [lb.keys[i] for i in np.flatnonzero(eff)], "hidden doublets with both components on": both,
               "pair blocks (matching bound, 8 vevs)": rk, "pairs short": int(sum(max(0, want[nm] - rk[nm]) for nm in ms.bl))}
        if full:
            count["and every pair block at the wanted rank"] += 1
        if row["pairs short"] <= 1:
            a, b = gen.numbers(eff, 1), gen.numbers(eff, 2)
            row["generic numbers (two control seeds)"] = [a, b]
            row["controls agree on the ranks"] = all(a[k] == b[k] for k in ("Higgs rank", "rank yu", "rank yd", "rank ye"))
            row["score"] = [-row["pairs short"], int(a["weight of the cubic Hu in the light Hu"] > 1e-12), a["rank yu"] + a["rank yd"] + a["rank ye"]]
            print(seed, "on", row["fields on (D-flat part)"], "pairs short", row["pairs short"], "Higgs rank", a["Higgs rank"], "top weight", f"{a['weight of the cubic Hu in the light Hu']:.2e}", "ranks yu yd ye", a["rank yu"], a["rank yd"], a["rank ye"], f"{time.time() - t0:.0f} s", flush=True)
        rows.append(row)
        if count["orders"] % 200 == 0:
            print("   ", count, f"{time.time() - t0:.0f} s", flush=True)
            json.dump({"counts": count, "rows": rows}, open(out, "w"))
    best = sorted([r for r in rows if "score" in r], key=lambda r: r["score"], reverse=True)
    res = {"counts": count, "wanted ranks": want, "best by (pairs short, cubic Hu in the light Hu, sum of the Yukawa ranks)": best[:40], "rows": rows}
    json.dump(res, open(out, "w"))
    print(count, flush=True)
    for r in best[:12]:
        a = r["generic numbers (two control seeds)"][0]
        print(r["seed"], r["fields on (D-flat part)"], "score", r["score"], "Higgs", a["Higgs rank"], "top weight", f"{a['weight of the cubic Hu in the light Hu']:.2e}", "yu yd ye", a["rank yu"], a["rank yd"], a["rank ye"], "pairs", r["pair blocks (matching bound, 8 vevs)"], flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    {"sample": sample}[a[0]](*a[1:])
