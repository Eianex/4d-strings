# ruff: noqa: E501
"""551D40AD725A, character 39: follow-ups of the second code (local-551d-second) done with the complete hidden rules (task rule-i-audit).

Needs the scripts chosen_551d_*.py and the data chosen_551d_* of branch 551d-chosen (@ 4dedf6a1) on PYTHONPATH / in CHOSEN_DATA (not integrated when this was written).

complete RAW.pkl OUT.pkl QUARTIC.json    the raw table (rule_i_audit.py raw) with the rows that the exact rule keeps, then b565_top_rule_walk.exact (exact cubic and quartic numbers)
eight   XOLD.pkl XNEW.pkl POINTS.jsonl TAG OUT.json
                                         the support of the zero TAG against degree 8, 9, 10: F equations with a single term (chosen_551d_descent.singles) in the old table
                                         (shortcut) and in the complete one; the monomials that only the complete table has
zeros   XOLD.pkl XNEW.pkl OUT.json FILE.jsonl [FILE.jsonl ...]
                                         every solved zero of the files: largest gradient of the monomials of its degree that the old table lacks (unit coefficients),
                                         and the numbers stored with it (massless pairs, mu, y_t, distance)
law     X.pkl POINTS.jsonl TAG OUT.json [DRAWS]
                                         the count of chosen_551d_descent.count with the two laws of the mass coefficients: moduli uniform in 0.5 to 1.5 (the code)
                                         and log-uniform in 1/3 to 3 (the sentence of the criteria of 551d-chosen, as read by the second code)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:CHOSEN_SCRIPTS python FILE ...
"""

import json
import os
import pickle
import sys
from math import pi
from pathlib import Path

import numpy as np


def complete(raw, out, quartic):
    import b565_top_rule_walk as tw
    import rule_i_audit as ra

    with open(raw, "rb") as h:
        d = pickle.load(h)
    keep, k, c = np.ones(len(d["ten"]), bool), {}, None
    for name in d["names"]:
        k[name] = iter(np.flatnonzero(d["ten"] == d["names"].index(name)))
    for name, _, q, _ in ra.rows_of(d):
        if c is None:
            c = __import__("b565_walk").ce.pr.Vac(d["key"]).ru
        keep[next(k[name])] = bool(c.hidden().inside(q))
    d.pop("content", None)
    print("rows", len(keep), "kept by the exact rule", int(keep.sum()), flush=True)
    for key in ("ten", "ent", "pos", "size"):
        d[key] = d[key][keep]
    with open(out + ".tmp", "wb") as h:
        pickle.dump(d, h)
    tw.FILE = Path(quartic)
    tw.exact(out + ".tmp", out)


def _data():
    """The exact quartic numbers of 551d-chosen are read from CHOSEN_DATA if that branch is not integrated."""
    import b565_top_rule_walk as tw

    if os.environ.get("CHOSEN_DATA"):
        tw.FILE = Path(os.environ["CHOSEN_DATA"]) / "chosen_551d_quartic.json"


def _x(path, seed, high, k):
    import chosen_551d_solve as cs

    _data()
    d, m, _ = cs.setup(path, seed, high, k)
    x = np.asarray(m.x)
    return d, m, x[x.sum(1) <= k]


def eight(xold, xnew, points, tag, out):
    import chosen_551d_descent as cd

    r, v0 = cd.load(points, tag)
    on = v0 != 0
    res = {"tag": r["tag"], "V": r["V"], "fields on": int(on.sum())}
    for k in (7, 8, 9, 10):
        row = {}
        for name, path in (("old table (shortcut)", xold), ("complete table (exact rule)", xnew)):
            d, _, x = _x(path, r["seed"], r["high"], k)
            keys = [str(a) for a in d["keys"]]
            sg = cd.singles(x, on)
            low = x[x.sum(1) < k]
            lowest = [(i, j) for i, j in sg if x[j].sum() == k and not _enters(low, on, i)]
            row[name] = {"monomials up to this degree": len(x), "monomials of this degree": int((x.sum(1) == k).sum()), "monomials with every field on": int((x[:, ~on].sum(1) == 0).sum()),
                         "F equations with a single term on the support": len(sg),
                         "of them: one term of this degree and no term of lower degree (fields)": sorted(keys[i] for i, _ in lowest)}
            row[name + ", set"] = {tuple(np.flatnonzero(a).tolist()) + tuple(a[a > 0].tolist()) for a in x}
        new = row["complete table (exact rule), set"] - row["old table (shortcut), set"]
        gone = row["old table (shortcut), set"] - row["complete table (exact rule), set"]
        row["monomials only in the complete table"] = len(new)
        row["monomials only in the old table"] = len(gone)
        row["same single-term fields in both tables"] = row["old table (shortcut)"]["of them: one term of this degree and no term of lower degree (fields)"] == row["complete table (exact rule)"]["of them: one term of this degree and no term of lower degree (fields)"]
        del row["old table (shortcut), set"], row["complete table (exact rule), set"]
        res[f"degree {k}"] = row
        print(k, json.dumps(row, default=int)[:900], flush=True)
    json.dump(res, open(out, "w"), indent=1, default=int)


def _enters(x, on, i):
    """True if some monomial of x enters the F equation of field i on the support."""
    if on[i]:
        return bool(((x[:, ~on].sum(1) == 0) & (x[:, i] > 0)).any())
    off = x[:, ~on].sum(1)
    return bool(((off == 1) & (x[:, i] == 1)).any())


def zeros(xold, xnew, out, *files):
    res, cache = [], {}
    for f in files:
        for r in map(json.loads, open(f, encoding="utf8")):
            if not r.get("solved"):
                continue
            k, seed, high = r["degree"], r.get("seed", r.get("draw")), r.get("high")
            if (k, seed, high) not in cache:
                d, _, xo = _x(xold, seed, high, k)
                _, _, xn = _x(xnew, seed, high, k)
                so = {a.tobytes() for a in xo}
                cache[k, seed, high] = np.array([a for a in xn if a.tobytes() not in so]).reshape(-1, xn.shape[1]), [str(a) for a in d["keys"]]
            new, keys = cache[k, seed, high]
            v = np.array([complex(*z) for z in r["v"]])
            worst = 0.0
            for a in new:
                for i in np.flatnonzero(a):
                    b = a.copy()
                    b[i] -= 1
                    with np.errstate(all="ignore"):
                        worst = max(worst, float(a[i] * np.abs(np.prod(np.where(b > 0, v ** b, 1)))))
            num = r.get("numbers", {}).get("consistent", {})
            res.append({"tag": r["tag"], "source": f.split("/")[-1], "degree": k, "V": r["V"], "fields on": r["on"], "moved from the start": r.get("moved from the start"),
                        "massless pairs": num.get("massless"), "mu GeV": num.get("mu GeV"), "y_t": num.get("y_t"), "top weight": num.get("top weight"),
                        "monomials of the complete table that the old one lacks, up to this degree": len(new), "largest gradient of one of them at the zero (unit coefficient)": worst,
                        "fields on (names)": [keys[i] for i in np.flatnonzero(v)]})
    res.sort(key=lambda z: (z["degree"], z["moved from the start"] if z["moved from the start"] is not None else 9))
    json.dump(res, open(out, "w"), indent=0, default=int)
    for k in sorted({z["degree"] for z in res}):
        zz = [z for z in res if z["degree"] == k]
        print("degree", k, "zeros", len(zz), "still zeros of the complete W (gradient of every new monomial below 1e-25):", sum(z["largest gradient of one of them at the zero (unit coefficient)"] < 1e-25 for z in zz),
              "largest gradient", max(z["largest gradient of one of them at the zero (unit coefficient)"] for z in zz), flush=True)
        for z in zz[:4]:
            print("   ", z["tag"], "moved", z["moved from the start"], "massless", z["massless pairs"], "mu GeV", z["mu GeV"], "y_t", z["y_t"], flush=True)


def law(path, points, tag, out, draws=200):
    import a2cubed_b8_walk as bw
    import b565_degree9_three as th
    import chosen_551d_descent as cd
    import chosen_551d_solve as cs

    r, v = cd.load(points, tag)
    _data()
    d, _, p = cs.setup(path, r["seed"], r["high"], r["degree"])
    k, res = r["degree"], {"tag": r["tag"], "degree": r["degree"], "draws": int(draws), "seeds": "100 to 100 + draws - 1, as chosen_551d_descent.count",
                           "where the law is": "a2cubed_b8_walk.Phys.draw (inherited by b565_walk.Phys): rng.uniform(0.5, 1.5) times a free phase for every term whose exact value is not known"}
    old = bw.Phys.draw

    def log_uniform(self, rng):
        z = self.d["size"]
        self.c = np.where(z != 0, z, np.exp(rng.uniform(-np.log(3), np.log(3), len(z)))) * np.exp(2j * pi * rng.random(len(z)))

    for name, f in (("moduli uniform in 0.5 to 1.5 (the law of the code)", old), ("moduli log-uniform in 1/3 to 3", log_uniform)):
        bw.Phys.draw = f
        th.STORE.clear()
        it = np.array([cd.items(cd.measure(d, p, v, k, s)[0]) for s in range(100, 100 + int(draws))])
        tot = it.sum(1)
        res[name] = {"pass by item": dict(zip(cd.ITEMS, it.mean(0).round(3).tolist(), strict=True)), "items 3 to 13 passed together: histogram": np.bincount(tot, minlength=11).tolist(),
                     "fraction with 11 of 13 or more (9 of these 10, plus the 2 structural)": float((tot >= 9).mean()), "fraction with 10 of 13 or more": float((tot >= 8).mean()),
                     "the six items recomputed by the second code (3, 8, 9, 10, 11, 12) together": float(it[:, [0, 4, 5, 6, 7, 8]].all(1).mean())}
        print(name, json.dumps(res[name]), flush=True)
    bw.Phys.draw = old
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    {"complete": complete, "eight": eight, "zeros": zeros, "law": law}[sys.argv[1]](*sys.argv[2:])
