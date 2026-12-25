# ruff: noqa: E501
r"""The class-18 table of B565D9970A05 with the degree-5 and degree-6 coefficients computed here, and the certified points on it (task exact-higher, sections 3 and 4).

table  TABLE.pkl FIELDS.pkl OUT.pkl OUT.json VALUES.json ...   values put in the table (W and tensors): exact, Monte Carlo with error below 10 %, zeros taken out; the rest stays random
carry  OLD.pkl NEW.pkl POINTS.jsonl TAG OUT.jsonl HIGH    the certified point TAG (a zero of OLD.pkl with the draw HIGH) followed to NEW.pkl: the coefficients that stay random keep
       the values of the old draw, only the computed ones change; certificate in 113-bit numbers and six draws of the masses (b565_descent.certify)
Coefficient of the table = GST^(k-3) mu / (factorials of repeated fields), as b565_top_rule_walk.values does for the quartics.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE table|carry ...
"""

import json
import pickle
import sys
from collections import Counter
from math import factorial

import numpy as np

ERR, ZERO = 0.10, 0.05


def accepted(row):
    """(kind, mu): 'exact', 'monte carlo', 'zero' or 'random'."""
    mu = row.get("mu")
    if mu is None:
        return "random", None
    if "spread" in row:
        assert row["spread"] < 1e-6 and abs(row["imaginary"]) < 1e-6
        return ("zero", 0.0) if abs(mu) < 1e-6 else ("exact", mu)
    if row.get("runs") and row["runs"][0][3] is None:
        return "zero", 0.0                                              # no picture change closes
    e = row["error"]
    if abs(mu) + 3 * e < ZERO:
        return "zero", 0.0
    if e < ERR * abs(mu) and abs(row.get("imaginary", 0.0)) < max(3 * e, 1e-6):
        return "monte carlo", mu
    return "random", None


def table(path, fields, out, report, *files):
    import b565_descent_zeros as bz
    import b565_top_rule_walk as tw

    with open(path, "rb") as h:
        d = pickle.load(h)
    val = {}
    for f in files:
        for r in json.load(open(f))["rows"]:
            val[tuple(r["fields"])] = accepted(r)                       # a later file replaces an earlier one
    # control of conventions: the cubic and quartic values of the table against the same amplitude that gives the new values
    amp, at, _ = bz.amplitude(fields)
    import mpmath as mp

    s, worst, n = mp.mpf("1e-10") * 7 / 10, 0.0, 0
    ex = tw.values()[0]
    for q, z in list(ex.items()):
        if any(i not in at for i in q) or len(q) != 4 or z == 0 or n >= 60:
            continue
        ids = [at[i] for i in q]
        tws = [i for i in ids if amp.al.tw[i]]
        if len(tws) == 4:
            continue
        o = (*tws, *(i for i in ids if not amp.al.tw[i]))
        lam = complex(amp.quartic(o, s, s)[0] / (2 * mp.pi))
        f = np.prod([factorial(k) for k in Counter(q).values()])
        worst, n = max(worst, abs(tw.GST * lam / f - z)), n + 1
    stat, value, keep = Counter(), d["value"].copy(), np.ones(len(d["ten"]), bool)
    for k, name, deg, q in bz.rows(d):
        if deg not in (5, 6):
            continue
        kind, mu = val.get(q, ("random", None))
        stat["W" if name == "W" else "tensors", deg, kind] += 1
        if kind == "zero":
            keep[k] = False
        elif kind != "random":
            value[k] = tw.GST ** (deg - 3) * mu / np.prod([factorial(c) for c in Counter(q).values()])
    d["value"] = value
    for k in ("ten", "ent", "pos", "size", "value", "new rows"):
        if k in d:
            d[k] = d[k][keep]
    d["exact-higher"] = "degree 5 and 6 values of exact_higher_b565.py"
    with open(out, "wb") as h:
        pickle.dump(d, h)
    res = {"note": "Rows of the class-18 table of total degree 5 and 6 by what is now in them.", "quartics of the table recomputed with the same amplitude: number, largest difference": [n, float(worst)],
           "rows (W or tensors, degree, kind)": [[*k, v] for k, v in sorted(stat.items())], "rows taken out as zero": int((~keep).sum())}
    json.dump(res, open(report, "w"), indent=1)
    print(json.dumps(res, indent=1), flush=True)


def constrained(m, known, was):
    """Coefficients on the rows of m.x: in every block of hidden invariants the invariant vector that fits the computed entries (least squares); the directions of the
    block that the computed entries do not see keep the old random values. Returns (coefficients, statistics by degree).
    The misfit of the computed entries is their own gauge identity; an entry not computed whose block is fully seen is fixed by the hidden symmetry."""
    val, stat = {}, {}
    for x, blocks, _ in m.part:
        rows = [tuple(r) for r in x.tolist()]
        deg = sum(rows[0])
        st = stat.setdefault(deg, {"blocks with computed entries": 0, "largest misfit of the computed entries": 0.0, "largest computed entry outside every invariant": 0.0,
                                    "entries fixed by the hidden symmetry": 0, "entries still random": 0, "computed entries": 0})
        b, inside = np.zeros(len(rows), complex), np.zeros(len(rows), bool)
        for k, sb in blocks:
            idx = np.arange(len(rows))[k]
            inside[idx] = True
            y_old = sb @ np.array([was.get(rows[i], 0) for i in idx])
            kn = [j for j, i in enumerate(idx) if deg > 4 and rows[i] in known]
            if not kn:
                b[idx] = sb.T @ y_old
                st["entries still random"] += len(idx) if deg > 4 else 0
                continue
            A = sb[:, kn].T
            aK = np.array([known[rows[idx[j]]] for j in kn])
            u, sv, vh = np.linalg.svd(A, full_matrices=True)
            rk = int((sv > 1e-9).sum())
            y = vh[:rk].conj().T @ ((u[:, :rk].conj().T @ aK) / sv[:rk])
            null = vh[rk:].conj().T
            st["blocks with computed entries"] += 1
            st["largest misfit of the computed entries"] = max(st["largest misfit of the computed entries"], float(np.abs(A @ y - aK).max()))
            st["computed entries"] += len(kn)
            st["entries fixed by the hidden symmetry" if rk == len(sb) else "entries still random"] += len(idx) - len(kn)
            b[idx] = sb.T @ (y + null @ (null.conj().T @ y_old))
        if deg > 4:
            out = [abs(known[r]) for r, i in zip(rows, inside, strict=True) if not i and r in known]
            st["largest computed entry outside every invariant"] = max([st["largest computed entry outside every invariant"], *out])
        for r, z in zip(rows, b, strict=True):
            val[r] = z
    return np.array([c if sum(r) <= 4 else val[tuple(r)] for r, c in zip(m.x.tolist(), m.c, strict=True)]), stat


def carry(old, new, points, tag, out, high):
    import b565_degree9_three as th
    import b565_descent as bd

    r = next(x for x in map(json.loads, open(points, encoding="utf8")) if x.get("solved") and x["tag"] == tag)
    v = np.array([complex(*z) for z in r["v"]])
    d0, m0, p0 = bd.setup(old, high)
    before = [bd.measure(d0, p0, v, bd.K, s)[0]["scores"] for s in range(100, 106)]     # six draws of the masses on the old table
    was = {tuple(x): c for x, c in zip(np.asarray(m0.x).tolist(), m0.c, strict=True)}
    d, m, p = bd.setup(new, high)
    x = np.asarray(m.x).tolist()
    c0 = bd.projected(m, lambda t: was.get(t, 0))
    fresh = [t for t in map(tuple, x) if t not in was]                  # monomials that the old table did not have: their random values are those of the new draw
    was = {**{tuple(t): z for t, z in zip(x, m.c, strict=True)}, **was}
    target = {t: m.ex[t] if t in m.ex else was.get(t, 0) for t in map(tuple, x)}
    c1, stat = constrained(m, m.ex, was)
    print("hidden invariants and computed entries, by degree:", json.dumps({k: v for k, v in stat.items() if 4 < k < 7}), flush=True)
    new_rows = [i for i, t in enumerate(map(tuple, x)) if t in m.ex and sum(t) > 4]
    moved = max((abs(c1[i] - target[tuple(x[i])]) for i in new_rows), default=0.0)
    five = [i for i in new_rows if sum(x[i]) == 5]
    moved5 = max((abs(c1[i] - target[tuple(x[i])]) for i in five), default=0.0)
    change = max((abs(c1[i] - c0[i]) for i in new_rows), default=0.0)
    print("draw", high, "monomials", len(x), "new", len(fresh), "by degree", np.bincount([sum(t) for t in fresh], minlength=11)[3:].tolist(), "|", "all", "by degree", np.bincount(np.asarray(m.x).sum(1))[3:].tolist(), "| computed coefficients of degree 5 and 6:", len(new_rows), "| difference between the invariant fit and the computed values: degree 5", float(moved5), "all", float(moved),
          "| largest change from the random value", float(change), flush=True)
    log = lambda s: print(s, flush=True)  # noqa: E731
    th.STORE.clear()
    with open(out, "a", encoding="utf8") as h:
        y, e, off = bd.follow(m, v, c0, c1, log)
        bd.put(m, c1)
        tag2 = f"{tag} | with the computed coefficients of degree 5 and 6"
        extra = {"draw": int(high), "from": tag, "computed coefficients": len(new_rows), "moved by the projection, degree 5": float(moved5), "moved by the projection, all": float(moved), "hidden invariants and computed entries, by degree": {str(k): v for k, v in stat.items() if 4 < k < 7}, "switched off": [str(d["keys"][i]) for i in off],
                 "moved, largest change of log10 |v|": float(np.abs(np.log10(np.abs(y[(y != 0) & (v != 0)]) / np.abs(v[(y != 0) & (v != 0)]))).max()), "numbers before": r.get("numbers"), "scores before, six draws of the masses (names in b565_descent.SCORES)": before}
        if e < 1e-8 and np.abs(y).max() < 0.7:
            bd.certify(d, m, p, y, tag2, h, extra)
        else:
            h.write(json.dumps({"tag": tag2, "solved": False, "misfit": e, "largest vev": float(np.abs(y).max()), **extra}, default=float) + "\n")
            print("NOT FOLLOWED", tag2, e, flush=True)


if __name__ == "__main__":
    {"table": table, "carry": carry}[sys.argv[1]](*sys.argv[2:])
