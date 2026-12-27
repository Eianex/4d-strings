# ruff: noqa: E501
r"""The class of W and the anomalies of the hidden groups (task hidden-su3): why a hidden SU(3) cannot lose all its matter when a Q pair stays light.

A character chi of the labels with chi(W) = t acts on fermions as chi - theta (2 theta = t) and on gauginos as theta.  For a simple factor a of dual Coxeter number C_a:
    A_a = 2 C_a theta + sum_fields 2 T_a (chi - theta)
One axion cancels all of them: A_a = k_a delta (levels: colour and weak 2, hidden 1).  A pair with mass from W adds 0, a pair with chi sum 0 (mass from K) adds -2 theta = -t, a pair with sum -t adds -2t.  So with
    C_eff = C_a - n_0 - 2 n_1      (n_0, n_1: fundamental pairs, one unit each, without mass from W and with sum 0 or -t)
A_a = C_eff t, and C_eff = k_a s modulo the order of t with one s for the whole model.  Colour with one Q pair: 3 - 2 = 1 = 2 s, s = 2 (mod 3): every hidden group of level 1 has C_eff = 2 (mod 3).
SU(3): n_0 + 2 n_1 = 1 (mod 3), never 0.   Colour with {L, e}: 3 = 2 s, s = 0: SU(3) may lose all its matter.

Checked here on the full massless spectra, for every stored character that commutes with the factor (classes of its roots 0), modulo 9 with W = 3 and theta = 6.
Run: python FILE LABELDIR FOUND.jsonl CACHE.jsonl OUT.json
"""

import json
import os
import sys
from collections import Counter

import numpy as np
from e62f_set_rules import tname
from generic_count_lib import Model

COL = {"Q": 2, "Qb": 2, "u": 1, "ub": 1, "d": 1, "db": 1}
WEAK = {"Q": 3, "Qb": 3, "L": 1, "H": 1}


def sm(t):
    """(colour index 2T summed over the weak components, weak index summed over colour, dimension) of a type; octets 6, weak triplets 4."""
    if t in COL or t in WEAK or t in ("e", "eb", "1"):
        return COL.get(t, 0), WEAK.get(t, 0), {"Q": 6, "Qb": 6, "L": 2, "H": 2, "e": 1, "eb": 1, "1": 1}.get(t, 3)
    p, q, w, _ = (int(v) for v in t[1:].split(","))
    d = (p + 1) * (q + 1) * (p + q + 2) // 2
    t3 = d * (p * p + q * q + p * q + 3 * p + 3 * q) // 12                      # 2 T = 2 d C2 / 8 with C2 = (p^2 + q^2 + pq + 3p + 3q) / 3
    return t3 * (w + 1), d * w * (w + 1) * (w + 2) // 6, d * (w + 1)


def factors(c):
    """[(kind, N, columns, simple roots, orthogonal to hypercharge)] of the hidden simple factors."""
    g, y, at, out = np.array(c.d["gram"]), np.array(c.d["y"], float), 0, []
    for f in c.d["factors"]:
        s = np.array(f["simple"], float)
        n = len(s)
        gram = s @ g @ s.T
        lev = 2 * c.d["U"] ** 2 / gram.diagonal().max()
        simply = np.ptp(gram.diagonal()) < 1e-6
        dims = sorted(len(z[0]) for z in (f["irreps"].values() if isinstance(f["irreps"], dict) else f["irreps"]))
        out.append({"rank": n, "SU(N)": simply and set(dims) <= {1, n + 1}, "level": round(float(lev)), "col": slice(at, at + n), "simple": np.rint(s).astype(np.int64), "hidden": bool(np.abs(s @ g @ y).max() < 1e-6)})
        at += n
    return out


def values(co, div, w, x):
    fr, to = [i for i, d in enumerate(div) if not d], next(i for i, d in enumerate(div) if d)
    return (np.array(co)[:, fr] @ np.array(x) + 3 * pow(w[to], -1, 3) * np.array(co)[:, to]) % 9


def main(labels, found, cache, out):
    cs, rows, tab = {r["key"]: r for r in map(json.loads, open(cache))}, [], Counter()
    for f in map(json.loads, open(found)):
        p = f"{labels}/L_{f['key']}.pkl"
        if not f["found"] or not os.path.exists(p):
            continue
        m, r = Model(p), cs[f["key"]]
        c = m.c
        assert [tuple(z) for z in r["comp"]] == c.comp
        i3, i2, dim = np.array([sm(t) for t in c.type]).T
        ety = np.array([sm(tname(t)) for t in r["eaten"]], int).reshape(-1, 3)
        fac = [z for z in factors(c) if z["SU(N)"] and z["hidden"]]
        for x in f["found"]:
            v = values(r["co"], r["div"], r["w"], x["x"])
            g = values(r["eaten labels"], r["div"], r["w"], x["x"]) + 6 if len(ety) else ety[:0, 0]  # gauginos of the roots with Standard Model charge
            a3, a2 = (2 * n * 6 + int((i * (v - 6)).sum()) + int((e * g).sum()) for n, i, e in ((3, i3, ety[:, 0]), (2, i2, ety[:, 1])))
            tab["colour = weak", (a3 - a2) % 9 == 0] += 1
            s = a3 * 5 % 9                                                     # delta = A_3 / 2
            for z in fac:
                n, lab = z["rank"] + 1, c.hidden[:, z["col"]]
                ch = lab.any(1)
                rt = [k for k in m.roots if any((k["r"] == q).all() for q in z["simple"])]
                if not all(root(m, r, x["x"], k) for k in rt):               # chi must commute with the factor
                    tab["character does not commute with the factor", ""] += 1
                    continue
                cnt = Counter()
                for j in np.flatnonzero(ch):
                    cnt[int(v[j])] += int(dim[j])
                assert all(k % n == 0 for k in cnt.values()), (f["key"], cnt)
                a = 2 * n * 6 + sum(k // n * (q - 6) for q, k in cnt.items())
                ok = (a - z["level"] * s) % 9 == 0
                ce = (a % 9) // 3 if a % 3 == 0 else None     # A = C_eff t, t = 3
                tab["hidden factor = colour, by level", ok] += 1
                rows.append((f["key"], json.dumps(x["from K"], sort_keys=True), f"SU({n})_{z['level']}", "mu from K" if x["mu from K"] else "mu from W", ce))
    print(dict(tab))
    t = Counter((p, g, m_, ce) for _, p, g, m_, ce in rows)
    for k, v in sorted(t.items(), key=str):
        print(k, v, "contents", len({r[0] for r in rows if (r[1], r[2], r[3], r[4]) == k}))
    json.dump({"table": [[*map(str, k), v] for k, v in tab.items()], "C_eff mod 3": [[*k, v, sorted({r[0] for r in rows if (r[1], r[2], r[3], r[4]) == k})] for k, v in sorted(t.items(), key=str)]}, open(out, "w"), indent=0)


def root(m, r, x, k):
    """Is the class of the root K zero?  Its label in the coordinates of the cache comes from two components of one multiplet that differ by it."""
    c = m.c
    if not hasattr(m, "step"):
        m.step = {}
    t = tuple(k["r"].tolist())
    if t not in m.step:
        at = {(c.comp[j][0], tuple(c.q[j].tolist())): j for j in range(len(c.comp))}
        m.step[t] = next(((j, at[c.comp[j][0], tuple((c.q[j] - k["r"]).tolist())]) for j in range(len(c.comp)) if (c.comp[j][0], tuple((c.q[j] - k["r"]).tolist())) in at), None)
    z = m.step[t]
    if z is None:
        return False
    v = values([r["co"][z[0]], r["co"][z[1]]], r["div"], r["w"], x)
    return int(v[0]) == int(v[1])


if __name__ == "__main__":
    main(*sys.argv[1:])
