# ruff: noqa: E501
r"""D = 0 with EVERY hidden generator for the characters kept by relations3_order9.py, which only looked at the charges (task relations-3).

Unknowns: every neutral field of class 0.  Least squares of D (charges with the anomalous term, and the hidden steps between those fields) from random starts.  |D|^2 of a moment map has no false minima on a
connected orbit space, so equal positive values from all starts mean "no"; it is still a float statement.  Also the number of broken charges at the zero, and F equations against free directions.
Run: python FILE DEFS.json CACHE.jsonl FOUND.jsonl OUT.jsonl SCRATCH_DIR [KEY,KEY or all] [LEAST]     LEAST: only characters with at least this many free directions minus F equations
"""

import contextlib
import io
import json
import os
import sys
import time
from collections import Counter

import numpy as np
import relations3_labels as la
from generic_count_lib import Model
from generic_count_sets import Count
from scipy.optimize import least_squares


def load(defs, key, tmp):
    one, lab = f"{tmp}/def_{key}.json", f"{tmp}/L_{key}.pkl"
    if not os.path.exists(lab):
        la.define(defs, key, one)
        with contextlib.redirect_stdout(io.StringIO()):
            la.labels(one, lab)
    return Count(Model(lab))


def dterms(ct, on, starts=6, seed=0):
    """(least |D|^2, x, rank of the charges on, rank on every field)."""
    q, d0 = ct.dq[on].T, ct.dt / (48 * np.pi**2)
    q, d0 = q[np.abs(q).max(1) > 1e-12] if len(on) else q, d0[np.abs(q).max(1) > 1e-12]
    if not hasattr(ct, "steps"):
        ct.steps = [e for _, e in ct.generators()]
    g = [e[np.ix_(on, on)] for e in ct.steps]
    g = [e for e in g if np.abs(e).max(initial=0) > 1e-9]
    n, rng, best = len(on), np.random.default_rng(seed), (9.0,)

    def res(y):
        x = y[:n] + 1j * y[n:]
        o = np.array([x.conj() @ (e @ x) for e in g], complex)
        return np.r_[q @ np.abs(x) ** 2 - d0, o.real, o.imag]

    def jac(y):
        x = y[:n] + 1j * y[n:]
        a = np.array([e @ x for e in g], complex).reshape(-1, n)
        b = np.array([x.conj() @ e for e in g], complex).reshape(-1, n)
        dr, di = a + b, 1j * (b - a)
        return np.vstack([np.c_[2 * q * y[:n], 2 * q * y[n:]], np.c_[dr.real, di.real], np.c_[dr.imag, di.imag]])

    full = int(np.linalg.matrix_rank(ct.dq, 1e-8))
    for i in range(starts):
        r = least_squares(res, rng.normal(size=2 * n) * 0.15, jac, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
        x = r.x[:n] + 1j * r.x[n:]
        k = int(np.linalg.matrix_rank(ct.dq[[on[j] for j in np.flatnonzero(np.abs(x) > 1e-5)]], 1e-8)) if np.abs(x).max() > 1e-5 else 0
        same = i and abs(2 * r.cost - best[0]) < 1e-6 * best[0]
        if 2 * r.cost < best[0]:
            best = 2 * r.cost, x, k, full
        if best[0] < 1e-20 or same:                                          # a zero, or the same positive minimum twice
            break
    return best


def main(defs, cache, found, out, tmp, keys="", least="-99"):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    done = {json.loads(x)["key"] for x in open(out)} if os.path.exists(out) else set()
    for f in map(json.loads, open(found)):
        xs = [x for x in f["found"] if x["D"] == "every charge broken" and x["mu from K"]]  # mu in W is the usual mu problem, not followed
        if not xs or f["key"] in done or keys not in ("", "all") and f["key"] not in keys.split(","):
            continue
        t0, r = time.time(), cs[f["key"]]
        q, rk = np.array(r["q"], float), {}
        for x in xs:                                                        # free directions minus F equations, by charges
            k = tuple(x["vevs"])
            rk[k] = rk.get(k) or int(np.linalg.matrix_rank(q[x["vevs"]]))
        xs = [x for x in xs if len(x["vevs"]) - rk[tuple(x["vevs"])] - len(x["class t"]) >= int(least)]
        if not xs:
            continue
        if not r["hidden"]:                                                 # no hidden step: the linear programme of the charges was already the whole of D = 0
            q = np.array(r["q"], float)
            rows = [{"from K": x["from K"], "mu from K": x["mu from K"], "x": x["x"], "classes": x["classes Q u d L e Hu Hd"], "least D^2": 0.0, "D": x["D"], "zero": x["vevs"], "class t": x["class t"], "free": len(x["vevs"]) - int(np.linalg.matrix_rank(q[x["vevs"]]))} for x in xs]
            with open(out, "a") as h:
                h.write(json.dumps({"key": f["key"], "no hidden step": True, "kept": rows}) + "\n")
            print(f["key"], "no hidden step", dict(Counter(z["free"] - len(z["class t"]) for z in rows)), flush=True)
            continue
        ct = load(defs, f["key"], tmp)
        assert [tuple(c) for c in r["comp"]] == ct.m.c.comp
        neu, co, div = [int(j) for j in ct.neu], np.array(r["co"]), r["div"]
        fr, to = [i for i, d in enumerate(div) if not d], next(i for i, d in enumerate(div) if d)
        s, memo, rows, tab = pow(r["w"][to], -1, 3), {}, [], Counter()
        for x in xs:
            v = (co[neu][:, fr] @ np.array(x["x"]) + 3 * s * co[neu][:, to]) % 9
            on = tuple(np.flatnonzero(v == 0).tolist())
            if on not in memo:
                b = dterms(ct, list(on))
                memo[on] = float(b[0]), b[2] == b[3], b[2]
            c, ok, rk = memo[on]
            word = "no" if c > 1e-12 else "every charge broken" if ok else "charges left"
            tab[json.dumps(x["from K"], sort_keys=True), word] += 1
            rows.append({"from K": x["from K"], "mu from K": x["mu from K"], "x": x["x"], "classes": x["classes Q u d L e Hu Hd"], "least D^2": float(f"{c:.2g}"), "D": word, "zero": [neu[i] for i in on], "class t": [neu[i] for i in np.flatnonzero(v == 3)], "free": len(on) - rk})
        res = {"key": f["key"], "table": [[*k, n] for k, n in sorted(tab.items())], "kept": [z for z in rows if z["D"] != "no"], "least D^2 of the others": sorted({z["least D^2"] for z in rows if z["D"] == "no"})[:4]}
        with open(out, "a") as h:
            h.write(json.dumps(res) + "\n")
        print(f["key"], res["table"], res["least D^2 of the others"], "free - F", dict(Counter(z["free"] - len(z["class t"]) for z in res["kept"])), f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
