# ruff: noqa: E501, E741
r"""Children of M43 with one order-3 shift: the family rule first, then a matter parity with D = 0 and B - L broken  (task m43-shift, step 2)

Rule by cubic terms Q u H_u, one H_u component at a time (copies: same left momentum and sector, R10562):
  one:   some H_u joins exactly one Q to one u (largest matching 1);
  taken: some H_u joins two or more, and the string has an anti-Q or an anti-u that could take one copy.
Then every matter parity (most even neutral fields first, at most MOST): D = 0 on even neutral fields; no U(1) left on the known matter; rank of (L H_u)^2 at least two; the rule again inside the parity (odd Q, odd u, even H_u; `taken` needs an odd anti-Q or anti-u).
One child for every (k_Y, chirals, gauge bosons, numbers of every kind, hidden algebra, cubic pattern); at most PER rows of every (k_Y, free, chirals, gauge) are built.
Run: python FILE PARENT.json INDEX OUT.json META.json PER MOST CHILD.out [CHILD.out ...]
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from low_ky2_best import anomaly
from low_ky_pass import fractional, left
from one_heavy_children import read
from one_heavy_children_screen import build
from scipy.optimize import linear_sum_assignment
from sixth_lattices_parity import neutral_doublets, neutrinos
from sixth_lattices_tests import hidden, model
from sixth_susy_parity import Even, pairs, parities
from sixth_susy_scan import numbers


def tops(M, odd=None):
    """{H_u: (matching, pairs)} of the cubic terms Q u H_u; with a parity only odd x odd x even."""
    a, out = M.at, {}
    for i, j, h in M.cubic(a["Q+"], a["u"], a["Hu-"]):
        q, u, x = int(a["Q+"][i]), int(a["u"][j]), int(a["Hu-"][h])
        if odd is None or (odd[q] and odd[u] and not odd[x]):
            out.setdefault(x, []).append((q, u))
    r = {}
    for h, t in out.items():
        Q, U = sorted({x for x, _ in t}), sorted({x for _, x in t})
        T = np.zeros((len(Q), len(U)))
        for q, u in t:
            T[Q.index(q), U.index(u)] = 1
        i, j = linear_sum_assignment(-T)
        r[h] = (int(T[i, j].sum()), t)
    return r


def rule(M, odd=None):
    t = tops(M, odd)
    n = sum(len(M.at[k]) if odd is None else int(odd[M.at[k]].sum()) for k in ("~Q+", "~u"))
    return "one" if any(m == 1 for m, _ in t.values()) else "taken" if t and n else None


def study(M, most):
    v = Even(M, np.zeros(len(M.P), bool), [])                           # every neutral field on: a U(1) left here is left in every parity
    if not len(v.p) or not v.solvable() or left(v.prepare())[1]:
        return {"parities": -1}, []
    _, X, Z = parities(M)
    known, N, seen, todo, out, memo, c = np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")]), M.at["N"], set(), [], [], {}, Counter()
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        k = (odd[N].tobytes(), odd[known].tobytes())
        if k not in seen:
            seen.add(k)
            todo.append((int((~odd[N]).sum()), odd, z))
    todo.sort(key=lambda t: -t[0])
    c["parities"] = len(todo)
    for _, odd, z in todo[:most]:
        r = rule(M, odd)
        c[f"rule {r}"] += 1
        k = odd[N].tobytes()
        if k not in memo:
            v = Even(M, odd, [])
            v = v.prepare() if len(v.p) and v.solvable() else None
            memo[k] = (v, left(v) if v else None)
        v, u = memo[k]
        if v is None:
            continue
        c["D = 0"] += 1
        c["D = 0, no U(1) on matter"] += not u[1]
        if u[1] or not r:
            continue
        n = neutrinos(v, odd)
        c["also rule and two Majorana"] += n > 1
        out.append({"z": z.tolist(), "rule": r, "Majorana": n, "U(1) left": u[0], "never massive": float(sum(x[3] for x in pairs(v, odd) + neutral_doublets(v, odd))), "on": sum(len(v.kinds[q]) for q in v.i), "tops": {h: x for h, x in tops(M, odd).items()}})
    return dict(c), out


def line(M):
    a = M.at
    return [len(a["~Q+"]), len(a["~u"]), len(a["~d"]), len(a["~e"]), len(a["Hu-"])]


if __name__ == "__main__":
    o, per, most, t0 = json.load(open(sys.argv[1]))[int(sys.argv[2])], int(sys.argv[5]), int(sys.argv[6]), time.time()
    P = model(o["tag"], o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
    meta, res, sig, seen, n0, c = json.load(open(sys.argv[4])), [], Counter(), set(), 0, Counter()

    def content(M, kY):
        N = numbers(M.P, M.c, M.w, M.Y)
        return json.dumps([round(kY, 4), len(M.ch), len(M.g), hidden(M), sorted((str(a), b) for a, b in N.items()), sorted(m for m, _ in tops(M).values())])
    seen.add(content(P, o["kY"]))
    for path in sys.argv[7:]:
        L = [x.split("|") for x in open(path)]
        for r, x in zip(read(path, meta), L, strict=False):
            n0 += 1
            s = (round(r["kY"], 4), r["free"], r["chirals"], int(x[3].split()[1]))
            sig[s] += 1
            if sig[s] > per:
                continue
            M = build(P.L, tuple(o["V"]), r["l"], r["k"], P.c, P.w, r["Y"])
            c["built"] += 1
            k = content(M, r["kY"])
            if k in seen:
                continue
            seen.add(k)
            assert np.abs(72 * M.X - np.round(72 * M.X)).max() < 1e-3 and len(M.ch) == r["chirals"] and np.abs(M.g @ M.Y).max() < 1e-5
            e = {"l": np.round(r["l"], 6).tolist(), "k": r["k"], "kY": r["kY"], "free": r["free"], "hidden": hidden(M), "Y": M.Y.tolist(), "anomaly": anomaly(M), "fractional": int(fractional(M).sum()), "extra Q u d e, Hu": line(M),
                 "rule": rule(M), "tops": sorted(m for m, _ in tops(M).values())}
            c["contents"] += 1
            c[f"rule {e['rule']}"] += 1
            if e["rule"]:
                try:
                    e["counts"], e["models"] = study(M, most)
                except MemoryError:
                    e["models"] = "too many"
            res.append(e)
            if e.get("models"):
                g = e["models"]
                print(len(res), round(e["kY"], 4), e["hidden"], e["extra Q u d e, Hu"], "frac", e["fractional"], "k", e["k"], e["rule"], e["counts"] if g != "too many" else g, flush=True)
                for m in g[:3] if g != "too many" else ():
                    print("     ", m["rule"], "Majorana", m["Majorana"], "never", m["never massive"], "U(1)", m["U(1) left"], "on", m["on"], m["tops"], flush=True)
            if len(res) % 25 == 0:
                json.dump(res, open(sys.argv[3], "w"), separators=(",", ":"))
    json.dump(res, open(sys.argv[3], "w"), separators=(",", ":"))
    S = [e for e in res if isinstance(e.get("models"), list)]
    print("rows", n0, "signatures", len(sig), dict(c), "worst anomaly", max((e["anomaly"] for e in res), default=0), "parity", sum(e["counts"]["parities"] > 0 for e in S), "U(1) left with every neutral field on", sum(e["counts"]["parities"] < 0 for e in S), "D = 0", sum(e["counts"].get("D = 0", 0) > 0 for e in S),
          "no U(1) on matter", sum(e["counts"].get("D = 0, no U(1) on matter", 0) > 0 for e in S), "and rule in the parity", sum(bool(e["models"]) for e in S), "and two Majorana", sum(any(m["Majorana"] > 1 for m in e["models"]) for e in S), round(time.time() - t0), "s")
