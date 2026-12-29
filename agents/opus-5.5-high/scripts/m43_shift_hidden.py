# ruff: noqa: E501, E741
r"""Daughters of m43_shift_screen.py with one hidden group whole: is there a matter parity with everything asked at once?  (task m43-shift, step 2)

For every daughter with a model (rule inside the parity, two Majorana, D = 0, no U(1) on matter) and every hidden factor of rank two or more, only the singlets of that factor may be on.  Asked again: D = 0, no U(1) left at all, two Majorana masses, every extra pair and every pair charged under the factor massive (by charges, any number of values).
Forces: guarded_build_window style, generous: every extra pair anywhere between m_S and the string scale is `free`; the quick number is the least miss with gauginos and higgsinos at 3 TeV, m_S = 1e10.
Run: python FILE PARENT.json INDEX SCREEN.json OUT.json MOST
"""
import json
import sys
import time

import numpy as np
from low_ky_pass import left
from m43_shift_screen import rule, tops
from one_heavy_children_screen import build
from sixth_lattices_parity import neutral_doublets, neutrinos
from sixth_lattices_tests import model
from sixth_shifts_short import dual_coxeter
from sixth_susy_parity import Even, pairs, parities


def factors(M):
    """[(name:index, number of components charged, b = sum T(R) - 3 C2)] of the hidden factors."""
    return [(f"{n}:{i}", int((np.abs(M.P @ s.T).max(1) > 1e-6).sum()), round(float(((M.P @ s[0])**2).sum() / 4) - 3 * dual_coxeter(n), 2)) for i, (n, s) in enumerate(M.al) if i not in (M.ic, M.iw) and len(s) > 1]


def hidden_lost(v, odd, s):
    """Fields neutral under the Standard Model and charged under the factor s that never get a mass (the charged ones are counted by pairs())."""
    M = v.M
    P = M.P
    I = np.flatnonzero((np.abs(P @ np.vstack([M.c, M.w]).T).max(1) < .1) & (np.abs(P @ M.Y) < 1e-3) & (np.abs(P @ s.T).max(1) > 1e-6))
    n = 0
    for q in (True, False):
        J = I[odd[I] == q]
        n += len(J) - v.match(v.table(J, J)) if len(J) else 0
    return n


def load(P, o, e):
    return build(P.L, tuple(o["V"]), np.array(e["l"]), e["k"], P.c, P.w, np.array(e["Y"]))


def study(M, most):
    _, X, Z = parities(M)
    N, known = M.at["N"], np.concatenate([M.at[k] for k in ("Q+", "~Q+", "u", "~u", "d", "~d", "L+", "e", "Hu-")])
    out = []
    for nm, n, b in factors(M):
        s = M.al[int(nm.split(":")[1])][1]
        S, seen, memo, best = N[np.abs(M.P[N] @ s.T).max(1) < 1e-6], set(), {}, {}
        todo = []
        for z in Z:
            odd = (X @ z % 2).astype(bool)
            k = (odd[S].tobytes(), odd[known].tobytes())
            if k not in seen:
                seen.add(k)
                todo.append((-int((~odd[S]).sum()), len(todo), odd, z))
        c = {"parities": len(todo), "D = 0": 0, "no U(1) on matter": 0, "Majorana": 0, "all pairs": 0, "all hidden": 0}
        for _, _, odd, z in sorted(todo)[:most]:
            r = rule(M, odd)
            if not r:
                continue
            k = odd[S].tobytes()
            if k not in memo:
                v = Even(M, odd, [nm])
                v = v.prepare() if len(v.p) and v.solvable() else None
                memo[k] = (v, left(v) if v else None)
            v, u = memo[k]
            if v is None:
                continue
            c["D = 0"] += 1
            if u[1]:
                continue
            c["no U(1) on matter"] += 1
            m = neutrinos(v, odd)
            if m < 2:
                continue
            c["Majorana"] += 1
            lost = float(sum(x[3] for x in pairs(v, odd) + neutral_doublets(v, odd)))
            c["all pairs"] += not lost
            h = hidden_lost(v, odd, s)
            c["all hidden"] += not lost and not h
            t = tops(M, odd)
            q = (lost + h, u[0], r != "one")
            if not best or q < best["q"]:
                best = {"q": q, "z": z.tolist(), "rule": r, "Majorana": m, "never massive": lost, "hidden never massive": h, "U(1) left": u[0], "tops": {int(a): b for a, b in t.items()},
                        "odd": {k: int(odd[M.at[k]].sum()) for k in ("Q+", "~Q+", "u", "~u", "d", "~d", "L+", "Hu-", "e", "~e")}, "even neutral on": sum(len(v.kinds[i]) for i in v.i)}
        out.append({"factor": nm, "charged": n, "b": b, "counts": c, "best": best})
    return out


if __name__ == "__main__":
    o, t0, res = json.load(open(sys.argv[1]))[int(sys.argv[2])], time.time(), []
    P = model(o["tag"], o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
    for n, e in enumerate(json.load(open(sys.argv[3]))):
        g = e.get("models")
        if not g or g != "too many" and not any(m["Majorana"] > 1 for m in g):
            continue
        r = study(load(P, o, e), int(sys.argv[5]))
        res.append({"content": n} | {k: e[k] for k in ("l", "k", "kY", "Y", "hidden", "fractional", "extra Q u d e, Hu", "rule")} | {"factors": r})
        print(n, round(e["kY"], 3), e["hidden"], e["extra Q u d e, Hu"], "frac", e["fractional"], round(time.time() - t0), flush=True)
        for f in r:
            if f["counts"]["Majorana"]:
                print("    ", f["factor"], "charged", f["charged"], "b", f["b"], f["counts"], {k: v for k, v in f["best"].items() if k not in ("z", "q")}, flush=True)
        json.dump(res, open(sys.argv[4], "w"), separators=(",", ":"), default=lambda x: x.item() if hasattr(x, "item") else x)
