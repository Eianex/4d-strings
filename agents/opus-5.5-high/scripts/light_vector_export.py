# ruff: noqa: E501, E741
"""Best sets of the task light-vector with everything a second program needs. Run: python MODEL WIDE.json OUT.json KEEP LOW FILE...

FILE: JSON lists of {"H", "chi", "N", "S"} from light_vector_dive.py. The sets are sorted by the least one-loop miss and KEEP of them are added to OUT.
LOW: copies whose mass needs v_R, as d=1 (one d pair at v_R eps^1), or "no"."""

import json
import os
import sys

import a2cubed_check_models as cm
import light_vector_forces as lf
import light_vector_lib as lv
import numpy as np
from light_vector_orders import Orders, steps

TY = {"q^c": ("u", "d"), "u": ("u",), "d": ("d",), "l^c": ("e",), "e": ("e",), "L": ("L",), "Phi": ("L",), "Q": ("Q",)}


def tt(x):
    return tuple(tt(y) for y in x) if isinstance(x, list) else x


def comp(M, c):
    m = M.f.mult[c[0]]
    return {"id": list(c), "sector (theta, phi)": [int(v) for v in m["g"]], "432 P_L": [int(v) for v in m["high"][c[1]]], "6 charge": [int(v) for v in M.q[c]]}


def main(name, wide, out, keep, low, *files):
    low = [] if low == "no" else [(t, int(k)) for t, k in (w.split("=") for w in low.split(","))]
    M = lv.LR(lv.load(name, wide))
    B, res, seen = M.blocks(), [], set()
    for fn in files:
        with open(fn, encoding="utf8") as fo:
            rows = json.load(fo)
        for r in rows:
            S = tt(r["S"])
            if S in seen:
                continue
            seen.add(S)
            x = M.flat(S)
            if x is None or M.left(S) != M.goal:
                continue
            h, chi, N = tt(r["H"]), tt(r["chi"]), tt(r["N"])
            v = np.sqrt(np.array([float(t) for t in x]))
            O = Orders(M, S, 5)
            d = {n: steps(O.matrices(O.block(a, b, n == "Phi"), (len(a), len(b)), 0.3 * v / v.max())) for n, (a, b) in B.items()}
            full = {n: min(len(a), len(b)) for n, (a, b) in B.items()}
            full["Phi" if M.r(h) else "L"] -= 1  # the light Higgs pair
            full["l^c"] -= 1  # chi and chi'
            p = [(t, k) for n, ks in d.items() for k in ks for t in TY[n]]
            miss = {n: full[n] - len(d[n]) for n in d}
            res.append((lf.fit(p, "e", low), S, x, h, chi, N, d, miss))
    res.sort(key=lambda t: (sum(t[7].values()), t[0][0]))
    sets = []
    for f, S, x, h, chi, N, d, miss in res[: int(keep)]:
        Np = M.partner(chi)
        y1 = M.covector(S, [M.q[h] + M.q[c] for c in M.of(lv.L)], [N, Np])
        y2 = M.covector(S, [M.q[chi] + M.q[c] for c in M.of(lv.E, M.r(chi))])
        sets.append({
            "forces": dict(zip(("miss", "1/alpha_st", "eps", "v_R GeV", "tuned", "superpartners GeV"), f, strict=True)),
            "order of each massive pair (powers of eps)": d, "pairs at v_R eps^k": low,
            "pairs without a mass up to order 5 from these vevs (besides chi chi' and the light Higgs pair)": miss,
            "H_u": comp(M, h), "partner of H_u": comp(M, M.partner(h)) if M.r(h) else None,
            "chi' (e-type component)": comp(M, chi), "N' (its neutral partner)": comp(M, Np), "N (other small vev, neutral member of its doublet)": comp(M, N),
            "vevs": [{**comp(M, c), "|v|^2 (exact, units of the FI term below)": str(t)} for c, t in zip(S, x, strict=True)],
            "y1 (forbids H_u L v^n; >= 0 on vevs, N, N')": y1, "y2 (forbids chi' l^c v^n; >= 0 on vevs)": y2})
        print(name, f, d, miss, "y1", y1 is not None, "y2", y2 is not None, len(S), "vevs", flush=True)
    data = {}
    if os.path.exists(out):
        with open(out, encoding="utf8") as fo:
            data = json.load(fo)
    old = data.get(name, {}).get("sets", [])
    data[name] = {
        "conventions": "id = [multiplet, hidden component] in the order of a2cubed_rank_fields.Fields; 432 P_L in the lattice basis of the model definition; "
                       "6 charge = integer charges at independent Cartan directions, D = 0 reads sum |v|^2 (6 charge) = - (trace); "
                       "masses min(M_s, g_st 1.22e18 GeV eps^k), M_s = 5.27e17 GeV g_st; vevs as flat directions are only fixed by D = 0",
        "trace": [int(v) for v in M.t],
        "components of the blocks": {n: [[list(c) for c in a], [list(c) for c in b]] for n, (a, b) in B.items()},
        "sets": old + sets}
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(data, fo, ensure_ascii=False, separators=(",", ":"))
        fo.write("\n")
    print(round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    lv.guard()
    main(*sys.argv[1:])
