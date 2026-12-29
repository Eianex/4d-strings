# ruff: noqa: E501
r"""CORE-15, points 1 and 2: D = 0 for the whole gauge group and F = 0 at cubic order in M48 (row 292) and M49 (row 393) of core_families_h; order of the first up mass in M49  (R10980-R10999).

M49: the weak copies are joined only by fields (3, 3, 3) of the factors #1, #4, #6; nothing else neutral feels #4, and those fields give two vectors of #4.  D = 0 needs three (sum v v+ proportional to one), so they must vanish.
python core_level2_m48_m49.py SCAN.pkl"""
import json
import pickle
import sys

import numpy as np
from core_families import name, readings
from core_families_states import irreps, nice, sm_labels
from core_level2_orders import load, orders
from core_level2_scan import components
from core_level2_signs import Signed
from sixth_susy_engine import cubics

if __name__ == "__main__":
    rows = json.load(open("../data/core_families_h.json"))
    S, ch, M = load(rows[292])
    Z = Signed(S, M, cubics(ch))
    print("M48: E_root W =", Z.check())
    readings(S, levels=[(1, 1)])
    done = set()
    for *_, A, B, W in S.three:
        lab = sm_labels(M.P, A, B, W)
        r = irreps(lab)
        k = str(sorted(r.items()))
        if k in done or r.get((0, 1, 1, 1), 0) < 3:
            continue
        done.add(k)
        zero = [i for i, z in enumerate(lab) if z == (0, 0, 0, 0)]
        for cub in (False, True):
            z, V = Z.solve(zero, Z.singlets(A, B, zero), [], tries=6, T=M.P.sum(0), cubic=cub)
            print("  ", nice(r), "D and F" if cub else "D", f"{V / (np.abs(z)**2).sum()**2:.0e}", "broken, left", Z.broken(z), flush=True)
    d = next(r for r in pickle.load(open(sys.argv[1], "rb")) if r["n"] == 393)
    S, ch, M = load(d)
    Z = Signed(S, M, cubics(ch))
    A, B, W, g = [o for o in d["kinds"] if o["exact"]][6]["read"]
    lab = sm_labels(M.P, A, B, W)
    c, N = components(lab, g), [i for i, z in enumerate(lab) if z == (0, 0, 0, 0)]
    f = lambda i, *v: all(np.abs(S.fac[k] @ M.P[i]).max() > .5 for k in v)   # noqa: E731
    weak = [i for i in N if np.abs(M.P[i] @ B[0]) > .5]
    print("M49, reading of core-families", nice(irreps(lab)), [name(x) for x in S.fac])
    print("   neutral states that feel #4:", [i for i in N if f(i, 4)], "of them joiners of the weak copies:", weak, "all in (#1, #4, #6):", all(f(i, 1, 4, 6) for i in N if f(i, 4)))
    b = Z.singlets(A, B, N)
    for q in ([i for i in N if f(i, 4)], [i for i in N if f(i, 0, 5)]):
        print("   smallest D violation with total |v|^2 >= 1 on", len(q), "states:", [round(Z.solve(N, b, [q], tries=6, cubic=x)[1], 4) for x in (False, True)], "(D; D and F)")
    T, _ = orders(M, N, c["Q"], c["u"], c["H"])
    print("   least order of the up masses, all neutral values allowed:", T.tolist())
    print("   without the joiners of the weak copies:", orders(M, [i for i in N if i not in weak], c["Q"][:1], c["u"][:1], c["H"])[0].tolist())
