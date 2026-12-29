# ruff: noqa: E501, E741
r"""The strings with k_Y = 3/2, two Majorana neutrinos and one heavy up quark: light Higgs fields, the U(1) that D = 0 leaves, charge rules  (task one-heavy-lowky, step 3)

For every different model (parity) of the listed rows of the screen: least values in front of Q u H_u, Q d H_d, L e H_d, mu (all H), full charge rules (to all orders), charges of the unbroken U(1) on every field, and the even neutral fields charged under it.
Run: python one_heavy_look.py TAG SCREEN.json OUT.json V1 [V2 ...]      (V: labels joined by commas)
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from low_ky2_split import miss
from low_ky_orders import Light, orders
from m33_orders import Terms
from sixth_lattices_parity import charge_rules
from sixth_lattices_tests import model
from sixth_susy_parity import Even, parities

FIRST = np.log(1 / (.317 * (4 * np.pi / 24)**.5)) / np.log(.56)                         # R10641: the first value of a mass has no factor 0.317 g; masses are powers of .56 in miss()
CASES = ((3e3, 3e3), (1e7, 1e7), (1e9, 1e9), (1e9, 3e3), (1e10, 3e3), (1e12, 3e3))


def unbroken(v):
    """Orthonormal directions of the U(1)s that no field that is on breaks, Y taken out."""
    M, on = v.M, v.p[v.i]
    s = np.linalg.svd(np.vstack([M.P, M.g]), full_matrices=False)
    B = s[2][s[1] > 1e-6]
    free = [r for r in M.g if np.abs(on @ r).max() < 1e-6]
    s = np.linalg.svd(np.vstack([M.c, M.w, M.Y[None], on, *([np.array(free)] if free else [])]) @ B.T)
    return s[2][int((s[1] > 1e-6).sum()):] @ B


def study(M, kY, odd):
    v, a = Even(M, odd, []).prepare(), M.at
    on = [int(f) for q in v.i for f in v.kinds[q]]
    T = Terms(Light(M), on, 3)
    f = lambda n, q=True: [int(i) for i in a[n][odd[a[n]] == q]]        # noqa: E731
    Hu, Hd = f("Hu-", False), f("L+", False)
    tab = lambda A, B, h: [[T.least((x, y, h), lo=0) for y in B] for x in A]    # noqa: E731
    r = {"on": len(on), "Q": f("Q+"), "u": f("u"), "d": f("d"), "L": f("L-"), "e": f("e"), "N odd": len(f("N"))}
    r["up"] = {h: tab(f("Q+"), f("u"), h) for h in Hu}
    r["down"] = {h: tab(f("Q-"), f("d"), h) for h in Hd}
    r["lepton"] = {h: tab(f("L-"), f("e"), h) for h in Hd}
    r["mu"] = {h: [T.least((h, y)) for y in Hd] for h in Hu}
    r["rules, all orders"] = charge_rules(v, odd)
    O = orders(M, odd, on)
    r["pairs"] = {k: {str(j): n.count(j) for j in sorted(set(n))} for k, (_, _, n) in O.items() if n}
    O = {k: (nm, y, [j + FIRST if 0 < j < 99 else j for j in n]) for k, (nm, y, n) in O.items()}
    r["miss factor 10, 3"] = {f"{ms:.0e}, {mf:.0e}": [miss(kY, O, ms, mf, z)[0] for z in (10., 3.)] for ms, mf in CASES}
    K = unbroken(v)
    r["unbroken U(1)s besides Y"] = len(K)
    for n, k in enumerate(K):
        q = M.P @ k
        w = [abs(x) for x in q if abs(x) > 1e-5]
        q = q / min(w) if w else q
        r[f"U(1) {n}"] = {f"{s} {'odd' if o else 'even'}": dict(Counter(np.round(q[f(s, o)], 2).tolist())) for s, o in itertools.product(("Q+", "u", "d", "L-", "e", "Hu-", "L+", "N"), (True, False)) if f(s, o)} | {"trace": round(float(q.sum()), 3)}
    return r


if __name__ == "__main__":
    want, out = [tuple(map(int, x.split(","))) for x in sys.argv[4:]], []
    for o in json.load(open(sys.argv[2])):
        if tuple(o["V"]) not in want or not o["models"]:
            continue
        M = model(sys.argv[1], o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
        _, X, _ = parities(M)
        seen = set()
        for m in o["models"]:
            k = json.dumps([m["families"], m["on"]])
            if k in seen:
                continue
            seen.add(k)
            r = {"V": o["V"], "w": o["w"], "kY": o["kY"], "y": o["y"], "c": o["c"], "z": m["z"], "same exponents": sum(json.dumps([x["families"], x["on"]]) == k for x in o["models"])} | study(M, o["kY"], (X @ np.array(m["z"]) % 2).astype(bool))
            out.append(r)
            for a, b in r.items():
                print("  ", a, ":", b, flush=True)
            print()
            json.dump(out, open(sys.argv[3], "w"), separators=(",", ":"))
