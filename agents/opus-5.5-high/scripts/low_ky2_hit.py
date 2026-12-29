# ruff: noqa: E501, E741
r"""The strings of the screen with k_Y < 1.5, a matter parity with D = 0, Majorana masses, no extra U(1) and every pair massive: cheap tests  (task low-ky-2, step 3)

For every such parity: hidden factors that can stay whole with the same properties; Yukawa and mu orders for every light H; orders of all pairs and forces (common size .56 and .32; scalars m_S, gauginos and higgsinos m_f); Majorana and Dirac orders; QQQL exchange; uude, QQQL, udd direct;
then one integer programme (low_ky_m39.programme): a set of fields with D = 0, no lonely cubic F term, up and down Yukawas of one family on, the other H pairs massive, and forces with the true sizes.
Run: python low_ky2_hit.py SCREEN.json OUT.json
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from low_ky2_base import exchange
from low_ky2_screen import dirac, shortest
from low_ky2_split import miss
from low_ky_m39 import programme, sized
from low_ky_orders import Light, orders
from low_ky_pass import left
from m33_orders import Terms
from sixth_lattices_final import confining
from sixth_lattices_parity import neutral_doublets, neutrinos
from sixth_lattices_tests import model
from sixth_susy_parity import Even, pairs, parities

CASES = ((3e3, 3e3), (1e5, 1e5), (1e7, 1e7), (1e9, 1e9), (1e10, 1e10), (1e8, 3e3), (1e9, 3e3), (1e10, 3e3), (1e10, 1e6))


def forces(kY, O):
    return {f"{ms:.0e}, {mf:.0e}": [miss(kY, O, ms, mf, f)[0] for f in (10., 3.)] for ms, mf in CASES}


def study(M, o, odd):
    a, kY = M.at, o["kY"]
    v = Even(M, odd, []).prepare()
    names = [f"{n}:{i}" for i, (n, _) in enumerate(M.al) if i not in (M.ic, M.iw)]
    r = {"b^2": shortest(M, odd), "Majorana": neutrinos(v, odd), "Dirac": dirac(v, odd), "U(1) left, on known matter": left(v), "pairs": [x[:4] for x in pairs(v, odd) + neutral_doublets(v, odd)], "keep": []}
    for k in range(1, len(names) + 1):
        for c in itertools.combinations(names, k):
            w = Even(M, odd, c)
            if len(w.p) and w.solvable():
                w.prepare()
                r["keep"].append([c, neutrinos(w, odd), float(sum(x[3] for x in pairs(w, odd) + neutral_doublets(w, odd))), left(w)[1], confining(w, c)])
    on = [int(f) for k in v.i for f in v.kinds[k]]
    T = Terms(Light(M), on, 3)
    f = lambda n, q=True: [int(i) for i in a[n][odd[a[n]] == q]]        # noqa: E731
    Hu, Hd = f("Hu-", False), f("L+", False)
    r["on"] = len(on)
    for n, (A, B, H) in {"up": ("Q+", "u", Hu), "down": ("Q-", "d", Hd), "lepton": ("L-", "e", Hd)}.items():
        r[n] = {h: [[T.least((x, y, h), lo=0) for y in f(B)] for x in f(A)] for h in H}
    r["mu"] = [[T.least((x, y)) for y in Hd] for x in Hu]
    N = f("N")
    r["L N H_u"] = {h: sorted(Counter(str(T.least((x, y, h), lo=0, singlet=True)) for x in f("L-") for y in N).items()) for h in Hu}
    r["N N"] = sorted(Counter(str(T.least((x, y))) for x, y in itertools.combinations_with_replacement(N, 2)).items())
    r["odd N"] = len(N)
    for nm, K in {"uude": ("u", "u", "d", "e"), "QQQL": ("Q+", "Q+", "Q+", "L-")}.items():
        r[nm] = dict(Counter(str(T.least(z, singlet=True)) for z in itertools.product(*[f(k) for k in K])))
    O = orders(M, odd, on)
    r["orders"] = {k: {str(j): n.count(j) for j in sorted(set(n))} for k, (_, _, n) in O.items() if n}
    r["miss factor 10, 3"] = forces(kY, O)
    r["exchange"] = exchange(M, odd, on)
    mon = lambda A, B, H, t: [q for x in A for y in B for h in H for z in T.coupled((x, y, h), lo=0, top=t).values() for q in z]   # noqa: E731
    r["sets"] = []
    for hu, hd in itertools.product(Hu, Hd):
        up, dn = mon(f("Q+"), f("u"), [hu], 2), mon(f("Q-"), f("d"), [hd], 2)
        if not up or not dn:
            continue
        need = {n: m for n, m in {"up": up, "down": dn}.items() if () not in m}
        rest = [h for h in Hu if h != hu]
        for h in rest:
            need[f"mu {h}"] = [q for y in Hd if y != hd for z in T.coupled((h, y), top=2).values() for q in z]
        if any(not m for m in need.values()):
            continue
        for sign, floor in ((-1, 2.), (-1, 1.), (-1, .05), (1, .05)):
            st, x = programme(M, on, need, sign, floor)
            if x:
                w = Even(M, odd, [])
                w.p, w.i = M.P[sorted(x)], slice(None)
                S = sized(M, odd, x, v)
                r["sets"].append({"H_u, H_d": [hu, hd], "least X": floor, "fields": len(x), "X": x, "U(1) left": left(w), "Majorana by charges": neutrinos(Even(M, odd, []).prepare(), odd), "exponents": {k: [round(t, 1) for t in n] for k, (_, _, n) in S.items() if n}, "miss factor 10, 3": forces(kY, S)})
                break
    return r


if __name__ == "__main__":
    out = []
    for o in json.load(open(sys.argv[1])):
        p = o.get("parity")
        if not isinstance(p, dict) or o["kY"] > 1.5 or not p["best"] or p["best"][0][1] or p["best"][0][2]:
            continue
        M = model("a4", o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
        _, X, Z = parities(M)
        seen, d = set(), {k: o[k] for k in ("V", "c", "w", "kY", "y", "hidden")} | {"models": []}
        for z in Z:
            odd = (X @ z % 2).astype(bool)
            k = tuple(odd[np.concatenate([M.at[q] for q in ("N", "Q+", "u", "d", "L+", "e", "Hu-")])].tolist())
            if k in seen:
                continue
            seen.add(k)
            v = Even(M, odd, [])
            if len(v.p) and v.solvable() and neutrinos(v.prepare(), odd) > 1:
                r = study(M, o, odd) | {"z": z.tolist()}
                d["models"].append(r)
                print(o["V"], flush=True)
                for a, b in r.items():
                    print("  ", a, ":", b, flush=True)
        out.append(d)
        json.dump(out, open(sys.argv[2], "w"), separators=(",", ":"), default=str)
