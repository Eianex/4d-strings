# ruff: noqa: E501, E741
r"""Exact orders of the dangerous couplings and of the masses in the finalists  (task sixth-lattices, step 3)

All even neutral fields of the chosen matter parity that D = 0 allows are on, so an order printed here is the LEAST number of neutral values of any vacuum with that parity: exact momentum rule (left charge, right momentum with picture changes, H-momentum), size not computed.
Run: python FILE a2|d4|a5 PARITY.json OUT.json STRING MODEL [STRING MODEL ...]
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from sixth_lattices_parity import charge_rules, leftover
from sixth_lattices_reason import kind
from sixth_lattices_tests import hidden, model
from sixth_susy_look import cubic_ranks
from sixth_susy_orders import exact
from sixth_susy_parity import Even, parities
from sixth_susy_proton import Operators
from sixth_susy_signs import Cocycle, invariance
from sixth_susy_test import anomalies


def confining(v, names):
    """For every confining factor: 3 C, index T of all its matter, index of the matter that never gets a mass with the group kept, b = 3 C - T."""
    M, out = v.M, {}
    for z in names:
        n, i = z.split(":")
        s = M.al[int(i)][1]
        r = len(s)
        c = {"A": r + 1, "D": 2 * r - 2, "E": {6: 12, 7: 18, 8: 30}.get(r)}[n[0]]
        q = M.P @ np.linalg.pinv(s) @ s
        w = (q * q).sum(1) / (2 * r)
        I = np.flatnonzero(w > 1e-6)
        T = np.array([[v.ok(M.P[a] + M.P[b]) for b in I] for a in I], bool)
        left = w[I].sum() * (1 - v.match(T) / len(I)) if len(I) else 0.
        out[z] = {"3C": 3 * c, "T": round(float(w.sum()), 2), "T never massive": round(float(left), 2), "b then": round(float(3 * c - left), 2)}
    return out


def study(tag, o, m):
    M = model(tag, o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
    _, X, _ = parities(M)
    odd = (X @ np.array(m["z"]) % 2).astype(bool)
    C = Cocycle(M)
    v = Even(M, odd, o["confining"]).prepare()
    on = [i for k in v.i for i in v.kinds[k]]
    s, a = kind(M), M.at
    print(o["V"], "k_Y", round(o["kY"], 4), "hidden", hidden(M), "confining", o["confining"], "on", len(on), "in", len(v.i), "kinds; U(1) left", leftover(v, o["confining"]))
    inv = invariance(M, C, 6)
    print("  anomalies of Y", f"{anomalies(M):.0e}", "gauge identities", inv[1], "violation", inv[0])
    for n in ("Q+", "u", "d", "e", "L+", "Hu-", "~Q+", "~u", "~d", "~e"):
        print("  ", n, "odd", dict(Counter(map(str, s[a[n]][odd[a[n]]]))), "even", dict(Counter(map(str, s[a[n]][~odd[a[n]]]))))
    c = cubic_ranks(M, odd, C)
    out = {"V": list(map(int, o["V"])), "c": o["c"], "w": o["w"], "kY": o["kY"], "y": o["y"], "z": m["z"], "hidden": hidden(M), "confining": o["confining"], "cubic": {k: [int(i) for i in x] for k, x in c.items()}, "pairs": m["pairs"], "forces": m["forces"], "even doublets": m["even doublets"], "neutrinos": m["neutrinos"], "leftover": m["leftover"], "rules": charge_rules(v, odd)}
    out["groups"] = confining(v, [f"{n}:{i}" for i, (n, _) in enumerate(M.al) if i not in (M.ic, M.iw)])
    print("   hidden factors", out["groups"])
    print("   cubic ranks", c)
    O = Operators(M, odd, on, 3)
    p = lambda k, q=True: a[k][odd[a[k]] == q]                         # noqa: E731
    ops = {"up": (p("Q+"), p("u"), p("Hu-", False)), "down": (p("Q-"), p("d"), p("L+", False)), "lepton": (p("e"), p("L-"), p("L+", False)), "mu": (p("Hu-", False), p("L+", False)),
           "u u d e": (p("u"), p("u"), p("d"), p("e")), "Q Q Q L": (p("Q+"), p("Q+"), p("Q+"), p("L-")), "u e ~d": (p("u"), p("e"), p("~d", False)), "Q Q ~d": (p("Q+"), p("Q+"), p("~d", False)), "Q L d": (p("Q+"), p("L-"), p("d", False)), "u d d(even)": (p("u"), p("d"), p("d", False)),
           "~d d even": (p("~d", False), p("d", False)), "~d d odd": (p("~d"), p("d"))}
    res = {}
    for nm, K in ops.items():
        if any(not len(k) for k in K):
            res[nm] = "no fields"
            continue
        t = O.table(*K)
        res[nm] = {"terms by number of values": dict(sorted(Counter(t.values()).items())), "combinations": int(np.prod([len(k) for k in K]))}
        if not t:                                                        # beyond three values: integer programme on at most 45 different combinations
            seen = {}
            for f in itertools.product(*K):
                seen.setdefault(tuple(sorted(tuple(np.round(72 * np.r_[M.P[i] @ O.out, M.k[i], M.h[i]]).astype(int).tolist()) for i in f)), f)
            best, tried = None, 0
            for f in list(seen.values())[:: max(1, len(seen) // 40)][:45]:
                tried += 1
                x = exact(O.O, f, 14 if best is None else best, O.out)
                best = x if best is None or (x is not None and x < best) else best
            res[nm] |= {"least by integer programme (up to 14)": best, "different combinations": len(seen), "tried": tried}
        print("  ", nm, res[nm], flush=True)
    out["orders"] = res
    return out


if __name__ == "__main__":
    D, res = json.load(open(sys.argv[2])), []
    x = list(map(int, sys.argv[4:]))
    for i, j in zip(x[::2], x[1::2], strict=True):
        g = [m for m in D[i]["models"] if not m["never massive"] and m["forces"]["range"]]
        g.sort(key=lambda m: (m["cubic"]["up"][0] != 1, m["cubic"]["down"][0] + m["cubic"]["lepton"][0], -m["on"]))
        res.append(study(sys.argv[1], D[i], g[j]))
        json.dump(res, open(sys.argv[3], "w"))
