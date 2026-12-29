# ruff: noqa: E501, E741
r"""Which extra pairs do D = 0, the cubic F terms, one light top doublet and "no extra U(1)" force to be heavy, and how many can be heavy at all?  (task colour-24, step 1)

For every table of masses of a string + parity (strict F rule of colour24_test.py), over all sets of values: least number of pairs with a mass of at most 1 (2) large values, and the largest number with at most 2.
Run: python FILE OUT.json ROWS [seconds for one programme]
"""
import json
import sys
import time

from colour24_test import WINDOWS, Case, Programme, rows, solved


def numbers(C, limit):
    out = {}
    for j, (key, _, _, m, f) in enumerate(C.blocks):
        o = {"pairs": m * f}
        for d in (1, 2):
            if not any(e <= d for t in C.table[j].values() for e in t):
                o[f"least heavy, {d}"] = o[f"most heavy, {d}"] = 0
                continue
            P = Programme(C, 1e9, WINDOWS[0], True, orders=(1, 2) if d == 2 else (1,), forces=False, all_tables=True)
            s, st = solved(P, limit, total=3 * limit, cost={i: .001 for i in range(P.nN)} | dict.fromkeys(P.cover[j][d].values(), 1.))
            o[f"least heavy, {d}"] = st if s is None else round(rank(C, j, s, d) * f, 1)
            P = Programme(C, 1e9, WINDOWS[0], True, orders=(1, 2) if d == 2 else (1,), forces=False, all_tables=True)
            s, st = solved(P, limit, total=3 * limit, cost={i: .001 for i in range(P.nN)} | dict.fromkeys(P.fits[j][d].values(), -1.))
            o[f"most heavy, {d}"] = st if s is None else round(rank(C, j, s, d) * f, 1)
        out[f"{key[0]} {key[1]:g} {'odd' if key[2] else 'even'}"] = o
    return out


def rank(C, j, s, d):
    on = set(s["large"])
    _, A, B, _, _ = C.blocks[j]
    return C.v.match([[any(set(x) <= on for e, l in C.table[j].get((a, b), {}).items() if e <= d for x in l) for b in B] for a in A])


if __name__ == "__main__":
    R, t0, res = rows(), time.time(), []
    limit = float(sys.argv[3]) if len(sys.argv) > 3 else 15
    for k in (int(x) for x in sys.argv[2].split(",")):
        C = Case(*R[k])
        o = {"row": k, "V": C.r.get("V", [C.r.get("n"), C.r.get("k")]), "forced": numbers(C, limit)}
        res.append(o)
        print(k, o["V"], round(time.time() - t0), flush=True)
        for a, b in o["forced"].items():
            print("    ", a, list(b.values()), flush=True)
        json.dump(res, open(sys.argv[1], "w"))
