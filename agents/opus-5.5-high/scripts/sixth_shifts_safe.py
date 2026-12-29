# ruff: noqa: E501, E741
r"""The strings of sixth_shifts_tests.py whose symmetry t of order 3 allows ranks (3, 3, 3) with every pair heavy in W and forbids QQQL and uude: D = 0, U(1)s left, vacuum and neutrino counts; then with one more gauge element of order 2 or 3  (task sixth-shifts, step 3)

Run: python FILE OUT.json TESTS.json ...   |   python FILE together OUT.json TESTS.json ...
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from sixth_shifts_pair import Pair, operators, price
from sixth_shifts_rclass import Classes
from sixth_shifts_tests import higgs, model, table

FOUR = ("udd", "QLd", "LLe", "LHu")


def row(P, y, hu, hd, F, l):
    n, op = P.neutral(y, hu, l), operators(F, l, hu, P.p)
    left = {c: v for c, v in n["L H_u class: (N that meet it, their partners)"].items()}
    c = [(int((r + hu[0]) % 3), int((x + hu[1]) % P.p)) for r in range(3) for x in range(P.p) for _ in range(int(l[0, r, x]))]
    # seesaw: L_i L_j H_u H_u has the charge of W
    S = Counter(c)
    nu = sum(min(v, S[(1 - a[0]) % 3, -a[1] % P.p]) for a, v in S.items())
    return {"g": np.array(y).tolist(), "p": P.p, "hu": hu, "hd": hd, "powers": price(F, l, hu, hd, P.p), "mu": {0: "K", 1: "W"}.get((hu[0] + hd[0]) % 3, "none") if (hu[1] + hd[1]) % P.p == 0 else "broken by g only", "ops": [k for k in op if op[k] and k != "mixing"], "mixing": op["mixing"], "seesaw": int(nu),
            "N without partner that meet L H_u": sum(max(0, v[0] - v[1]) for v in left.values()), "light N of class 0 that could meet L H_u": sum(max(0, v[1] - v[0]) for v in left.values()), **{k: n[k] for k in ("on", "extra U(1)", "hidden roots left", "unknowns - equations")}}


def together(M, most=60):
    """Every symmetry t with ranks (3, 3, 3) and all pairs heavy in W (one for each set of fields on, at most `most`), alone and with one gauge element g of order 2 or 3 that keeps both: Counter of the results."""
    C = Classes(M)
    T, _, _ = table(C, (3, 3, 3))
    c, seen, out = Counter(), {}, {}
    for zs in (v[1] for v in T.values()):
        for z in zs:
            on = tuple(sorted(int(i) for i in C.on(np.array(z))))
            seen.setdefault(on, z)
    c["sets of fields on"] = len(seen)
    for z in list(seen.values())[:most]:
        z = np.array(z)
        v = C.vacuum(z)
        if v is None or v[1] > 0:
            c["no D = 0" if v is None else "extra U(1)"] += 1
            continue
        c["D = 0, no extra U(1)"] += 1
        for p in (2, 3):
            P = Pair(C, z, p)
            try:
                r, _ = P.search()
            except RuntimeError:
                c["too many"] += 1
                continue
            for a in r:
                o = row(P, *a)
                if o["extra U(1)"] or not P.C.M.at["N"].size:
                    continue
                q = o["powers"]
                k = (tuple(o["ops"]), o["mu"], o["seesaw"], o["N without partner that meet L H_u"] > 0, o["unknowns - equations"] >= 0, o["mixing"], (q["exchange"], q["QQQL"], q["uude"]))
                c[k] += 1
                out.setdefault(k, {"z": z.tolist(), **o})
    return c, out


def study(M):
    C = Classes(M)
    T, _, _ = table(C, (3, 3, 3))
    out = []
    for k, (m, zs) in T.items():
        if {"QQQL", "uude"} & set(k[2]):
            continue
        c, seen = Counter(), set()
        for z in zs:
            z = np.array(z)
            v = C.vacuum(z)
            c["classes"] += 1
            if v is None:
                c["no D = 0"] += 1
                continue
            c["D = 0"] += 1
            c["extra U(1)"] += v[1] > 0
            on = tuple(sorted(int(i) for i in C.on(z)))
            if on in seen or len(seen) > 5:
                continue
            seen.add(on)
            e = {"pattern": [k[0], k[1], list(k[2]), k[3], k[4]], "z": z.tolist(), "extra U(1)": v[1], "with g": []}
            for p in (2, 3):
                P = Pair(C, z, p)
                try:
                    r, _ = P.search()
                except RuntimeError as x:
                    e["with g"].append(str(x))
                    continue
                R = {}
                for a in r:
                    o = row(P, *a)
                    R.setdefault(json.dumps({q: w for q, w in o.items() if q != "g"}, sort_keys=True), o)
                e["with g"] += sorted(R.values(), key=lambda o: (len(o["ops"]), -o["unknowns - equations"]))[:30]
            out.append(e)
        out.append({"pattern": [k[0], k[1], list(k[2]), k[3], k[4]], "z in all": m, "tally": dict(c)})
    return out


if __name__ == "__main__" and sys.argv[1] == "together":
    res, t0 = [], time.time()
    for path in sys.argv[3:]:
        for o in json.load(open(path))["rows"]:
            if not o.get("full"):
                continue
            c, out = together(model(o["parent"], o, o))
            print("==", o["parent"], o["n"], o["k"], o["kY"], o["algebra"], [o[x] for x in ("mirror Q", "extra u", "extra d", "extra e", "Higgs")], "ranks", [o["ranks"][x][0] for x in ("up", "down", "lepton")], "conf", o["confining"], {k: v for k, v in c.items() if isinstance(k, str)}, round(time.time() - t0), flush=True)
            for k in sorted(out, key=lambda k: (len(k[0]), -k[2]))[:7]:
                print("    ops", ",".join(k[0]) or "none", "| mu", k[1], "| seesaw", k[2], "| N like quarks", k[3], "| unknowns >= equations", k[4], "| mixing", k[5], "| k of exchange, QQQL, uude", k[6], "| k of neutrinos", out[k]["powers"]["neutrino"], "|", c[k], flush=True)
            res.append({x: o[x] for x in ("parent", "l", "n", "k", "kY", "Y", "algebra", "chirals", "numbers", "ranks", "confining", "mirror Q", "extra u", "extra d", "extra e", "Higgs")} | {"together": sorted(out.values(), key=lambda a: (len(a["ops"]), -a["seesaw"]))[:12], "count": {str(k): v for k, v in c.items()}})
            json.dump(res, open(sys.argv[2], "w"), default=int)
elif __name__ == "__main__":
    res, t0 = [], time.time()
    for path in sys.argv[2:]:
        for o in json.load(open(path))["rows"]:
            if not any(not {"QQQL", "uude"} & set(k[0][2]) for k in o.get("full", [])):
                continue
            M = model(o["parent"], o, o)
            s = study(M)
            res.append({x: o[x] for x in ("parent", "l", "n", "k", "kY", "Y", "algebra", "chirals", "numbers", "ranks", "confining", "mirror Q", "extra u", "extra d", "extra e", "Higgs")} | {"classes": s})
            print("==", o["parent"], o["n"], o["k"], o["kY"], o["algebra"], [o[x] for x in ("mirror Q", "extra u", "extra d", "extra e", "Higgs")], "ranks", [o["ranks"][x][0] for x in ("up", "down", "lepton")], "conf", o["confining"], round(time.time() - t0), flush=True)
            for e in s:
                if "tally" in e:
                    print("  tally", e["pattern"], e["tally"])
                else:
                    print("  t", e["pattern"], "U(1)", e["extra U(1)"])
                    for a in e["with g"][:8]:
                        print("     ", a if isinstance(a, str) else {q: a[q] for q in a if q not in ("g",)})
            json.dump(res, open(sys.argv[1], "w"), default=int)
    assert higgs
