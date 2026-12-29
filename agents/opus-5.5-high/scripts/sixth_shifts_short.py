# ruff: noqa: E501, E741
r"""Short list: every string of sixth_shifts_tests.py with a symmetry t (ranks (3, 3, 3), all pairs heavy in W) where no exchange of a light d breaks the proton (udd or QLd absent), with the orders of QQQL and uude between light classes, D = 0, neutrinos, mu and the hidden group  (task sixth-shifts, steps 2 and 3)

Hidden group: simple factors of the string with their chiral matter and b = sum T(R) - 3 C_2 (T = 1/2 for a fundamental of SU(N)), and the roots that no neutral field of class 0 breaks.
Run: python FILE OUT.json TESTS.json ...
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from nosusy_z3_class import algebra
from sixth_shifts_orders import least, lists
from sixth_shifts_pair import Pair
from sixth_shifts_rclass import Classes
from sixth_shifts_safe import row
from sixth_shifts_tests import higgs, model, table

COX = {"E6": 12, "E7": 18, "E8": 30}


def dual_coxeter(n):
    return COX.get(n) or (int(n[1:]) + 1 if n[0] == "A" else 2 * int(n[1:]) - 2)


def hidden(M):
    """[(name, number of charged chirals, b)]; T(R) = sum over the weights of (p.alpha)^2 / 4 for one long root alpha."""
    out = []
    for n, s in M.al:
        if np.abs(s @ np.vstack([M.c, M.w]).T).max() > 1e-6:
            continue
        T = float(((M.P @ s[0])**2).sum() / 4)
        out.append((n, int((np.abs(M.P @ s.T).max(1) > 1e-6).sum()), round(T - 3 * dual_coxeter(n), 3)))
    return out


def study(M, most=12):
    C = Classes(M)
    T, _, _ = table(C, (3, 3, 3))
    G, out, tally = lists(M), [], Counter()
    for k, (_, zs) in T.items():
        ops = set(k[2])
        if {"udd", "QLd"} <= ops:
            continue
        seen = set()
        for z in zs:
            z = np.array(z)
            tally["classes"] += 1
            v = C.vacuum(z)
            if v is None or v[1]:
                tally["no D = 0" if v is None else "extra U(1)"] += 1
                continue
            on = tuple(sorted(int(i) for i in C.on(z)))
            if on in seen or len(seen) >= most:
                continue
            seen.add(on)
            F = {x: C.light(z[None], x)[0] for x in C.sp}
            r = lambda I, z=z: C.res(z[None], I)[0]                       # noqa: E731
            for hu, hd, l in higgs(F["L"]):
                ok = {**{x: F[x] > 0 for x in "Qude"}, "L": l > 0}
                o = {x: least(M, [g[ok[s][r(g)]] for g, s in zip(G[x], x, strict=True)], v[0], 14) for x in ("udd", "QLd", "uude", "QQQL")}
                if o["udd"][0] is not None and o["QLd"][0] is not None:
                    continue
                P = Pair(C, z, 2)
                e = row(P, np.zeros(C.r, int), (hu, 0), (hd, 0), {x: np.stack([F[x], 0 * F[x]], -1)[None] for x in F}, np.stack([l, 0 * l], -1)[None])
                if [w for w in e["powers"]["up"] + e["powers"]["down"] + e["powers"]["lepton"] if w]:
                    continue
                left = v[2]
                out.append({"z": z.tolist(), "hu": hu, "hd": hd, "mu": e["mu"], "ops": e["ops"], "orders": o, "powers": e["powers"], "seesaw": e["seesaw"], "mixing": e["mixing"], "N like quarks": e["N without partner that meet L H_u"], "unknowns - equations": e["unknowns - equations"], "on": len(v[0]),
                            "hidden left": "+".join(n for n, _ in algebra(left)) if len(left) else "none"})
    return out, dict(tally)


if __name__ == "__main__":
    res, t0 = [], time.time()
    for path in sys.argv[2:]:
        for o in json.load(open(path))["rows"]:
            M = model(o["parent"], o, o)
            h = hidden(M)
            good = [k for k in o.get("full", []) if not {"udd", "QLd"} <= set(k[0][2])]
            out, tally = study(M) if good else ([], {})
            res.append({x: o[x] for x in ("parent", "l", "n", "k", "kY", "Y", "algebra", "chirals", "numbers", "ranks", "confining", "mirror Q", "extra u", "extra d", "extra e", "Higgs", "sign")} | {"full": bool(o.get("full")), "hidden": h, "tally": tally, "classes": out})
            print("==" if out else "--", o["parent"], o["n"], o["k"], o["kY"], o["algebra"], [o[x] for x in ("mirror Q", "extra u", "extra d", "extra e", "Higgs")], "ranks", [o["ranks"][x][0] for x in ("up", "down", "lepton")], "conf", o["confining"], "hidden", h, "full" if o.get("full") else "no (3,3,3)", tally, round(time.time() - t0), flush=True)
            c = {}
            for a in out:
                c.setdefault(json.dumps({x: a[x] for x in ("ops", "mu", "orders", "seesaw", "N like quarks", "unknowns - equations", "hidden left", "mixing")}), []).append(a)
            for k, v in sorted(c.items(), key=lambda t: -t[1][0]["seesaw"])[:5]:
                print("      ", k, "x", len(v), "neutrino k", v[0]["powers"]["neutrino"], flush=True)
            json.dump(res, open(sys.argv[1], "w"), default=int)
