# ruff: noqa: E501, E741
r"""Charge tests of the strings found by sixth_shifts_scan2.py, no vacuum solved  (task sixth-shifts, steps 2 and 3)

Order: hypercharge with three complete families | k_Y <= 11/3 | a mirror Q and a Higgs pair | charges whole or confinable | exactly one heavy up at first order |
       symmetry t of order 3 that turns W (sixth_shifts_rclass.py): all extra pairs heavy in W, ranks (3, 3, 3); then neutrinos, QQQL and uude, D = 0, U(1)s left.
Run: python FILE OUT.json PARENT:SCAN.json ...
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from sixth_shifts_engine import Shifted
from sixth_shifts_rclass import W, Classes, rank3
from sixth_shifts_scan import BASE, L, SModel
from sixth_susy_vacuum import centre


def signature(r, y):
    return (y["kY"], r["algebra"], r["chirals"], json.dumps(y["numbers"], sort_keys=True), json.dumps(y.get("ranks")))


def model(lab, r, y):
    d = BASE[lab]
    S = Shifted(L, d["V"], np.array(r["l"]) / r["n"], r["n"], r["k"])
    M0 = SModel(Shifted(L, d["V"]), d["c"], d["w"], d["Y"])
    m = SModel(S)
    from sixth_shifts_scan2 import same
    return SModel(S, same(m.al, M0.c), same(m.al, M0.w), y["Y"])


def table(C, need=(0, 0, 0), cap=60_000_000):
    """Every set of light classes with all pairs heavy in W: {pattern: (number of z, one z)}."""
    Z, K, count = C.search((0, 0, 0), True, cap)                           # ranks are cut below: with mu in W the class of H_d is not among the light L
    out = {}
    if not len(Z):
        return out, count, K
    F = np.hstack([C.light(Z, k) for k in ("Q", "u", "d", "L", "e")])
    _, ix, n = np.unique(F, axis=0, return_index=True, return_counts=True)
    for i, m in zip(ix, n, strict=True):
        G = {k: C.light(Z[i][None], k)[0] for k in C.sp}
        for hu, hd, l in higgs(G["L"]):
            rk = tuple(int(rank3(A[None], B[None], np.array([h]))[0]) for A, B, h in ((G["Q"], G["u"], hu), (G["Q"], G["d"], hd), (l, G["e"], hd)))
            if any(a < b for a, b in zip(rk, need, strict=True)):
                continue
            a = (W - 2 * hu) % 3
            nu = int(sum(min(l[r], l[(a - r) % 3]) for r in range(3)))
            o = C.ops(G, l, hu)
            key = (rk, nu, tuple(k for k in o if o[k]), int(G["Q"].max()) > 1, {0: "K", 1: "W"}.get((hu + hd) % 3, "none"))
            e = out.setdefault(key, [0, []])
            e[0] += int(m)
            e[1].append(Z[i].tolist())
    return out, count, K


def higgs(Lw):
    """[(class of H_u, class of H_d, classes of the three light L)]."""
    out = []
    if Lw.min() < 0:
        hu = int((W - Lw.argmin()) % 3)
        for hd in range(3):
            if Lw[hd] > 0:
                l = np.maximum(Lw, 0)
                l[hd] -= 1
                out.append((hu, hd, l))
    else:
        out = [(hu, (W - hu) % 3, Lw) for hu in range(3)]
    return out


def study(M, cap=60_000_000):
    C = Classes(M)
    out = {"free directions": len(C.K0), "exotic kinds": len(C.exo)}
    try:
        T, count, K = table(C, cap=cap)
    except RuntimeError as x:
        return out | {"too many": str(x)}
    out["count"], out["left"] = count, len(K)
    f = lambda k: list(k[:1]) + [k[1], list(k[2]), k[3], k[4]]            # noqa: E731
    full = {k: v for k, v in T.items() if k[0] == (3, 3, 3)}
    out["full"] = [[f(k), v[0]] for k, v in sorted(full.items(), key=lambda t: -t[0][1])]
    out["best sum"] = max((sum(k[0]) + k[1] for k in T), default=0)
    out["best"] = [[f(k), v[0]] for k, v in sorted(T.items(), key=lambda t: -(sum(t[0][0]) + t[0][1]))[:6]]
    safe = {k: v for k, v in T.items() if not {"QQQL", "uude"} & set(k[2])}
    out["proton safe"] = [[f(k), v[0]] for k, v in sorted(safe.items(), key=lambda t: -(sum(t[0][0]) + t[0][1]))[:4]]
    pick = sorted(full.items(), key=lambda t: (-(t[0][1] >= 2), len({"QQQL", "uude"} & set(t[0][2])), -t[0][1]))[:4]
    out["checked"] = []
    for k, v in pick:
        for z in v[1][:4]:
            r = C.report(np.array(z))
            out["checked"].append([f(k), z, {x: r.get(x) for x in ("D = 0", "extra U(1)", "exotics left", "hidden roots left", "N by class, not eaten")}])
    return out


if __name__ == "__main__":
    res, seen, funnel, t0 = [], set(), Counter(), time.time()
    for a in sys.argv[2:]:
        lab, path = a.split(":")
        for r in json.load(open(path))["rows"]:
            for y in r["Y"]:
                if y["free"]:
                    funnel["free hypercharge, not studied"] += 1
                    continue
                s = signature(r, y)
                if s in seen:
                    continue
                seen.add(s)
                funnel["1 three complete families"] += 1
                if y["kY"] > 3.7:
                    continue
                funnel["2 k_Y at most 11/3"] += 1
                if not (y["mirror Q"] and y["Higgs"]):
                    continue
                funnel["3 mirror Q and Higgs"] += 1
                M = model(lab, r, y)
                H = centre(M) if y["fractional"] else [([], 0)]
                if not H:
                    continue
                funnel["4 charges whole or confinable"] += 1
                rk = [y["ranks"][x][0] for x in ("up", "down", "lepton")]
                if rk[0] == 0:
                    continue
                funnel["5 some up at first order"] += 1
                funnel["5b exactly one up"] += rk[0] == 1
                o = {"parent": lab, **{x: r[x] for x in ("l", "n", "k", "algebra", "chirals", "anomalous", "sign")}, **y, "confining": H[0][0], **study(M)}
                res.append(o)
                funnel["6 (3,3,3) with all pairs in W"] += bool(o.get("full"))
                print(lab, r["n"], y["kY"], r["algebra"], "extra Q u d e H", [y[x] for x in ("mirror Q", "extra u", "extra d", "extra e", "Higgs")], "ranks", rk, "conf", H[0][0], "| free", o["free directions"], o.get("too many", ""), "| full", o.get("full", [])[:3], "| sum", o.get("best sum"), "| safe", o.get("proton safe", [])[:1], "|", [c[2] for c in o.get("checked", [])][:1], round(time.time() - t0), flush=True)
                json.dump({"funnel": dict(funnel), "rows": res}, open(sys.argv[1], "w"))
    print(dict(funnel))
