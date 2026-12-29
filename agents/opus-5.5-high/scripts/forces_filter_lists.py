# ruff: noqa: E501, E741
r"""Forces filter on the stored strings of sixth-shifts and sixth-lattices, fractional pairs included  (task forces-filter, step 3)

Every string with three families, k_Y at most 11/3.  One loop, no thresholds, error at most 0.5 in every 1/alpha, all extra pairs free between m_S and the string scale, one light Higgs pair.
Run: python FILE shifts OUT.json LABEL:SCAN.json ...        (LABEL = S1 for M30, S3 for M31; files of sixth_shifts_scan2.py)
     python FILE lattices OUT.json a2:SCAN.sol d4:... a5:...  (files of sixth_lattices_scan.cpp; needs sixth_lattices_*.py of that branch in the path)
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from forces_filter_rule import KIND, MS, X, feasible, index, largest

NAME = {("(3,2)", 1.): "Q", ("(3,1)", 4.): "u", ("(3,1)", -2.): "d", ("(1,2)", 3.): "H", ("(1,1)", 6.): "e"}
MIRROR = {"Q": ("(3,2)", 1), "~Q": ("(3,2)", -1), "3": ("(3,1)", 1), "3b": ("(3,1)", -1), "2": ("(1,2)", 1), "1": ("(1,1)", 1)}


def extra(N):
    """{(rep, 6 Y): extra pairs} from Counter {(species, 6 Y): fields}; the light Higgs pair is taken out."""
    out = Counter()
    side = {}
    for (k, y), n in N.items():
        rep, s = MIRROR[k]
        if rep in ("(1,2)", "(1,1)"):
            if y == 0:
                if rep == "(1,2)":
                    out[rep, 0.] += n / 2
                continue
            s = 1 if y > 0 else -1
            y = abs(y)
        else:
            y = s * y
        side.setdefault((rep, y + 0.), [0, 0])[s < 0] += n
    for k, v in side.items():
        out[k] += min(v)
    out["(1,2)", 3.] -= 1
    return {k: v for k, v in out.items() if v > 0}


def test(E, kY):
    """Forces of one content."""
    at = {}                                                             # all singlets are one direction (1, 0, 0)
    for k, v in E.items():
        y, w, c = index(*k)
        at[(y, w, c) if w or c else (1., 0, 0)] = at.get((y, w, c) if w or c else (1., 0, 0), 0) + (v if w or c else v * y)
    V, n = np.array(list(at)).reshape(-1, 3), list(at.values())
    r = {f"{ms:.0e}": X[feasible(V, n, kY, ms)[0]] for ms in MS}
    r = {k: [float(v.min()), float(v.max())] if len(v) else None for k, v in r.items()}
    if any(r.values()):
        r["largest m_S"] = float(largest(V, n, kY))
    return r


def short(E):
    return [int(E.get(k, 0)) for k in NAME], {f"{k[0]} {k[1]:g}": v for k, v in E.items() if k not in NAME}


def shifts(paths):
    for a in paths:
        lab, path = a.split(":")
        for r in json.load(open(path))["rows"]:
            for y in r["Y"]:
                if y["free"] or y["kY"] > 3.7:
                    continue
                N = {(k.split()[0], float(k.split()[1])): v for k, v in y["numbers"].items()}
                yield {"list": lab, "l": r["l"], "n": r["n"], "k": r["k"], "algebra": r["algebra"], "sign": r["sign"], "chirals": r["chirals"], "Y": y["Y"], "kY": y["kY"], "ranks": y["ranks"], "numbers": y["numbers"]}, N


def lattices(paths):
    from sixth_lattices_tests import NAMES, hidden, model, read
    from sixth_susy_scan import numbers
    for a in paths:
        tag, path = a.split(":")
        seen, last, geo = set(), None, None
        for r in read(path):
            s = (r["kY"], *(r[x] for x in NAMES))
            if r["loose"] or s in seen:
                continue
            seen.add(s)
            v = (r["V"], r["c"], r["w"])
            if v != last:
                last, geo = v, model(tag, r)
            else:
                geo.set(sum_y(geo.L, r["y"]))
            N = numbers(geo.P, geo.c, geo.w, geo.Y)
            yield {"list": tag, "V": r["V"], "c": r["c"], "w": r["w"], "y": r["y"].tolist(), "kY": r["kY"], "hidden": hidden(geo), "ranks": {k: [r[q], r[q + "1"]] for k, q in (("up", "up"), ("down", "down"), ("lepton", "lep"))}, **{k: r[k] for k in ("frac", "chirals")}}, N


def sum_y(L, y):
    import sixth_lattices_engine as Q
    Y, k = np.zeros(L.off[-1]), 0
    for i, t in enumerate(L.types):
        s = Q.E.comp(t)[1]
        Y[L.off[i]:L.off[i + 1]] = y[k:k + len(s)] @ s
        k += len(s)
    return Y


if __name__ == "__main__":
    t0, count, out, seen = time.time(), Counter(), [], set()
    assert list(NAME.values()) == ["Q", "u", "d", "H", "e"] and set(KIND) == set(NAME.values())
    for r, N in {"shifts": shifts, "lattices": lattices}[sys.argv[1]](sys.argv[3:]):
        E = extra(N)
        s = json.dumps([r["list"], round(r["kY"], 4), r.get("algebra", r.get("hidden")), r["chirals"], sorted((str(k), v) for k, v in N.items()), r["ranks"]])
        c = f"{r['list']} "
        if s in seen:
            continue
        seen.add(s)
        count[c + "strings"] += 1
        count[c + f"Q pairs {int(E.get(('(3,2)', 1.), 0))}"] += 1
        f = test(E, r["kY"])
        for k, v in f.items():
            count[c + f"forces at {k}"] += bool(v)
        count[c + "forces at 1e+09 and up mass"] += bool(f["1e+09"]) and r["ranks"]["up"][0] > 0
        if any(f.values()):
            a, b = short(E)
            out.append(r | {"extra [Q, u, d, H, e]": a, "fractional pairs": b, "forces": f})
        if count[c + "strings"] % 200 == 0:
            print(dict(count), round(time.time() - t0), "s", flush=True)
            json.dump({"count": dict(count), "rows": out}, open(sys.argv[2], "w"), default=int)
    json.dump({"count": dict(count), "rows": out}, open(sys.argv[2], "w"), default=int)
    print(dict(count), round(time.time() - t0), "s")
