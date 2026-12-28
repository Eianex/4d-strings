# ruff: noqa: E501
r"""Masses with part of the hidden group unbroken, counting the class of the order 3 symmetry AND the unbroken charges together (task relations-9; the mistake found in relations-8).

relations7_hidden.masses accepted for each pair a mass from W or from K and never subtracted the light pairs that come from K.  Here, for the rows nu_H = 0 of data/relations7_hidden.json:
  W: pairs whose classes add up to 3 and whose unbroken U(1) charges add up to 0.   K: what is left, sums 0 and 0.
The U(1)s are those that vanish on every field with a vev (exact, integer nullspace of the labels).  Unbroken nonabelian steps only forbid more, so the numbers of massive pairs are upper bounds.
Yukawas: for each kind, the largest number of families (class and charges) that couple to one H_u and one H_d with total class 3 and charge 0.
LIFTS (output of relations7_order9.py): the four contents of R9126, where relations7_left.py also joined W and K.
Run: python FILE DEFS CACHE LABELS [LIFTS]      (data/relations9_recheck.json)
"""

import ast
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import sympy as sp
from relations3_hidden import load
from relations3_order9 import HU, Content, D, E, L, Q, U, bar, flat
from relations4_light import NAME
from relations7_hidden import vev
from relations7_index import prepare

DATA = Path(__file__).resolve().parents[1] / "data"


def labels(c, on, x):
    """{field: (class, charges)} and the same for the eaten vectors, with the U(1)s that every field ON leaves unbroken."""
    ns = sp.Matrix(c.co[on][:, c.free].tolist()).nullspace()
    w = np.array([[int(a) for a in v * sp.ilcm(*[a.q for a in v])] for v in ns], dtype=np.int64).reshape(-1, len(c.free)).T

    def lab(u):
        cl = (u[:, c.free] @ x + 3 * c.s * u[:, c.tors[0]]) % 9
        return [(int(a), *map(int, b)) for a, b in zip(cl, u[:, c.free] @ w, strict=True)]
    return lab(c.co), lab(c.eco), w.shape[1]


def anti(z, t):
    return ((t - z[0]) % 9, *(-a for a in z[1:]))


def spectrum(c, x, on):
    lab, eat, n = labels(c, on, x)
    out = {}
    for k in c.kinds:
        if k == bar(k):
            m = Counter(lab[i] for i, t in enumerate(c.type) if t == k)
            out[str(k)] = {"no mass from W": {str(z): v - min(v, m[anti(z, 3)]) for z, v in m.items() if v > m[anti(z, 3)]}}
            continue
        a, b = (Counter(lab[i] for i, t in enumerate(c.type) if t == z) for z in (k, bar(k)))
        a.subtract(e for e, t in zip(eat, c.ety, strict=True) if t == k)
        b.subtract(e for e, t in zip(eat, c.ety, strict=True) if t == bar(k))
        la = {z: v - min(v, max(b[anti(z, 3)], 0)) for z, v in a.items() if v > max(b[anti(z, 3)], 0)}
        lb = {z: v - min(v, max(a[anti(z, 3)], 0)) for z, v in b.items() if v > max(a[anti(z, 3)], 0)}
        kk = sum(min(v, lb.get(anti(z, 0), 0)) for z, v in la.items())
        out[NAME.get(k, str(k))] = {"light": {str(z): v for z, v in la.items()}, "light partners": {str(z): v for z, v in lb.items()}, "pairs that K can join": kk, "partners with no mass at all": sum(lb.values()) - kk}
    return out, lab, n


def yukawas(c, lab, light):
    """Largest number of light Q, u, d, L, e families that couple, over H_u and H_d taken among the light doublets."""
    best = None
    doublets = {k: [z for z in {lab[i] for i, t in enumerate(c.type) if t == k}] for k in (L, HU)}
    lit = {k: Counter({ast.literal_eval(s): v for s, v in light[NAME[k]]["light"].items()}) for k in (Q, U, D, L, E)}

    def pairs(a, b, h):
        return sum(min(v, b[(3 - z[0] - h[0]) % 9, *(-p - q for p, q in zip(z[1:], h[1:], strict=True))]) for z, v in a.items())
    for hu, hd in itertools.product(doublets[HU], doublets[L]):
        v = pairs(lit[Q], lit[U], hu), pairs(lit[Q], lit[D], hd), pairs(lit[L], lit[E], hd)
        if best is None or (sum(min(3, a) for a in v), v) > best[0]:
            mu = [t for t in (0, 3) if all(p + q == 0 for p, q in zip(hu[1:], hd[1:], strict=True)) and (hu[0] + hd[0]) % 9 == t]
            best = (sum(min(3, a) for a in v), v), str(hu), str(hd), {(): "neither", (0,): "K", (3,): "W"}[tuple(mu)]
    return {"up, down, lepton families that couple": best[0][1], "Hu": best[1], "Hd": best[2], "mu allowed in": best[3]}


def order9(cs, lifts):
    res = {}
    for r in map(json.loads, open(lifts)):
        if r["key"] not in ("36ABA3070535", "55", "C14C91A0588D", "847A0ABC2637"):
            continue
        c = Content(cs[r["key"]])
        for z in r["kept"]:
            x = np.array(z["x"])
            cl = (c.co[:, c.free] @ x + 3 * c.s * c.co[:, c.tors[0]]) % 9
            f = flat(c, [i for i in c.neu if cl[i] == 0]) if z["mu from K"] else None
            if f:
                s, lab, n = spectrum(c, x, f[0])
                o = {"key": r["key"], "declared from K": z["from K"], "unbroken U(1)s": n, "partners with no mass at all": {k: v["partners with no mass at all"] for k, v in s.items() if v.get("partners with no mass at all")}} | {k: v for k, v in yukawas(c, lab, s).items() if k[0] == "u"}
                res[json.dumps(o, sort_keys=True)] = o
    return list(res.values())


def main(defs, cache, tmp, lifts=None):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    res, seen = [], set()
    for r in json.loads((DATA / "relations7_hidden.json").read_text())["nu_H = 0"]:
        c, x = Content(cs[r["key"]]), np.array(r["x"])
        ct = prepare(load(defs, r["key"], tmp))
        cl = (c.co[:, c.free] @ x + 3 * c.s * c.co[:, c.tors[0]]) % 9
        v = vev(ct, [i for i in c.neu if cl[i] == 0])
        on = [int(j) for j, y in zip(ct.neu, v, strict=True) if abs(y) > 0]
        s, lab, n = spectrum(c, x, on)
        o = {"key": r["key"], "declared light pairs": r["light pairs"], "dim H": r["dim H"], "unbroken U(1)s seen as charges": n, "kinds": s, "partners with no mass at all": sum(z.get("partners with no mass at all", 0) for z in s.values())} | yukawas(c, lab, s)
        k = json.dumps(o, sort_keys=True)
        if k not in seen:
            seen.add(k)
            res.append({"x": r["x"]} | o)
            print(json.dumps(o), flush=True)
    (DATA / "relations9_recheck.json").write_text(json.dumps({"note": __doc__, "rows": res, "order 9 (R9126)": order9(cs, lifts) if lifts else None}, indent=0))


if __name__ == "__main__":
    main(*sys.argv[1:])
