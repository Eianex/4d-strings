# ruff: noqa: E501
r"""Can a content keep its hidden SU(3) of level 1 unbroken in a vacuum with the order-3 class of W?  Whole numbers only (task hidden-su3, question 1).

At level 1 the massless fields are only 1, 3 and 3bar of SU(3), so "neutral under SU(3)" = zero Dynkin labels.  For every stored character of pattern {Q} (relations3_order9: every D word except "none"):
 Z      neutral fields of class 0 and singlets of the SU(3)
 D      sum |v|^2 q = -trace on Z: linear programme, anomalous charge included.  If impossible, a Farkas vector y: q.y >= 0 on Z and (-trace).y < 0 (checked in fractions by `farkas`)
 P      the largest part of Z that D = 0 lets be on; charges left unbroken by P besides the two Cartans of SU(3)
 F      fields X (singlets) whose equation has some product of vevs of P, at any degree; unknowns = |P| - broken generators; identities of the roots of class t
 light  what stays without mass from W at every degree, class by class in the lattice of P: Standard Model pairs, and the triplets of SU(3) with or without Standard Model charge
Run: python FILE LABELDIR CACHE.jsonl FOUND.jsonl OUT.json KEY,KEY [LIGHT_PAIRS] [yukawas]
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction

import numpy as np
from generic_count_lib import Model, reduce
from generic_count_sets import Count
from relations3_hidden import dterms
from relations4_minors import BIG, Degrees, study
from scipy.optimize import linprog


def su3(ct):
    """Dynkin labels of every component under the hidden SU(3), and the position of its Cartans in m.c.hidden."""
    c, at = ct.m.c, 0
    for f in c.d["factors"]:
        n = len(f["simple"])
        if n == 2:
            return c.hidden[:, at : at + 2]
        at += n
    raise ValueError("no SU(3)")


def farkas(q, d0):
    """Integer y with q.y >= 0 on every row and d0.y < 0, or None; exact when q and d0 are whole numbers."""
    k = q.shape[1]
    s = linprog(np.zeros(k), A_ub=np.r_[-q, d0[None]], b_ub=np.r_[np.zeros(len(q)), -1], bounds=[(None, None)] * k, method="highs")
    if s.status:
        return None
    for den in (1, 2, 3, 6, 12, 60, 360, 5040, 10**5, 10**7):
        y = [Fraction(float(v)).limit_denominator(den) for v in s.x]
        if all(sum(int(a) * b for a, b in zip(r, y, strict=True)) >= 0 for r in q) and sum(int(a) * b for a, b in zip(d0, y, strict=True)) < 0:
            return [str(v) for v in y]
    return "float only"


def certificate(ct, s):
    """Whole-number charge combination with every field of S >= 0 and the trace of the wrong sign: no D = 0."""
    q, tr = ct.m.c.q[ct.neu[s]], np.array(ct.m.c.d["trace"], float)
    k = next(k for k in (1, 2, 3, 6, 12) if np.abs(tr * k - np.rint(tr * k)).max() < 1e-6)
    return farkas(np.array(q, np.int64) * k, -np.rint(tr * k).astype(np.int64))


def light(ct, on, lab):
    """Massless rest at every degree, counted class by class with the lattice of the fields ON (indices): {type: number}, with 3 for SU(3) triplets."""
    m, b = ct.m, ct.m.lattice(on)
    red = lambda v: reduce(b, v)  # noqa: E731
    free = Counter()
    n = defaultdict(Counter)
    for j, t in enumerate(m.type):
        if t != "1" or lab[j].any():
            n[red(m.x[j])][t] += 1
    gold = defaultdict(Counter)
    for t, rows in ct.gold.items():
        for r in rows:
            gold[red(r)][t] += 1
    from e62f_set_rules import bar
    cls = {}
    for k, v in n.items():
        for t, c in v.items():
            cls[k, t] = c - gold[k][t]
    out = {}
    for (k, t), c in cls.items():
        w = red(m.t - np.array(k))
        o = (w, "1" if t == "1" else bar(t))
        r = max(c, 0) - min(max(c, 0), max(cls.get(o, 0), 0))
        if r:
            out[k, t] = r
            free[t] += r
    return free, out


def triplets(ct, on, cl, lab):
    """Pairs (3, 3bar) left by `light`, by the class of their sum: 0 (mass from K), -t, anything else; and fields left alone."""
    b, m = ct.m.lattice(on), ct.m
    red = lambda v: tuple(reduce(b, v))  # noqa: E731
    up, dn = Counter(), Counter()
    for (k, t), n in cl.items():
        w = {tuple(lab[j].tolist()) for j, z in enumerate(m.type) if z == t and lab[j].any() and red(m.x[j]) == tuple(k)}
        if (1, 0) in w:
            up[k, t] += n
        if (0, 1) in w:
            dn[k, t] += n
    from e62f_set_rules import bar
    low = {}                                                                 # the weight conjugate to (0, 1) in 3 is (0, -1): compare the highest weight of 3 with the lowest of 3bar through the roots of SU(3), of class (weights) only
    out = Counter()
    rt = [np.array(r["row"]) for r in m.roots if not any(r["sm"])]
    for (k, t), n in up.items():
        for (q, u), z in dn.items():
            if u != (t if t == "1" else bar(t)):
                continue
            for name, goal in (("0", 0 * m.t), ("-t", -m.t)):
                s = np.array(k) + np.array(q)
                if any(red(s - r - goal) == red(0 * m.t) for r in [0 * m.t, *rt]):
                    low.setdefault(name, []).append((k, t, q, u, min(n, z)))
    for name in ("0", "-t"):
        for k, t, q, u, _ in low.get(name, []):
            n = min(up[k, t], dn[q, u])
            up[k, t] -= n
            dn[q, u] -= n
            out[name] += n * sm_dim(t)
    out["other"] = sum(up.values()) + sum(dn.values())
    return dict(out)


def sm_dim(t):
    return {"1": 1, "L": 2, "H": 2, "e": 1, "eb": 1, "Q": 6, "Qb": 6}.get(t, 3)


def families(ct, on, x):
    """Least number of vevs of the three Yukawa eigenvalues of every kind (None: the matrix has not rank three at any degree)."""
    r, m = CO[ct.m.d["key"]] if ct.m.d["key"] in CO else CO["now"], ct.m
    co, div = np.array(r["co"]), r["div"]
    fr, to = [i for i, d in enumerate(div) if not d], next(i for i, d in enumerate(div) if d)
    v = (co[:, fr] @ np.array(x["x"]) + 3 * pow(r["w"][to], -1, 3) * co[:, to]) % 9
    k = x["classes Q u d L e Hu Hd"]
    ud = [[i for i, t in enumerate(m.type) if t == h and v[i] == q % 9] for h, q in (("H", k[5]), ("L", k[6]))]
    e = study(m, on, *ud)
    return {z: e[z]["eigenvalues"] for z in ("up", "down", "lepton")} | {"pairs with mass from W, vevs": e["masses by kind"]}


def every(ct, p, singles):
    """{field: least degree of its equation} for the singlets X whose F has a product of vevs of P; neutral fields of class t."""
    g = Degrees(ct.m, p)
    d = {j: g(j) for j in singles}
    return {j: int(v) + 1 for j, v in d.items() if v < BIG}, g.late


def main(labels, found, out, keys, light_pair='{"Q": 1}', yuk=""):
    res = []
    for f in map(json.loads, open(found)):
        if f["key"] not in keys.split(","):
            continue
        ct = Count(Model(f"{labels}/L_{f['key']}.pkl"))
        m, lab, neu = ct.m, su3(ct), [int(j) for j in ct.neu]
        sing = [i for i, j in enumerate(neu) if not lab[j].any()]
        seen = {}
        for x in f["found"]:
            if x["from K"] == json.loads(light_pair) and x["mu from K"]:
                # class 0 fields of the character: positions in the label file are those of the cache
                z = tuple(classes(ct, x, f["key"])[0])
                s = [i for i in z if i in set(sing)]
                seen.setdefault(ct.canon(s), []).append((s, x))
        print(f["key"], "characters", sum(map(len, seen.values())), "different singlet sets", len(seen), "| singlets of SU(3)", len(sing), "of", len(neu), flush=True)
        for n, (s, x) in enumerate(sorted((v[0] for v in seen.values()), key=lambda v: -len(v[0]))):
            r = {"key": f["key"], "set": n, "characters": len(seen[ct.canon(s)]), "x": x["x"], "class 0 singlets": len(s)}
            p = ct.cone(s) if s else None
            if p is None:
                r |= {"D = 0": False, "certificate": certificate(ct, s)}
            else:
                on = [neu[i] for i in p]
                d = dterms(ct, list(p))
                cl0, clt = classes(ct, x, f["key"])
                deg, late = every(ct, on, [neu[i] for i in clt if i in set(sing)])
                q = ct.dq[p]
                full = int(np.linalg.matrix_rank(ct.dq, 1e-8))
                e = ident(ct, on, list(deg))
                fr, cl = light(ct, on, lab)
                r |= {"D = 0": True, "on": [m.c.name[j] for j in on], "D with hidden roots": float(f"{d[0]:.1g}"), "charges broken": int(np.linalg.matrix_rank(q, 1e-8)), "of (SU(3) apart)": full - 2, **e, "undecided": late,
                      "degrees": sorted(deg.values()), "light": dict(fr), "SU(3) pairs without mass from W: sum 0, sum -t, other": triplets(ct, on, cl, lab), "families": families(ct, on, x) if yuk else None}
            res.append(r)
            print({k: v for k, v in r.items() if k not in ("x", "on", "key")}, flush=True)
            json.dump(res, open(out, "w"), indent=0)


CO = {}


def classes(ct, x, key):
    """(positions in ct.neu of class 0, of class t) of a stored character (values mod 9, W = 3)."""
    if key not in CO:
        for r in map(json.loads, open(CO["cache"])):
            CO[r["key"]] = r
    r = CO["now"] = CO[key]
    assert [tuple(c) for c in r["comp"]] == ct.m.c.comp
    co, div, neu = np.array(r["co"]), r["div"], [int(j) for j in ct.neu]
    fr, to = [i for i, d in enumerate(div) if not d], next(i for i, d in enumerate(div) if d)
    v = (co[neu][:, fr] @ np.array(x["x"]) + 3 * pow(r["w"][to], -1, 3) * co[neu][:, to]) % 9
    return np.flatnonzero(v == 0).tolist(), np.flatnonzero(v == 3).tolist()


def ident(ct, on, eqs):
    """Unknowns, equations and identities with every hidden generator (as relations4_count.count)."""
    neu = [int(j) for j in ct.neu]
    at = {j: k for k, j in enumerate(neu)}
    rng = np.random.default_rng(0)
    v = np.zeros(len(neu), complex)
    v[[at[j] for j in on]] = rng.normal(size=len(on)) + 1j * rng.normal(size=len(on))
    ins, inx = np.isin(neu, on), np.isin(neu, eqs)
    if not hasattr(ct, "steps"):
        ct.steps = [e for _, e in ct.generators()]
    zero, t, leak = [w for w in (q * v for q in ct.dq.T) if np.abs(w).max() > 1e-9], [], 0
    for e in ct.steps:
        w = e @ v
        if np.abs(w[ins]).max(initial=0) > 1e-9:
            zero.append(w * ins)
        if np.abs(w[inx]).max(initial=0) > 1e-9:
            t.append(w * inx)
        leak += int(np.abs(w).max(initial=0) > 1e-9)
    r = lambda z: int(np.linalg.matrix_rank(np.array(z), 1e-8)) if z else 0  # noqa: E731
    return {"vevs": len(on), "unknowns": len(on) - r(zero), "F": len(eqs), "identities": r(t), "margin": len(on) - r(zero) - len(eqs) + r(t), "broken roots": leak}


if __name__ == "__main__":
    CO["cache"] = sys.argv[2]
    main(sys.argv[1], *sys.argv[3:])
