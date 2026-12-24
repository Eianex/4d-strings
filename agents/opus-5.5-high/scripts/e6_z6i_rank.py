"""Filters after the index for the Z6-I models without supersymmetry (task z6i-yukawa-orders):
tachyons in the twelve sectors, breaking to the Standard Model, hypercharge outside the hidden
groups, and the table of orders of e6_z6i_yukawa.py for each Higgs doublet.

`signature`  invariants of the massless states; models with the same one are taken as equal.
`judge`      the pass/fail rules of the report for one doublet (orders are lower bounds).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE LOG OUT [TOP] [TYPE]
LOG = lines of e6_z6i_odd.py scan, or `stored` for the 13 rows of data/e6_z6i_class.json.
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_odd as od
import e6_z6i_scan as sc
import e6_z6i_states as st
import e6_z6i_yukawa as yk
import numpy as np

FAMILY = "QudLe"


def roots_of(m):
    """Charges of the massless gauge bosons (not Cartan)."""
    r = m.s["q"][np.round(m.s["r"][:, 0]).astype(int) == 1]
    return np.unique(np.round(r, 7) + 0., axis=0)


def frames(m, roots):
    """Frames outside SU(5) with three net families: [(frame, sign of the family chirality)]."""
    q, n = sc.net_index(m.net)
    f = []
    x = m.h if m.even.any() else None
    if x is None:
        amb, eu = sc.Lattice(sc.space(m.row["case"]), np.zeros(14, int)).f_vectors()
    else:
        sp = sc.space(m.row["case"])
        lat = sc.Lattice(sp, np.round(m.row["m"] * m.even @ sp.co).astype(int), m.row["m"])
        amb, eu = lat.f_vectors()
    on = np.ones(len(amb), bool)
    for v in (m.h, m.delta):
        t = amb @ sc.G24 @ v
        on &= np.abs(t - np.round(t)) < 1e-4
    fr = sc.frames(roots, eu[on])
    if fr:
        fr = [w for w, k in zip(fr, sc.roots_in_span(roots, fr), strict=True) if k == 8]
    for w in fr:
        net, only = sc.is_exact(sc.reading(q, n, w))
        if only and len(set(net)) == 1 and abs(net[0]) == 3:
            f.append((w, int(np.sign(net[0]))))
    return f


def signature(m):
    s, c = m.s, Counter()
    r0 = np.round(2 * s["r"][:, 0]).astype(int)
    n2 = np.round((s["q"]**2).sum(1), 3)
    for a, k, r, x in zip(s["a"], s["k"], r0, n2, strict=True):
        c[min(int(a), 6 - int(a)) if a else 0, int(k), abs(int(r)), float(x)] += 1
    return tuple(sorted(c.items()))


def hidden_y(roots, w):
    """Part of Y^2 in the nonabelian factors without colour or weak force, and in that of colour."""
    a, b, r, f = w
    y = f - (4 * a + 2 * b) / 3 - r
    out = [0., 0.]
    for c in sc.components(roots):
        x = c[3]
        u, s, _ = np.linalg.svd(x.T, full_matrices=False)
        u = u[:, s > 1e-5]
        size = float(((y @ u)**2).sum() / (y @ y))
        colour = any(np.abs(x - z).max(1).min() < 1e-4 for z in (a, r))
        out[colour] += size
    return [round(x, 4) for x in out]


def judge(x):
    """Rules 1 to 4 for one doublet: (all, list of results)."""
    top, charm = x["up"][:2]
    qs = [i for i, v in enumerate(x["up by Q"]) if v == min(x["up by Q"])]
    b = min(x["down by Q"][i] for i in qs)
    t = [top <= 2, charm > top, top < min(b, x["down"][0]) < np.inf and b < np.inf and
         x["V_tb"] <= 0, top < x["lepton"][0] < np.inf]
    return bool(all(t)), [bool(y) for y in t]


def study(row, top=2, kind=1):
    """Dictionary with every filter of one model; frames with the same content are taken once."""
    known = set()
    m = st.Model(row)
    roots = roots_of(m)
    fr = frames(m, roots)
    out = {"group": " x ".join(f"{sc.label(*y[:2])}_{y[2]}" for y in sc.components(roots)),
           "tachyons": sum(m.tachyons().values()), "frames": []}
    s = m.s
    r0 = np.round(2 * s["r"][:, 0]).astype(int)
    out["fermions"], out["scalars"], out["vectors"] = (int((np.abs(r0) == i).sum()) for i in
                                                       (1, 0, 2))
    left = s["q"][r0 == 1]
    trace = left.sum(0)                                        # the anomalous U(1): the axion
    scal = {"all": Counter({tuple(x): 1 for x in s["q"][r0 == 0]})}
    axion = {"all": scal["all"] + Counter({tuple(trace): 1})}
    for w, sign in fr:
        o = yk.Orders(m, w, sign)
        if len(o.f["Q"]) - len(o.f["Qb"]) != 3:
            o = yk.Orders(m, w, -sign)
        assert len(o.f["Q"]) - len(o.f["Qb"]) == 3
        o.type = kind
        x = {"pairs": {k: len(o.f[k + "b"]) for k in FAMILY}, "Y in hidden, own factors":
             hidden_y(roots, w), "other": {k: len(o.f[k]) for k in ("T", "O", "X")},
             "higgs": len(o.b["Hu"]), "breaking": sc.breaking(scal, roots, w),
             "with the axion": sc.breaking(axion, roots, w)}
        x["Q sectors"] = sorted((min(int(s["a"][i]), 6 - int(s["a"][i])), int(s["k"][i]))
                                for i in o.f["Q"])
        if str(x) in known:
            continue
        known.add(str(x))
        x["breaks"] = x["with the axion"][1:] == (8, 4)
        if x["breaks"] and x["Y in hidden, own factors"][0] == 0:
            res, mass = yk.hierarchy(o, w[2], top)
            x["masses allowed"] = all(match_all(v, k) for k, v in mass.items())
            t = Counter()
            for y in res:
                ok, tests = judge(y)
                part, size = yk.coloured_partners(o, y["hu"], roots)
                y.pop("tables")
                key = (ok, *(tuple(y[k]) for k in ("up", "down", "lepton")), y["V_tb"],
                       tuple(sorted(zip(y["up by Q"], y["down by Q"], strict=True))),
                       any(p[0][:2] != (0, 0) for p in part), size, tuple(tests))
                t[key] += 1
            x["doublets"] = [{"number": v, "passes": k[0], "up": k[1], "down": k[2],
                              "lepton": k[3], "V_tb": k[4], "t, b by Q": k[5],
                              "coloured partners": k[6], "multiplet": k[7], "tests": k[8]}
                             for k, v in sorted(t.items(), key=lambda z: (not z[0][0], z[0][1:4]))]
            x["pass"] = x["masses allowed"] and any(d["passes"] for d in x["doublets"])
        out["frames"].append(x)
    return out


def match_all(cost, name):
    """The mass matrix of the extra pairs can have full rank at some order."""
    from scipy.optimize import linear_sum_assignment
    if 0 in cost.shape:
        return True
    i, j = linear_sum_assignment(cost)
    return bool(cost[i, j].max() < yk.NO)


def main(log, out, top=2, kind=1):
    if log == "stored":
        rows = json.loads(od.DATA.read_text())["(-1)^F e(p.delta), three families without tachyon"]
    else:
        rows = [json.loads(x) for x in open(log)]
    rows = [r for r in rows if not any(r["tachyons"])]
    seen, t0 = {}, time.time()
    for i, r in enumerate(rows):
        sig = signature(st.Model(r))
        if sig in seen:
            seen[sig]["rows"].append(i)
            continue
        x = seen[sig] = {"rows": [i], **study(r, top, kind), "row": r}
        assert x["frames"] and x["tachyons"] == 0
        for f in x["frames"]:
            print(i, x["group"], "pairs", f["pairs"], f["other"], "Y",
                  f["Y in hidden, own factors"], "breaks", f["breaks"],
                  f["breaking"], f["with the axion"],
                  "PASS" if f.get("pass") else "", round(time.time() - t0), "s", flush=True)
            for d in f.get("doublets", []):
                if d["passes"]:
                    print("     ", *(f"{k} {list(map(float, d[k]))}" for k in
                                     ("up", "down", "lepton")), d["number"], "x, multiplet",
                          d["multiplet"], "coloured partners", d["coloured partners"])
        with open(out, "w") as fo:
            json.dump(list(seen.values()), fo, default=float)
    print(len(rows), "rows,", len(seen), "signatures")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], *map(int, sys.argv[3:]))
