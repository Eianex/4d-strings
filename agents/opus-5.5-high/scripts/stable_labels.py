# ruff: noqa: E501
"""Names of field components that do not depend on the machine (task old-checks).

The name `m.h` (multiplet, component) of the stored sets counts components in the order in which a2cubed_rank_fields.py happens to list the hidden simple roots, and that order changes from
one machine to another.  The label used here is made of physical numbers only:
    k.l | 6 r_B | 72 P_R (part kept by the involution ; absolute value of the part it turns round) | gauge charge of the highest Standard Model weight, 22 whole numbers | #n
#n counts components with the same numbers (they are interchangeable for every selection rule).  The definitions file fixes the frame of the 22 numbers.

convert: a stored set written with old names is identified again.  Unknown: one component of today's list for each old name, inside the same block (sector, r_B, P_R) of the list, whose size
and place do not change.  Known: every stored product closes (charges, torsion, the stored m), D = 0 with the stored |v|^2, one component for each multiplet, the types.  An integer programme
finds the names; others look for a solution with another label on some vev, so `forced` means that no other label (component, or multiplet as a whole) fits the stored certificate.
Run: python FILE labels CACHE.jsonl OUT.jsonl            {key, labels}, for caches made since 27 Dec 2026 (field `labels`)
     python FILE convert CACHE.jsonl SETS.jsonl OUT.jsonl [KEY,...] [SECONDS]
"""

import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_array

ONE = (0, 0, 0, 0)


def labels(f):
    """One label for each component (multiplet, hidden weight) of a2cubed_rank_fields.Fields, in the order of the list."""
    out, seen = [], Counter()
    for m in f.mult:
        for h in range(m["hdim"]):
            q = tuple(int(x) for x in m["high"][h])
            o = m["odd"].get(q) or next(iter(m["odd"].values()))
            turned = tuple(abs(int(v)) for v in o[0][22:])
            s = "|".join((".".join(map(str, m["g"])), " ".join(map(str, m["rB"])), " ".join(map(str, m["PR"])) + ";" + " ".join(map(str, turned)), " ".join(map(str, q))))
            seen[s] += 1
            out.append(f"{s}|#{seen[s]}")
    return out


def block(x):
    return x.rsplit("|", 2)[0]


def old_names(s):
    """{old name: type it must have, or None}."""
    out = {n: ONE for n in s["names"]}
    out[s["H_u"]] = (0, 0, 1, 3)
    out[s["H_d"]] = (0, 0, 1, -3)
    for n in s["covectors"]:
        out[n] = (0, 0, 1, -3)
    for got in s["products"].values():
        for ids, p, _ in got:
            for n in (*ids, *p):
                out.setdefault(n, None)
    return out


def blocks(c):
    """{old multiplet: components of its block}: the list keeps the place and the size of the blocks (sector, r_B, P_R)."""
    of = {}
    for i in range(len(c["comp"])):
        of.setdefault(block(c["labels"][i]), []).append(i)
    return {m: of[block(c["labels"][i])] for i, (m, _) in enumerate(c["comp"])}


def convert(c, s, seconds=120):
    """({old name: component}, unique?) or (None, reason)."""
    names, bl = old_names(s), blocks(c)
    size, ty = Counter(m for m, _ in c["comp"]), [tuple(t) for t in c["type"]]
    var, at = [], {}
    for n, t in names.items():
        m = int(n.split(".")[0])
        if m not in bl:
            return None, f"multiplet {m} is not in the list"
        k = [i for i in bl[m] if t is None or ty[i] == t]
        if not k:
            return None, f"no component of the type of {n} in its block"
        at[n] = range(len(var), len(var) + len(k))
        var += [(n, i) for i in k]
    nv, rows, cols, vals, lo, hi = len(var), [], [], [], [], []

    def add(e, a, b):
        r = len(lo)
        for j, v in e.items():
            if v:
                rows.append(r)
                cols.append(j)
                vals.append(float(v))
        lo.append(a)
        hi.append(b)

    q, r6, co, div, w = np.array(c["q"]), np.array(c["r"]), np.array(c["co"]), c["div"], c["w"]
    tor, free = [k for k, d in enumerate(div) if d], nv
    for k in at.values():
        add(dict.fromkeys(k, 1), 1, 1)
    for i in range(len(ty)):  # different names, different components
        e = {j: 1 for j, (_, x) in enumerate(var) if x == i}
        if len(e) > 1:
            add(e, 0, 1)
    on = set(s["names"])
    for m in size:  # one vev for each multiplet
        e = {j: 1 for j, (n, x) in enumerate(var) if n in on and c["comp"][x][0] == m}
        if len(e) > 1:
            add(e, 0, 1)
    slack = []
    for got in s["products"].values():
        for ids, p, mm in got:
            f = Counter(ids) + Counter(p)
            js = [(j, k) for n, k in f.items() for j in at[n]]
            for a in range(q.shape[1]):
                add({j: k * int(q[var[j][1], a]) for j, k in js}, 0, 0)
            for a in range(3):  # -sum 6 r - 6 = 6 m
                t = -6 - 6 * int(mm[a])
                add({j: k * int(r6[var[j][1], a]) for j, k in js}, t, t)
            for a in tor:
                e = {j: k * int(co[var[j][1], a]) for j, k in js}
                e[free + len(slack)] = -int(div[a])
                slack.append(1)
                add(e, int(w[a]), int(w[a]))
    if s.get("|v|^2"):
        v2 = [Fr(x) for x in s["|v|^2"]]
        for a in range(q.shape[1]):
            t = -float(c["t"][a])
            sc = max(1.0, abs(t))
            add({j: float(v) * int(q[var[j][1], a]) / sc for n, v in zip(s["names"], v2, strict=True) for j in at[n]}, t / sc - 1e-5, t / sc + 1e-5)
    n = nv + len(slack)
    a = csr_array((vals, (rows, cols)), shape=(len(lo), n))
    bounds = Bounds(np.r_[np.zeros(nv), np.full(len(slack), -500)], np.r_[np.ones(nv), np.full(len(slack), 500)])

    def solve(cost, cons=()):
        return milp(cost, constraints=[LinearConstraint(a, lo, hi), *cons], integrality=np.ones(n), bounds=bounds, options={"time_limit": seconds})

    here = np.zeros(n)  # the names of today's list are kept where they fit
    for j, (o, x) in enumerate(var):
        here[j] = -float("{}.{}".format(*c["comp"][x]) == o)
    z = solve(here)
    if z.x is None:
        return None, "no assignment fits the stored certificate" if z.status == 2 else "time"
    got = {var[j][0]: var[j][1] for j in np.flatnonzero(z.x[:nv] > 0.5)}
    whole = {}
    for i, (m, _) in enumerate(c["comp"]):
        whole.setdefault(m, []).append(c["labels"][i].rsplit("|", 1)[0])
    note = {}
    # a reflection of the hidden group moves the components inside their multiplets and gives the same vacuum: the second question is asked of whole multiplets
    for what, lab in (("component", lambda i: c["labels"][i].rsplit("|", 1)[0]), ("multiplet", lambda i: tuple(sorted(whole[c["comp"][i][0]])))):
        mine, cost = Counter(lab(got[n]) for n in s["names"]), np.zeros(n)
        for j, (o, x) in enumerate(var):
            if o in on and lab(x) not in mine:
                cost[j] = -1
        y = solve(cost)
        note[f"vevs that could have another {what}"] = None if y.x is None else round(-y.fun)
        note[f"{what}s forced"] = y.status == 0 and y.fun > -0.5
    return got, note


def rename(c, s, got):
    """The set with today's names and the labels."""
    f = lambda n: "{}.{}".format(*c["comp"][got[n]])  # noqa: E731
    ls = [i for i, t in enumerate(c["type"]) if tuple(t) == (0, 0, 1, -3)]
    out = dict(s)
    out |= {"names": [f(n) for n in s["names"]], "H_u": f(s["H_u"]), "H_d": f(s["H_d"]), "covectors": {f(n): v for n, v in s["covectors"].items()}}
    out["products"] = {t: [[[f(x) for x in ids], {f(x): k for x, k in p.items()}, m] for ids, p, m in g] for t, g in s["products"].items()}
    out["labels"] = {"H_u": c["labels"][got[s["H_u"]]], "H_d": c["labels"][got[s["H_d"]]], "vevs": [c["labels"][got[n]] for n in s["names"]]}
    assert len(out["covectors"]) == len(ls)
    return out


def main(what, cache, *a):
    cs = {r["key"]: r for r in map(json.loads, open(cache, encoding="utf8"))}
    if what == "labels":
        with open(a[0], "w", encoding="utf8") as f:
            f.writelines(json.dumps({"key": k, "names": ["{}.{}".format(*x) for x in c["comp"]], "labels": c["labels"]}) + "\n" for k, c in cs.items())
        return
    sets, out, keys, seconds = a[0], a[1], a[2].split(",") if len(a) > 2 and a[2] else None, float(a[3]) if len(a) > 3 else 120
    for s in map(json.loads, open(sets, encoding="utf8")):
        if keys and s["key"] not in keys or s["key"] not in cs:
            continue
        t0 = time.time()
        got, note = convert(cs[s["key"]], s, seconds)
        moved = None if got is None else sum("{}.{}".format(*cs[s["key"]]["comp"][i]) != n for n, i in got.items())
        print(s["key"], note, "names that change", moved, "of", None if got is None else len(got), f"{time.time() - t0:.0f} s", flush=True)
        if got is not None:
            with open(out, "a", encoding="utf8", newline="\n") as f:
                f.write(json.dumps(rename(cs[s["key"]], s, got) | {"identified": note}) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
