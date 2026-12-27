# ruff: noqa: E501
"""The sum Phi = sum_F c_F [F], c_F = (A2 + A1 - 8/3 A3) / 2, in the exact label group of each content (mu-nogo).

Phi vanishes on every U(1) if Green-Schwarz holds at levels (2, 2, 10/3). In the whole label group G0 (sectors, H-momentum, right
momentum), with c = sum of c_F over the heavy pairs: [H_u] + [H_d] = Phi - c W modulo the vevs, once the down and lepton matrices
have rank 3 and all pairs weigh. mu is then allowed by every exact symmetry if Phi = (c + 1) W. `kappa`: coefficient of the
H-momentum part n of a covector in m + w = kappa.n + (depths).
Run: python FILE DEFINITIONS.json CHECK.jsonl|KEYS OUT.jsonl [ROWS]     KEYS: definitions made with `wide` (order, torsion in the model)
     python FILE wide A2CUBED_WIDE.json DEFINITIONS_OUT.json
"""

import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np

INDEX3 = {(0, 0): (1, 0), (1, 0): (3, 1), (0, 1): (3, 1), (1, 1): (8, 6), (2, 0): (6, 5), (0, 2): (6, 5)}  # dimension, 2 T
INDEX2 = {0: (1, 0), 1: (2, 1), 2: (3, 4), 3: (4, 10)}


def coefficient(t):
    d3, t3 = INDEX3[t[:2]]
    d2, t2 = INDEX2[t[2]]
    a3, a2, a1 = d2 * t3, d3 * t2, Fr(2 * d3 * d2 * t[3] ** 2, 36)
    c = (a2 + a1 - Fr(8, 3) * a3) / 2
    assert c.denominator == 1, (t, c)
    return int(c)


def study(f, g):
    c = [coefficient(t) for t in g.type]
    perp = np.array([f.mult[i]["perp"][h] for i, h in g.comp]).astype(object)
    rb = np.array([f.mult[i]["rB"] for i, _ in g.comp]).astype(object)
    free = [int(v) for v in np.array(c, object) @ perp]
    phi = np.array(c, object) @ g.co
    n, eat = Counter(g.type), Counter(g.eat_type)
    heavy, cpair = {}, Fr(0)
    for t in n:
        b = ps.bar(t)
        if t == ps.ONE:
            continue
        if t == b:
            k = Fr(n[t] - eat[t], 2)
        elif b in ps.FAM or (t not in ps.FAM and t < b):
            continue
        else:
            k = Fr(min(n[t], n[b]) - eat[t] - (t in (ps.L, ps.HU)))
        heavy[str(t)] = int(2 * k) if t == b else int(k)
        cpair += k * coefficient(t)  # n real fields: 2 sum = n W, that is n / 2 pairs
    assert cpair.denominator == 1
    k = int(cpair)
    d = [int(v) % m if m else int(v) for v, m in zip(phi - (k + 1) * g.w, g.div, strict=True)]
    kappa = [str(Fr(int(v), 6) + k + 1) for v in np.array(c, object) @ rb]
    # the subgroup of all neutral fields: is the difference inside it anyway?
    inside = member([[int(x) for x in g.co[i]] for i in g.s], d, g.div)
    return {"heavy pairs (single fields for real types)": heavy, "eaten": len(g.eaten), "c": k, "divisors": [int(x) for x in g.div], "W": [int(x) for x in g.w],
            "Phi on the U(1)s is zero": not any(free), "Phi - (c+1) W": d, "zero": not any(d), "inside the group of all vevs": inside, "kappa": kappa}  # fmt: skip


def member(rows, v, div):
    n = len(v)
    rel = [[m if i == j else 0 for j in range(n)] for i, m in enumerate(div) if m]
    base = ps.echelon(rows + rel)
    v = list(v)
    for b in base:
        j = next(i for i, x in enumerate(b) if x)
        q, r = divmod(v[j], b[j])
        if r:
            return False
        v = [x - q * y for x, y in zip(v, b, strict=True)]
    return not any(v)


def main(defs, check, out, which=""):
    if check == "KEYS":
        ms = json.load(open(defs, encoding="utf8"))["models"]
        known = {i: (*m["engine (order of planes, torsion)"], m["key"]) for i, m in enumerate(ms)}
    else:
        known = {r: (*v[:2], r) for r, v in ps.rows(check).items()}
    done = {json.loads(x)["content"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    for r in [int(x) if x.isdigit() else next(i for i, v in known.items() if v[2] == x) for x in which.split(",")] if which else sorted(known):
        o, t, name = known[r]
        if name in done:
            continue
        t0 = time.time()
        try:
            f = rf.load(defs, r, o, t)
            for m in f.mult:
                del m["odd"]
            res = {"content": name, **study(f, ps.Group(f))}
        except (AssertionError, KeyError) as e:
            res = {"content": name, "error": repr(e)[:200]}
        with open(out, "a", encoding="utf8") as h:
            h.write(json.dumps(res) + "\n")
        print(json.dumps(res), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
        f = None


def wide(path, out):
    d = json.load(open(path, encoding="utf8"))
    ok = [m for m in d["models"] if all(m["passes [P<=18, F3, F4, F5]"])]
    with open(out, "w", encoding="utf8") as h:
        json.dump({"cases": {k: v | {"432 chi": [0] * 22} for k, v in d["cases"].items()}, "models": ok}, h)
    print(len(ok), "models")


if __name__ == "__main__":
    wide(*sys.argv[2:]) if sys.argv[1] == "wide" else main(*sys.argv[1:])
