# ruff: noqa: E501
"""Zeros of the terms of degree >= 5 of the class-18 table of B565D9970A05 by the two cheap rules, and the table without them (task b565-descent, step 1).

`control`  the picture rule on the 520 exact quartics of data/b565_top_rule_quartic.json: its zeros must be exact zeros.
`zeros`    every term of the table (W and the tensors of masses, Yukawas, proton, neutrinos) of total degree >= 5, by degree: zero or two twist fields with the picture rule
           (e16b_couplings_zeros.Closure), four with the level sums (twist_phase_zeros.Levels). Time caps: SECONDS in all, 60 s a term. Lower bound on the zeros.
`apply`    the table without the terms found zero. The hidden-invariant combinations of W are computed again by the potential on the monomials that stay.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE control FIELDS.pkl | python FILE zeros TABLE.pkl FIELDS.pkl OUT.json SECONDS [KMAX] | python FILE apply TABLE.pkl ZEROS.json OUT.pkl
"""

import json
import pickle
import signal
import sys
import time
from collections import Counter

import numpy as np

LEGS = {"M": 2, "y": 3, "A": 3, "B": 3, "F": 4, "R": 4, "W": 0}


def amplitude(fields):
    """(amplitude without the four oscillator states, {field number: index in it}, numbers of the oscillator states)."""
    import higher_couplings_amplitude as h

    with open(fields, "rb") as f:
        d = pickle.load(f)
    g = np.array(d["gram"]) / 432**2
    lev = [1 - 0.25 - float(np.array(f[1]) @ g @ np.array(f[1])) / 2 if f[0][0] % 2 else 0.0 for f in d["f"]]
    osc = {i for i, x in enumerate(lev) if x > 0.4}
    keep = [i for i in range(len(d["f"])) if i not in osc]
    new = {i: k for k, i in enumerate(keep)}
    sub = {**d, "f": [d["f"][i] for i in keep], "terms": {n: [tuple(new[i] for i in t) for t in v if not osc & set(t)] for n, v in d["terms"].items()}}
    return h.Amplitude(sub), {int(d["number"][i]): new[i] for i in keep}, {int(d["number"][i]) for i in osc}


def rows(d):
    """(row of the table, tensor, total degree, field numbers) for every row."""
    import b565_top_rule_walk as tw
    import b565_walk as bk

    v = bk.ce.pr.Vac(d["key"])
    c, ids, n, out = v.ru, d["ids"], d["n"], []
    for t, name in enumerate(d["names"]):
        lg = tw.legs_of(d, c, name)
        for k in np.flatnonzero(d["ten"] == t):
            q = [int(ids[a]) for a in d["pos"][k] if a < n]
            e = np.unravel_index(d["ent"][k], d["shape"][name]) if lg else ()
            q = tuple(sorted([*q, *(int(z[i]) for z, i in zip(lg, e, strict=True))]))
            out.append((int(k), name, len(q), q))
    return out


class Late(Exception):
    pass


def _late(*_):
    raise Late


def control(fields):
    import e16b_couplings_zeros as ez

    amp, at, osc = amplitude(fields)
    cl, stat = ez.Closure(amp), Counter()
    q = json.loads(open(__file__.replace("scripts/b565_descent_zeros.py", "data/b565_top_rule_quartic.json"), encoding="utf8").read())
    for t, z in q["lambda"]:
        r = cl.zero(tuple(sorted(at[i] for i in t)))
        stat[sum(amp.al.tw[at[i]] for i in t), "rule: zero" if r else "rule: not zero", "exact zero" if z == 0 else "exact non-zero"] += 1
    print("picture rule against the exact quartics (twist fields, rule, exact):", sorted(stat.items()), flush=True)


def zeros(table, fields, out, seconds=1500, kmax=10):
    import e16b_couplings_zeros as ez
    import twist_phase as tp
    import twist_phase_zeros as tz

    with open(table, "rb") as h:
        d = pickle.load(h)
    amp, at, osc = amplitude(fields)
    cl, lev = ez.Closure(amp), tz.Levels(tp.Form(amp), cut=10.0, most=60)
    todo = sorted((r for r in rows(d) if 5 <= r[2] <= int(kmax)), key=lambda r: (r[2], r[1] != "W"))
    known, stat, t0, last = {}, Counter(), time.time(), 0
    signal.signal(signal.SIGALRM, _late)
    for _, name, deg, q in todo:
        if q not in known:
            if osc & set(q):
                known[q] = "oscillator state"
            elif time.time() - t0 > float(seconds):
                known[q] = "not tried"
            else:
                ids = tuple(sorted(at[i] for i in q))
                nt = sum(amp.al.tw[i] for i in ids)
                signal.alarm(60)
                try:
                    if nt <= 2:
                        known[q] = "zero" if cl.zero(ids) else "not zero by the rule"
                    elif nt == 4:
                        known[q] = "zero" if lev.zero(ids)[0] else "not zero by the rule"
                    else:
                        known[q] = "six twist fields"
                except Late:
                    known[q] = "over 60 s"
                except AssertionError:
                    known[q] = "rule fails"
                signal.alarm(0)
                last = max(last, deg)
        nt = sum(amp.al.tw[at[i]] for i in q if i in at)
        stat["W" if name == "W" else "tensors", deg, nt, known[q]] += 1
    res = {"note": "Rows of the table (index in TABLE.pkl) found zero by the picture rule (0 or 2 twist fields) or the level sums (4). Lower bound.", "table": table, "seconds": round(time.time() - t0), "largest degree reached": last,
           "zero rows": [k for k, _, _, q in todo if known[q] == "zero"], "zero monomials": [list(q) for q, z in known.items() if z == "zero"],
           "counts (W or tensors, degree, twist fields, result)": [[*a, b] for a, b in sorted(stat.items())]}
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(res, separators=(",", ":")) + "\n")
    for a, b in sorted(stat.items()):
        print(*a, b, flush=True)
    print("seconds", res["seconds"], "zero rows", len(res["zero rows"]), "distinct monomials", len(known), flush=True)


def apply(table, file, out):
    with open(table, "rb") as h:
        d = pickle.load(h)
    z = json.loads(open(file, encoding="utf8").read())["zero rows"]
    keep = np.ones(len(d["ten"]), bool)
    keep[z] = False
    for k in ("ten", "ent", "pos", "size", "value"):
        d[k] = d[k][keep]
    d["zeros taken out"] = len(z)
    with open(out, "wb") as h:
        pickle.dump(d, h)
    print("rows", len(keep), "taken out", len(z), "W rows left by degree", sorted(Counter(((d["pos"] < d["n"]).sum(1))[d["ten"] == 0].tolist()).items()), flush=True)


if __name__ == "__main__":
    {"control": control, "zeros": zeros, "apply": apply}[sys.argv[1]](*sys.argv[2:])
