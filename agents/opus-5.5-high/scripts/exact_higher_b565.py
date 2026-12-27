# ruff: noqa: E501
r"""Degree-5 and degree-6 coefficients of the class-18 table of B565D9970A05 (task exact-higher, section 3).

list   TABLE.pkl FIELDS.pkl OUT.json [VALUES.json ...]   every monomial (not in VALUES.json) of total degree 5 and 6 of the table (W and the tensors) with its field numbers and number of twist fields
five   FIELDS.pkl LIST.json OUT.json [SECONDS]  degree 5: no twist fields, closed form in two orderings (exact); two twist fields, Monte Carlo, two seeds and two assignments
six    FIELDS.pkl LIST.json OUT.json SECONDS [SAMPLES] [W | all | two]   degree 6 (zero or two twist fields), Monte Carlo, two seeds and, when there are two, two assignments of pictures
mu = d^k W / (g_st^(k-2) alpha'^((k-3)/2)); the coefficient of the table is GST^(k-3) mu / (factorials of repeated fields), GST = 1.12 as for the quartics.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE list|five|six ...
"""

import json
import sys
import time
from collections import Counter

import mpmath as mp
import numpy as np


def listing(table, fields, out, *known):
    import pickle

    import b565_descent_zeros as bz

    with open(table, "rb") as h:
        d = pickle.load(h)
    amp, at, osc = bz.amplitude(fields)
    seen, stat = {}, Counter()
    done = {tuple(r["fields"]) for f in known for r in (lambda z: z.get("rows") or z["monomials"])(json.load(open(f)))}      # monomials already listed or computed: left out
    for _, name, deg, q in bz.rows(d):
        if deg not in (5, 6) or q in done:
            continue
        kind = "W" if name == "W" else "tensors"
        if q not in seen:
            nt = None if osc & set(q) else sum(amp.al.tw[at[i]] for i in q)
            seen[q] = {"fields": list(q), "ids": None if nt is None else [at[i] for i in q], "twist": nt, "in": []}
        if kind not in seen[q]["in"]:
            seen[q]["in"].append(kind)
            stat[kind, deg, seen[q]["twist"]] += 1
    json.dump({"note": "Monomials of total degree 5 and 6 of the class-18 table: fields = numbers of a2cubed_B565D9970A05_fields.json, ids = index in the amplitude without the oscillator states (None if one is present).",
               "counts (W or tensors, degree, twist fields)": [[*k, v] for k, v in sorted(stat.items(), key=str)], "monomials": list(seen.values())}, open(out, "w"), separators=(",", ":"))
    for k, v in sorted(stat.items(), key=str):
        print(*k, v, flush=True)


def load(fields):
    import b565_descent_zeros as bz

    return bz.amplitude(fields)[0]


def five(fields, lst, out, seconds=900):
    import e16b_couplings_zeros as ez
    import higher_couplings_five as hf
    import higher_couplings_mc as mc

    mp.mp.dps = 30
    amp = load(fields)
    f, cl, rec, t0 = hf.Five(amp), ez.Closure(amp), [], time.time()
    todo = [m for m in json.load(open(lst))["monomials"] if len(m["fields"]) == 5 and m["twist"] in (0, 2)]
    for n, m in enumerate(sorted(todo, key=lambda m: ("W" not in m["in"], m["twist"]))):
        if time.time() - t0 > float(seconds):
            break
        q = tuple(m["ids"])
        row = {**m, "rule says zero": bool(cl.zero(tuple(sorted(q))))}
        if m["twist"] == 0:
            v = []
            for o in (q, (q[2], q[4], q[1], q[0], q[3])):
                z = (f.amplitude(o)[0] + f.amplitude(o, eps=-1e-6)[0]) / 2 / (2 * mp.pi) ** 2
                v.append(complex(z))
            row |= {"mu": v[0].real, "imaginary": v[0].imag, "spread": abs(v[0] - v[1]), "method": "closed form, two orderings"}
        else:
            v = []
            for seed in (0, 1):
                o, mg = mc.best(amp, q, seed=seed)
                if mg is None:
                    v.append((o, 0.0, 0.0, None))
                elif mg >= 0.05:
                    x, e, _, _ = mc.amplitude(amp, o, 2000000 if "W" in m["in"] else 400000, seed=seed + 1)
                    v.append((o, complex(x), float(e), float(mg)))
            good = [x for x in v if x[3] is None or x[3] >= 0.05]
            if not good:
                row |= {"mu": None, "method": "no convergent assignment"}
            else:
                val = np.mean([x[1] for x in good])
                err = max(max(x[2] for x in good), max(abs(x[1] - val) for x in good))
                row |= {"mu": float(np.real(val)), "imaginary": float(np.imag(val)), "error": float(err), "runs": [[list(map(int, x[0])), float(np.real(x[1])), x[2], x[3]] for x in good], "method": "Monte Carlo, two seeds"}
        rec.append(row)
        print(n, len(todo), m["in"], m["twist"], m["fields"], row.get("mu"), row.get("spread", row.get("error")), "rule zero" if row["rule says zero"] else "", f"{time.time() - t0:.0f} s", flush=True)
        json.dump({"note": "d^5 W / (g_st^3 alpha') of the monomials of total degree 5 of the class-18 table of B565D9970A05.", "rows": rec}, open(out, "w"), indent=0, default=float)


def six(fields, lst, out, seconds, samples=1000000, which="W"):
    import higher_couplings_mc as mc

    amp = load(fields)
    rec, t0 = [], time.time()
    todo = [m for m in json.load(open(lst))["monomials"] if len(m["fields"]) == 6 and m["twist"] in (0, 2) and (which == "all" or (which == "two" and m["twist"] == 2) or "W" in m["in"])]
    for n, m in enumerate(sorted(todo, key=lambda m: ("W" not in m["in"], m["twist"]))):
        if time.time() - t0 > float(seconds):
            break
        q = tuple(m["ids"])
        v, orders = [], set()
        for seed in (0, 1):
            o, mg = mc.best(amp, q, seed=seed)
            if mg is None:
                v.append((o, 0.0, 0.0, None))
                break
            if mg >= 0.05 and (tuple(o), seed) not in orders:
                orders.add((tuple(o), seed))
                x, e, _, _ = mc.amplitude(amp, o, int(samples), seed=seed + 1)
                v.append((o, complex(x), float(e), float(mg)))
        row = dict(m)
        if not v:
            row |= {"mu": None, "method": "no convergent assignment"}
        else:
            val = np.mean([x[1] for x in v])
            err = max(max(x[2] for x in v), max(abs(x[1] - val) for x in v))
            row |= {"mu": float(np.real(val)), "imaginary": float(np.imag(val)), "error": float(err), "runs": [[list(map(int, x[0])), float(np.real(x[1])), x[2], x[3]] for x in v],
                    "method": "no picture change closes: zero" if v[0][3] is None else "Monte Carlo"}
        rec.append(row)
        print(n, len(todo), m["in"], m["twist"], m["fields"], row.get("mu"), row.get("error"), [x[3] for x in v], f"{time.time() - t0:.0f} s", flush=True)
        json.dump({"note": "d^6 W / (g_st^4 alpha'^(3/2)) of monomials of degree 6 of the class-18 table of B565D9970A05, Monte Carlo.", "samples": int(samples), "rows": rec}, open(out, "w"), indent=0, default=float)


if __name__ == "__main__":
    {"list": listing, "five": five, "six": six}[sys.argv[1]](*sys.argv[2:])
