# ruff: noqa: E501
r"""The constant-term rule on every monomial of W of a table, zero or two twist fields (task coefficient-rule, section 3).

Run: python FILE TABLE.pkl FIELDS.pkl KNOWN_ZEROS.json|- OUT.json DEGREE_MAX   (TABLE as in b565_walk.py / structure_551d.py; KNOWN_ZEROS = zeros by the older picture rule, to count what is new)
"""

import json
import os
import pickle
import sys
import time
from collections import Counter

import coefficient_rule_zero as cz


def verdict(amp, ids, primes=(7, 13)):
    """(verdict, primes used, eigenspaces). The first ordering that fits in memory is used."""
    import coefficient_rule as cr

    used, why = [], None
    f, n = cz.forms(amp, ids)
    if not f:
        return "zero: no piece closes", [], None
    order = sorted(cr.orders(amp, ids), key=lambda o: 0 if o == tuple(ids) else 1)
    rules = []
    for o in order[: 5000 if n > 3 else 6]:                      # the ordering with the smallest array first
        f, n = cz.forms(amp, o)
        if f:
            r = cz.Rule(f, n)
            rules.append((r.size(7), len(rules), r))
    rules.sort()
    for p in primes:
        done = False
        for _, _, r in rules[:4]:
            try:
                x = r.solve(p)
            except MemoryError:
                continue
            done, why = True, getattr(r, "used", None)
            used.append(p)
            if not x[0] and x[1] is None and r.poly:
                return "zero: right-moving form", used, None
            if x[0]:
                return ("Gram needed" if max(d for _, d in why) > 1 else "not zero"), used, why
            break
        if not done and not used:
            return "too large", used, None
    return "zero: constant term", used, why


def labels(d, fields):
    where = {}
    for i, f in enumerate(pickle.load(open(fields, "rb"))["f"]):
        where.setdefault(tuple(map(int, f[1])), []).append(i)
    # a label is one field, found by its charges; 60.0, 61.0, 62.0 are orthogonal combinations of six fields of equal charges (the export numbers another run of the field list)
    ids = {x["name"]: where[tuple(x["charges"])] for x in d["labels"]}
    six = ids["62.0"]
    ids |= {"60.0": six[:3], "61.0": six[4:], "62.0": six[3:4]}
    assert all(len(v) == 1 or k in ("60.0", "61.0") for k, v in ids.items())
    return ids


def exported(table, fields, out, top):
    """W as a list of labels (data/real_w_second_export_A4.json.gz), for 0D0A9B9832EE; a label can be a combination of fields: zero if every component is zero."""
    import gzip
    import itertools

    import higher_couplings_amplitude as h

    amp, d = h.Amplitude(fields), json.load(gzip.open(table))
    ids = labels(d, fields)
    stat, rows = Counter(), []
    for t, value, kind, _ in d["W"]:
        if len(t) < 4 or len(t) > int(top):
            continue
        names = [d["fields"][i] for i in t]
        parts, tw = [], []
        for q in itertools.product(*[ids[x] for x in names]):
            tw = [i for i in q if amp.al.tw[i]]
            if len(tw) > 2:
                parts.append("four twist fields")
                break
            parts.append(verdict(amp, [*tw, *(i for i in q if not amp.al.tw[i])], (7, 13, 19))[0])
        c = Counter(parts)
        v = parts[0] if len(c) == 1 else "zero: every component" if all(x.startswith("zero") for x in c) else "combination, " + ("one component not zero" if c["not zero"] == 1 and sum(v for k, v in c.items() if k.startswith("zero")) == len(parts) - 1 else "mixed")
        stat[len(t), "combination" if len(parts) > 1 else "one field each", len(tw), kind, v] += 1
        rows.append({"degree": len(t), "names": names, "twist": len(tw), "verdict": v, "kind before": kind, "value before": [f"{float(x):.6g}" for x in value], "components": len(parts)})
    json.dump({"note": "Constant-term rule on the monomials of W with zero or two twist fields.", "counts (degree, kind of label, twist fields, status before, verdict)": [[*k, v] for k, v in sorted(stat.items())], "rows": rows}, open(out, "w"), separators=(",", ":"))
    for k, v in sorted(stat.items()):
        print(*k, v, flush=True)


def main(table, fields, known, out, top):
    if table.endswith(".gz"):
        return exported(table, fields, out, top)
    import b565_descent_zeros as bz

    with open(table, "rb") as h:
        d = pickle.load(h)
    amp, at, osc = bz.amplitude(fields)
    old = set()
    if known != "-":
        z = json.load(open(known))
        old = {tuple(sorted(r)) for r in (z.get("zero fields") or z.get("zeros") or [])}
    name = {int(i): str(k) for i, k in zip(d["ids"], d["keys"], strict=False)}
    stat, rows, t0, seen = Counter(), [], time.time(), set()
    done = {tuple(r["fields"]): r for r in json.load(open(out))["rows"]} if os.path.exists(out) else {}  # resume
    for _, t, deg, q in sorted((r for r in bz.rows(d) if r[1] == "W"), key=lambda r: r[2]):
        if deg < 4 or deg > int(top) or q in seen:
            continue
        seen.add(q)
        if osc & set(q):
            stat[deg, "oscillator"] += 1
            continue
        if q in done and not (done[q]["verdict"] == "zero: constant term" and len(done[q]["primes"]) < 2):
            rows.append(done[q])
            stat[deg, f"{done[q]['twist']} twist fields: {done[q]['verdict']}"] += 1
            continue
        ids = [at[i] for i in q]
        tw = [i for i in ids if amp.al.tw[i]]
        if len(tw) > 2:
            stat[deg, f"{len(tw)} twist fields"] += 1
            continue
        ids = [*tw, *(i for i in ids if not amp.al.tw[i])]
        t1 = time.time()
        v, used, why = verdict(amp, ids, (7, 13, 19) if deg < 9 else (7, 13))
        stat[deg, f"{len(tw)} twist fields: {v}"] += 1
        rows.append({"degree": deg, "fields": list(map(int, q)), "names": [name[i] for i in q], "twist": len(tw), "verdict": v, "primes": used, "zero by the older rule": q in old})
        if time.time() - t1 > 20:
            print("slow", q, len(tw), v, used, f"{time.time() - t1:.0f} s", flush=True)
        if len(rows) % 20 == 0:
            print(len(rows), deg, f"{time.time() - t0:.0f} s", flush=True)
            json.dump({"counts": [[*k, v] for k, v in sorted(stat.items())], "rows": rows}, open(out, "w"), separators=(",", ":"))
    json.dump({"note": "Constant-term rule on the monomials of W with zero or two twist fields.", "counts (degree, kind)": [[*k, v] for k, v in sorted(stat.items())], "rows": rows}, open(out, "w"), separators=(",", ":"))
    for k, v in sorted(stat.items()):
        print(*k, v, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
