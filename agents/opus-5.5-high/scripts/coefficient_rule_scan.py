# ruff: noqa: E501
r"""The constant-term rule on every monomial of W of a table, zero or two twist fields (task coefficient-rule, section 3).

Run: python FILE TABLE.pkl FIELDS.pkl KNOWN_ZEROS.json|- OUT.json DEGREE_MAX   (TABLE as in b565_walk.py / structure_551d.py; KNOWN_ZEROS = zeros by the older picture rule, to count what is new)
"""

import json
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
    for p in primes:
        done = False
        for o in order:
            f, n = cz.forms(amp, o)
            if not f:
                continue
            r = cz.Rule(f, n)
            try:
                x = r.solve(p)
            except MemoryError:
                continue
            done, why = True, r.used if hasattr(r, "used") else None
            used.append(p)
            if not x[0] and x[1] is None and r.poly:
                return "zero: right-moving form", used, None
            if x[0]:
                return ("Gram needed" if max(d for _, d in r.used) > 1 else "not zero"), used, why
            break
        if not done and not used:
            return "too large", used, None
    return "zero: constant term", used, why


def main(table, fields, known, out, top):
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
    for _, t, deg, q in sorted((r for r in bz.rows(d) if r[1] == "W"), key=lambda r: r[2]):
        if deg < 4 or deg > int(top) or q in seen:
            continue
        seen.add(q)
        if osc & set(q):
            stat[deg, "oscillator"] += 1
            continue
        ids = [at[i] for i in q]
        tw = [i for i in ids if amp.al.tw[i]]
        if len(tw) > 2:
            stat[deg, f"{len(tw)} twist fields"] += 1
            continue
        ids = [*tw, *(i for i in ids if not amp.al.tw[i])]
        v, used, why = verdict(amp, ids, (7, 13, 19) if deg < 7 else (7, 13))
        stat[deg, f"{len(tw)} twist fields: {v}"] += 1
        rows.append({"degree": deg, "fields": list(map(int, q)), "names": [name[i] for i in q], "twist": len(tw), "verdict": v, "primes": used, "zero by the older rule": q in old})
        if len(rows) % 100 == 0:
            print(len(rows), deg, f"{time.time() - t0:.0f} s", flush=True)
            json.dump({"counts": [[*k, v] for k, v in sorted(stat.items())], "rows": rows}, open(out, "w"), separators=(",", ":"))
    json.dump({"note": "Constant-term rule on the monomials of W with zero or two twist fields.", "counts (degree, kind)": [[*k, v] for k, v in sorted(stat.items())], "rows": rows}, open(out, "w"), separators=(",", ":"))
    for k, v in sorted(stat.items()):
        print(*k, v, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
