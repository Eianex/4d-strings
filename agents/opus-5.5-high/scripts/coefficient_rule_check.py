# ruff: noqa: E501
r"""The coefficient rule against every stored value (task coefficient-rule, section 3): zeros seen, zeros missed, false zeros, by number of fields and twist fields.

Run: python FILE FIELDS.pkl VALUES.json KEY OUT.json NAME   KEY = lambda | rows : a list of [fields, value] or rows with fields (or ids), mu, error.
Values with four or more twist fields or oscillator states are counted apart. exact: |value| < 1e-6 is a zero; Monte Carlo: |value| < 3 error.
"""

import json
import sys
import time
from collections import Counter

import coefficient_rule_zero as cz


def verdict(amp, ids, primes=(7, 13, 19)):
    """(zero?, why). "Gram needed": the holomorphic eigenspace has dimension > 1, so a non-zero matrix can still pair to zero."""
    f, n = cz.forms(amp, ids)
    if not f:
        return True, "no piece closes"
    r = cz.Rule(f, n)
    for p in primes:
        if r.solve(p)[0]:
            return False, "Gram needed" if max(d for _, d in r.used) > 1 else "not zero"
    return True, "constant term"


def main(fields, values, key, out, name):
    import b565_descent_zeros as bz

    d = json.load(open(values))
    rows = d[key]
    try:
        amp, at, osc = bz.amplitude(fields)
    except KeyError:                                           # the files of contents 28 and 2 use the numbers of the amplitude
        import higher_couplings_amplitude as h

        amp, osc = h.Amplitude(fields), set()
        at = {i: i for i in range(len(amp.al.tw))}
    stat, bad, t0 = Counter(), [], time.time()
    for r in rows:
        if isinstance(r, dict):
            if r.get("mu") is None:
                stat["no value"] += 1
                continue
            q, v, e = r["fields"], abs(r["mu"]), r.get("error", 0) or 0
        else:
            if r[1] is None:
                stat["no value"] += 1
                continue
            q, v, e = r[0], abs(complex(*r[1])) if isinstance(r[1], list) else abs(r[1]), (r[2] or 0) if len(r) > 2 and key.startswith("two") else 0
        if osc & set(q):
            stat["oscillator"] += 1
            continue
        ids = [at[i] for i in q]
        tw = [i for i in ids if amp.al.tw[i]]
        if len(tw) > 2:
            stat["four twist fields"] += 1
            continue
        ids = [*tw, *(i for i in ids if not amp.al.tw[i])]
        z, why = verdict(amp, ids)
        if e > 100:                                          # a stored integral that did not converge
            stat["no value"] += 1
            continue
        known = v < 1e-5 if e < 1e-6 else v < 3 * e
        k = (len(ids), len(tw), "exact" if e < 1e-6 else "Monte Carlo", "zero" if known else "not zero", "rule: " + why)
        stat[k] += 1
        if z != known and why != "Gram needed":
            bad.append([list(map(int, q)), v, e, why])
    res = {"content": name, "counts (fields, twist fields, kind, stored value, rule)": [[*(k if isinstance(k, tuple) else (k,)), v] for k, v in sorted(stat.items(), key=str)], "disagreements": bad, "seconds": round(time.time() - t0)}
    print(name, *res["counts (fields, twist fields, kind, stored value, rule)"], "disagreements", len(bad), bad[:6], f"{time.time() - t0:.0f} s", sep="\n  ", flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
