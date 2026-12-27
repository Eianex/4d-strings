# ruff: noqa: E501
r"""Calculated coefficients of degree 5 to 7 in the equations F of a set of vevs (task m4-exact).
W contains (g_st Lambda)^(k-3) r x product of the fields: r = d^k W / Lambda^(k-3) with the signs of the vertex operators.  Steps:
1. every term of F with its zeros of coefficient_rule_pictures left out;
2. the symmetrised integrand at three random points (m12_higher_zero.py of the branch opus-5.5-high/m12-higher): two terms with proportional values have the same integral up to that exact ratio;
3. one integral per class: the one-variable formula (degree 5, up to two twist fields), else the closed form of coefficient_rule_value (degree 5 and 6), else Monte Carlo of a convergent cyclic order (m12_ref.py of that branch), else left out.
Rows already in the data file of the model are kept, so the file grows with every set.
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json SET.json TOP SAMPLES [SECONDS]      SET.json: {"names": [...]}
Needs m12_higher_zero.py and m12_ref.py: git show origin/opus-5.5-high/m12-higher:agents/opus-5.5-high/scripts/NAME.py
"""

import json
import sys
import time

import coefficient_rule as cr
import coefficient_rule_value as cv
import coefficient_rule_zero as cz
import higher_couplings_mc as mc
import m1_m4_vacuum as mv
import m4_exact_zero as ez
import m12_higher_zero as hz
import m12_ref as mr
import numpy as np
from generic_count_zeros import Rule

EXACT, CLOSED, INTEGRAL, NOT = "exact (closed form, 40 digits)", "closed value, coefficient rule", "integral, Monte Carlo", "not calculated: no convergent picture"


def terms(labels, names, fields, cache, top):
    """[(degree, off field, vevs, fields of the amplitude, twist fields)] of the terms of degree 5 to TOP."""
    rule, q = Rule(fields, cache), mv.Model(labels).c.q
    p = mv.Zero(labels, names, top, 1, zero=lambda fl: 4 < len(fl) <= 8 and rule([tuple(q[j].tolist()) for j in fl]) == "zero")
    c, out = p.t.c, []
    for k, f, e in zip(p.k, p.f, p.e, strict=True):
        if k < 5:
            continue
        fl = [f, *(p.t.on[i] for i in np.repeat(np.arange(p.t.n), np.rint(e[: p.t.n]).astype(int)))]
        a = [rule.at.get(tuple(q[j].tolist())) for j in fl]
        if all(a):
            ids = tuple(sorted(x[0] for x in a))
            out.append((int(k), c.name[f], [c.name[j] for j in fl[1:]], ids, int(sum(rule.amp.al.tw[i] for i in ids))))
    return rule.amp, out


def prints(amp, k, ids, tw):
    acc = mr.pieces(amp, mr.orders(amp, ids)[0])
    return hz.fingerprint(acc, k - 3, tw > 0)[:, 0] if acc else np.zeros(3)


def value(amp, k, ids, tw, samples, vol, t1):
    """(r, error, how) of one amplitude."""
    t, e = [i for i in ids if amp.al.tw[i]], [i for i in ids if not amp.al.tw[i]]
    if k == 5 and tw <= 2:
        try:
            return cr.five(cr.plane(amp, cr.orders(amp, [*t, *e])[0])[0])[0].real / float(cr.lam()) ** 2, 0.0, EXACT
        except (AssertionError, ValueError, ZeroDivisionError):
            pass
    if k <= 6:
        for o in cr.orders(amp, [*t, *e]) if t else [(*ids[j:], *ids[:j]) for j in range(k)]:
            try:
                tt, n = cz.forms(amp, o)
                r = cv.solve(tt, n, vol, cv.PRIMES if n < 4 else cv.PRIMES[:4]) if tt else (0.0,)
            except (AssertionError, ValueError, ZeroDivisionError):
                continue
            if not isinstance(r, str) and isinstance(r[0], float):
                return r[0], 0.0, CLOSED
            if time.time() > t1:
                break
    cand = []
    for o in mr.orders(amp, ids, 24):
        acc = mr.pieces(amp, o)
        if acc:
            cand.append((-round(min(mc.margin(acc, len(o) - 3, tw > 0), 0.3), 2), len(acc), len(cand), o))
    cand = [c for c in sorted(cand, key=lambda c: c[:3])[:3] if c[0] < -0.05]
    if not cand:
        return None, None, NOT
    test = []
    for c in cand:
        _, s, dt = mr.montecarlo(amp, c[3], 40000, 78)
        test.append((s * dt**0.5, len(test)))
    v, s, _ = mr.montecarlo(amp, cand[min(test)[1]][3], samples, 1)
    return v, s, INTEGRAL


def hidden(amp, fields, labels, rows, most=5.0):
    """Hidden symmetry of the rows (degree6_audit.Identities, signs included): (identities whose terms are all calculated, [violations]); a violation is a sum above MOST errors.  Added on 27 Dec 2026, after two
    false closed values in 3D9BBDB6B447 that no other check saw."""
    import pickle

    import degree6_audit as da
    import higher_couplings_run as hr

    d = pickle.load(open(fields, "rb"))
    gens = hr.Ward(amp, d["vec"]).gen
    w, c, at = da.Identities(gens, da.algebra(amp, gens)[1]), mv.Model(labels).c, Rule(fields, "").at
    no = {c.name[j]: at[tuple(c.q[j].tolist())][0] for j in range(len(c.name)) if len(at.get(tuple(c.q[j].tolist()), ())) == 1}
    val = {tuple(sorted(no[x] for x in (r["F of"], *r["vevs"]))): (r["r"], r["error"]) for r in rows if r["r"] is not None and r["F of"] in no and all(x in no for x in r["vevs"])}
    seen, bad = set(), []
    for m in val:
        for k, row in w.of(m).items():
            if k in seen or len(row) < 2 or not all(t in val for t in row):
                continue
            seen.add(k)
            s = abs(sum(z * val[t][0] for t, z in row.items()))
            e = float(np.sqrt(sum(abs(z * val[t][1]) ** 2 for t, z in row.items())))
            if s > most * e + 1e-6:
                bad.append((float(s), e, [(list(map(int, t)), val[t][0]) for t in row]))
    return len(seen), bad


def main(labels, fields, cache, names, top, samples, seconds=1e9):
    t0 = time.time()
    amp, todo = terms(labels, json.load(open(names))["names"], fields, cache, int(top))
    file = ez.coefficients(mv.Model(labels).c.d["key"])
    d = json.loads(file.read_text()) if file.exists() else {"note": "As m4_exact_coefficients.json, for 551D40AD725A (M1).", "rows": []}
    old = {(r["F of"], *sorted(r["vevs"])): r for r in d["rows"]}
    new = [x for x in todo if (x[1], *sorted(x[2])) not in old]
    print(len(todo), "terms of degree 5 to", top, "|", len(new), "new", flush=True)
    cl, vol = [], {}
    for k, f, mon, ids, tw in sorted(new, key=lambda x: (x[0], x[4])):
        if time.time() - t0 > float(seconds):
            print("stopped by the clock")
            break
        fp = prints(amp, k, ids, tw) if tw <= 2 else np.zeros(3)
        if np.abs(fp).max() == 0:
            r = None
        else:
            r = next(((g[1] and [g[1][0] * x[0].real if g[1][0] is not None else None, abs(x[0]) * g[1][1] if g[1][0] is not None else None, g[1][2]]) for g in cl if g[2] == k for x in [fp / g[0]] if np.abs(x / x[0] - 1).max() < 1e-8), None)
            if r is None:
                r = value(amp, k, ids, tw, int(float(samples)), vol, time.time() + 40)
                cl.append((fp, r, k))
        r = r or (None, None, NOT)
        d["rows"].append({"F of": f, "vevs": mon, "degree": k, "twist fields": tw, "r": None if r[0] is None else float(r[0]), "error": None if r[1] is None else float(r[1]), "how": r[2]})
        print(k, tw, f, " ".join(mon), r, f"{time.time() - t0:.0f} s", flush=True)
        file.write_text(json.dumps(d, indent=0))
    n, bad = hidden(amp, fields, labels, d["rows"])
    print("hidden symmetry:", n, "identities with every term calculated,", len(bad), "violated", bad[:3])
    assert not bad, "calculated coefficients break the hidden symmetry: do not use this file"


if __name__ == "__main__":
    main(*sys.argv[1:])
