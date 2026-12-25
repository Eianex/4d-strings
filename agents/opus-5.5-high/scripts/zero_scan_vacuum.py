# ruff: noqa: E501
"""What a set of zero_scan_exact.py still has to pass (zero-scan, step 5). Nothing here is a vacuum search.

roots   every hidden root broken by some vev? (one component of each multiplet: the root parts of D vanish one by one)
F       necessary condition for F = 0 with W cut at degree DEG: no neutral field Z has exactly ONE term Z x (vevs that are on). Terms pass sectors,
        H-momentum, right momentum and rule N (engine rules); hidden invariant tensors and coefficients are not used.
proton  least number of vevs of a product for udd, QLd, LLe, L H_u, QQQL, uude and for the couplings of d-type triplets (Q Q dbar, u e dbar);
        any component of each type (light and heavy alike), rules: charges, torsion, m_i >= 0. `none` = no product at any order.
Run: python FILE DEFS.json CACHE.jsonl EXACT.jsonl OUT.jsonl DEG [KEY,...]
"""

import itertools
import json
import sys
import time

import a2cubed_check_models as cm
import numpy as np
import zero_scan as zs
import zero_scan_rules as zr

Q, U, D, L, E, HU = zs.Q, zs.U, zs.D, zs.L, zs.E, zs.HU
OPS = {"udd": (U, D, D), "QLd": (Q, L, D), "LLe": (L, L, E), "LHu": (L, HU), "QQQL": (Q, Q, Q, L), "uude": (U, U, D, E), "QQdbar": (Q, Q, zs.bar(D)), "uedbar": (U, E, zs.bar(D))}


def roots(rules, on):
    """Hidden roots that no vev breaks."""
    f, c = rules.f, rules.c
    hid = f.roots[np.abs(f.lat.ip(f.roots, np.array(f.sm))).max(1) < 1e-3]
    left = 0
    for a in hid:
        broken = False
        for i in on:
            m, h = rules.comp[i]
            q = f.mult[m]["high"][h]
            have = {tuple(x) for x in f.mult[m]["high"].tolist()}
            if abs(f.lat.ip(q, a)) > 1e-3 or tuple((q + a).tolist()) in have or tuple((q - a).tolist()) in have:
                broken = True
                break
        left += not broken
    del c
    return len(hid), left


def fterms(rules, on, deg):
    """{Z: {degree of W: number of terms Z x vevs}} for every neutral component Z."""
    c, n = rules.c, len(on)
    rng = np.random.default_rng(5)
    hv = rng.integers(-(2**40), 2**40, c.qi.shape[1])
    h1 = c.qi[on] @ hv
    goal = {}
    for z in c.set[zs.ONE]:
        goal.setdefault(int(-c.qi[z] @ hv), []).append(z)
    keys = np.array(sorted(goal))
    idx = {1: np.arange(n).reshape(-1, 1)}
    for k in range(2, min(4, deg - 1) + 1):
        idx[k] = np.array(list(itertools.combinations_with_replacement(range(n), k)), np.int16)
    out, seen = {z: {} for z in c.set[zs.ONE]}, 0

    def look(rows, k):
        nonlocal seen
        hs = h1[rows].sum(1)
        for r in np.flatnonzero(np.isin(hs, keys)):
            t = [on[i] for i in rows[r]]
            for z in goal[int(hs[r])]:
                f = [z, *t]
                if c.qi[f].sum(0).any() or any(int(a) % d for a, d in zip(c.co[f].sum(0) - c.w, c.div, strict=True)):
                    continue
                m = -c.ri[f].sum(0) - 6
                if m.min() < 0 or (m % 6).any():
                    continue
                seen += 1
                if rules.fine(f) is not False:
                    out[z][k + 1] = out[z].get(k + 1, 0) + 1

    for k in range(1, deg):
        if k <= 4:
            look(idx[k], k)
        else:  # first k - 4 vevs by hand, the last four from the table
            for head in itertools.combinations_with_replacement(range(n), k - 4):
                lo = int(np.searchsorted(idx[4][:, 0], head[-1]))
                rows = np.c_[np.tile(np.array(head, np.int16), (len(idx[4]) - lo, 1)), idx[4][lo:]]
                look(rows, k)
        if cm.memory() > 195:
            sys.exit("memory")
    return out, seen


def lone(terms, deg):
    """Fields with exactly one term when W is cut at each degree up to deg."""
    res = {}
    for d in range(2, deg + 1):
        res[d] = sum(1 for t in terms.values() if sum(v for k, v in t.items() if k <= d) == 1)
    return res


def proton(c, on):
    out = {}
    for name, ts in OPS.items():
        best, n = None, 0
        for ids in itertools.combinations_with_replacement(sorted({i for t in ts for i in c.st(t)}), len(ts)):
            if sorted(c.type[i] for i in ids) != sorted(ts):
                continue
            if not c.possible(ids) or not c.inside(ids, on):
                continue
            p = c.product(ids, on, np.ones(len(on)), 3)
            if p is None or p is False:
                continue
            n += 1
            k = sum(p.values())
            best = k if best is None else min(best, k)
        out[name] = {"least vevs": best, "combinations with a product": n}
    return out


def main(defs, cache, exact, out, deg, keys=""):
    for r in map(json.loads, open(exact, encoding="utf8")):
        if keys and r["key"] not in keys.split(","):
            continue
        t0 = time.time()
        c = next(zs.cache(cache, {r["key"]}))
        rules = zr.Rules(defs, c)
        at = {n: i for i, n in enumerate(c.name)}
        on = [at[x] for x in r["names"]]
        hid, left = roots(rules, on)
        z = {"key": c.key, "H_u": r["H_u"], "H_d": r["H_d"], "vevs": len(on), "hidden roots": hid, "hidden roots not broken": left, "proton": proton(c, on)}
        print(json.dumps(z), flush=True)
        terms, seen = fterms(rules, on, int(deg))
        z |= {"W cut at degree": int(deg), "terms that pass the label rules": seen, "terms that pass all rules": sum(sum(t.values()) for t in terms.values()),
              "fields with a single F term, by degree of the cut": lone(terms, int(deg)),
              "single terms at the last cut": {c.name[k]: t for k, t in terms.items() if sum(t.values()) == 1}}
        with open(out, "a", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(z) + "\n")
        print(json.dumps(z), round(time.time() - t0), "s", f"{cm.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
