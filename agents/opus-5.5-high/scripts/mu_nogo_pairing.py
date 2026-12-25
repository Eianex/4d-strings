# ruff: noqa: E501
"""Does sum a_i (dbar_i + d_s(i)) = sum c_j (H_u + L_j), a, c >= 0, sum c = 1, hold for every complete pairing s of the d? (mu-nogo)

By Farkas it holds for s if and only if no covector y has y.(dbar_i + d_s(i)) <= 0 for all i and y.(H_u + L_j) > 0 for all j. A small integer
programme looks for y and s together: `impossible` = the identity holds for every pairing (floating point, |y| <= 1, margin 0.01).
Variants: d (as above), sign (also y.Tr q < 0, needed for D = 0), all (sign, and a complete pairing of every type of pair, one Higgs pair left),
all and up (also rank 3 of the up matrix). No set of vevs is asked for: ound is weaker than the programme of mu_nogo_program.py.
Run: python FILE DEFINITIONS CHECK|KEYS OUT.jsonl SECONDS [CONTENT,...]
"""

import json
import sys
import time
from pathlib import Path

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import mu_nogo_program as mp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


def search(q, t, higgs, ls, groups, sign, seconds=60, margin=0.01):
    """groups: [(rows, columns, wanted, symmetric)]. Returns (status, y, pairs)."""
    n = q.shape[1]
    ri, lo, hi, ent = [], [], [], []
    for a, b, want, sym, *term in groups:
        k0, rr = n + len(ent), {}
        for i in a:
            for j in b:
                ids = term[0](i, j) if term else (i, j)
                if ids is None:
                    continue
                k = n + len(ent)
                ent.append(ids)
                v = sum(q[f] for f in ids)
                big = np.abs(v).sum()
                ri.append(dict(enumerate(v)) | {k: big})
                lo.append(-np.inf)
                hi.append(big)
                rr.setdefault(("r", i), []).append(k)
                if not sym:
                    rr.setdefault(("c", j), []).append(k)
        for ks in rr.values():
            ri.append(dict.fromkeys(ks, 1.0))
            lo.append(1 if sym else 0)  # symmetric: each row needs an entry (necessary)
            hi.append(np.inf if sym else 1)
        if not sym:
            ri.append(dict.fromkeys(range(k0, n + len(ent)), 1.0))
            lo.append(want)
            hi.append(np.inf)
    for j in ls:
        ri.append(dict(enumerate(q[higgs] + q[j])))
        lo.append(margin)
        hi.append(np.inf)
    if sign:
        ri.append(dict(enumerate(t)))
        lo.append(-np.inf)
        hi.append(-1e-3)
    a = np.zeros((len(ri), n + len(ent)))
    for r, row in enumerate(ri):
        for k, x in row.items():
            a[r, k] = x
    e = len(ent)
    z = milp(np.zeros(n + e), integrality=np.r_[np.zeros(n), np.ones(e)], constraints=LinearConstraint(a, lo, hi),
             bounds=Bounds(np.r_[-np.ones(n), np.zeros(e)], np.ones(n + e)), options={"time_limit": float(seconds)})  # fmt: skip
    if z.x is None:
        return {2: "impossible", 1: "time"}.get(z.status, z.message), None, None
    return "found", z.x[:n], [p for p, x in zip(ent, z.x[n:], strict=True) if x > 0.5]


def fraction(q, higgs, ls, a, b, draws=200, seed=1):
    """Part of random complete pairings of the d for which the identity holds."""
    rng, good = np.random.default_rng(seed), 0
    up = q[higgs] + q[list(ls)]
    for _ in range(draws):
        s = rng.permutation(len(b))[: len(a)]
        v = q[list(a)] + q[[b[j] for j in s]]
        z = linprog(np.zeros(q.shape[1]), A_ub=np.r_[v, -up], b_ub=np.r_[np.zeros(len(v)), -np.full(len(up), 1e-3)], bounds=[(-1, 1)] * q.shape[1], method="highs")
        good += z.status == 2
    return good / draws


def groups(m, h):
    out, hus, ls = [], co.sets(m, co.HU), co.sets(m, co.L)
    for t in m.set:
        b = ps.bar(t)
        if t in (ps.ONE, co.HU, co.D) or b not in m.set or not (t in ps.FAM or t == b or t[0] == 2):
            continue
        if t == co.L:
            out.append(([x for x in hus if x != h], ls, len(hus) - 1, False))
        elif t == b:
            out.append((m.set[t], m.set[t], 0, True))
        else:
            out.append((m.set[b], m.set[t], min(len(m.set[b]), len(m.set[t])), False))
    return out


def up_matrix(m, h):
    """Rank 3 of the up matrix together with the masses of the u and Q pairs."""
    bars, qb = set(co.sets(m, ps.bar(co.U))), set(co.sets(m, ps.bar(co.Q)))
    rows, cols = [*co.sets(m, co.Q), *bars], [*co.sets(m, co.U), *qb]
    return (rows, cols, len(rows), False, lambda x, z: (None if z in qb else (x, z)) if x in bars else ((x, z) if z in qb else (x, z, h)))


def main(defs, check, out, seconds, which=""):
    if check == "KEYS":
        names = [x["key"] for x in json.load(open(defs, encoding="utf8"))["models"]]
    else:
        names = [str(k) for k in sorted(ps.rows(check))]
    names = which.split(",") if which else names
    done = {json.loads(x)["content"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    for name in names:
        if name in done or name == "28":  # 28 belongs to another branch
            continue
        t0 = time.time()
        try:
            m, _, _ = mp.model(defs, check, name)
            tops = sorted({c[2] for c in m.cubic_up()})
        except (AssertionError, KeyError) as e:
            print(name, "error", repr(e)[:150], flush=True)
            continue
        a, b, ls = co.sets(m, ps.bar(co.D)), co.sets(m, co.D), co.sets(m, co.L)
        d = [(a, b, len(a), False)]
        r = {"content": name, "d pairs": len(a), "tops": {}}
        for h in tops:
            v = {"d": search(m.qf, m.tf, h, ls, d, False, seconds)[0]}
            v["sign"] = search(m.qf, m.tf, h, ls, d, True, seconds)[0] if v["d"] != "impossible" else "impossible"
            v["all"] = search(m.qf, m.tf, h, ls, d + groups(m, h), True, seconds)[0] if v["sign"] != "impossible" else "impossible"
            v["all and up"] = search(m.qf, m.tf, h, ls, [*d, *groups(m, h), up_matrix(m, h)], True, seconds)[0] if v["all"] != "impossible" else "impossible"
            v["part of pairings with the identity"] = fraction(m.qf, h, ls, a, b)
            r["tops"][m.name(h)] = v
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(r) + "\n")
        print(json.dumps(r), round(time.time() - t0, 1), "s", f"{cm.memory():.0f} MB", flush=True)
        if cm.memory() > 195:
            print("memory", flush=True)
            break


if __name__ == "__main__":
    main(*sys.argv[1:])
