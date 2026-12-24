# ruff: noqa: E501
"""F = 0 at low degree for sets that pass tests 3, 4, P and 5 (task wide-tests, filter d): necessary conditions only.

Terms of W with at most five fields, all rules, generic coefficients. For every neutral component f: the terms of dW/df made of vevs that are on.
An equation with one single term cannot vanish with all its vevs on. The others are solvable for generic coefficients and non-zero vevs only if the
ratios of their terms are independent: rank of a random combination = number of equations (test of a2cubed_anneal.py, branch a2cubed-28).
Run: python FILE DEFINITIONS.json ANNEAL.jsonl OUT.jsonl ROW:TORSION:ORDER ...
"""

import json
import sys

import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
import wide_tests_protect as wp


def equations(st, cov, on, kmax=4):
    st.set_vevs([cov.vev[k] for k in on])
    st.tables()
    f, n, eqs = st.f, len(on), {}
    here = {tuple(v): k for k, v in enumerate(st.v)}
    for i, c in cov.vev:
        q = f.mult[i]["high"][c]
        rows = set()
        for m in st.monomials((i,), -q, kmax, 2):
            full, cc = (i, *(st.v[k][0] for k in m)), (c, *(st.v[k][1] for k in m))
            o = sorted(range(len(full)), key=lambda k: full[k])
            if st.ten(tuple(full[k] for k in o), tuple(cc[k] for k in o)) and f.rule_n(full, [q, *(st.vq[k] for k in m)]):
                rows.add(m)
        if rows:
            eqs[i, c] = np.array([np.bincount(m, minlength=n) for m in sorted(rows)])
    return eqs, here


def test(st, cov, on, seed=0):
    eqs, here = equations(st, cov, on)
    rng = np.random.default_rng(seed)
    one = {k for k, e in eqs.items() if len(e) == 1}
    more = []
    for k, e in eqs.items():
        if k not in one:
            r = rng.normal(size=len(e))
            more.append(r @ e - r.sum() * e[0])
    rank = int(np.linalg.matrix_rank(np.array(more), 1e-7)) if more else 0
    return {"F equations": len(eqs), "with one single term": len(one), "of them for a field that is on": sum(k in here for k in one),
            "others": len(more), "independent": rank, "passes to degree 5": not one and rank == len(more)}  # fmt: skip


def main(defs, sets, out, *models):
    with open(sets, encoding="utf8") as fo:
        rows = [json.loads(x) for x in fo]
    for r in rows:
        if r["model"] not in models or not r.get("sets"):
            continue
        row, tor, o = map(int, r["model"].split(":"))
        st = rt.Study(rf.load(defs, row, o, tor))
        st.content()
        cov = wp.Cover(st)
        for n, e in enumerate(r["sets"]):
            x = {"model": r["model"], "set": n, "copies": e["copies (all, chosen, light)"], "vevs": len(e["vevs"]), **test(st, cov, [cov.vev.index(tuple(v)) for v in e["vevs"]])}
            print(json.dumps(x), flush=True)
            with open(out, "a", encoding="utf8") as fo:
                fo.write(json.dumps(x) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
