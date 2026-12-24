# ruff: noqa: E501
"""Tests 3, 4 and P at the same time, by exact enumeration in a mixed integer program (task wide-tests).

For each cubic H_u: is there a set of vevs with D = 0, a covector that forbids its mu term at every order, and a mass (complete matching of allowed
terms with at most four vevs; for a sextet, octet or triplet at least one term for each copy) for: each type alone, all coloured pairs, all pairs?
If a question has the answer "impossible": the same with terms of any order (only y.(q_i + q_j) <= 0), and with one covector for each L.
"impossible" is a floating-point answer of HiGHS with DELTA = 0.01, BIG = 300. The rank of the top and the breaking are checked elsewhere.
Run: python FILE DEFINITIONS.json OUT.jsonl SECONDS ROW:TORSION:ORDER ...
"""

import json
import sys
import time

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import wide_tests_protect as wp

ANS = {2: "impossible"}


def main(defs, out, seconds, *models):
    for m in models:
        t0 = time.time()
        row, tor, o = map(int, m.split(":"))
        st = rt.Study(rf.load(defs, row, o, tor))
        st.content()
        st.up()
        cov = wp.Cover(st)
        cov.terms(4, 10**6)
        ts = [t for t in st.types() if min(len(st.comps(t)), len(st.comps(rt.bar(t))) - (t == wp.L)) > st.eaten[t]]
        colour = tuple(t for t in ts if t[0] or t[1])
        rec = {"model": m, "H_u": {}}
        a, on, _ = cov.solve(None, 0, float(seconds), light=False, first=True)
        rec["D = 0"] = "yes" if on else ANS.get(a, "time")
        for i in st.top if on else ():
            h = st.H[i]
            r = {}

            def ask(need, h=h, cov=cov, **kw):
                a, on, _ = cov.solve(h, 0, float(seconds), first=True, masses=bool(need), need=need, **kw)
                return "yes" if on else ANS.get(a, "time")

            r["covector"] = ask(())
            if r["covector"] == "yes":
                r["all pairs"] = ask(tuple(ts))
                r["all coloured"] = "yes" if r["all pairs"] == "yes" else ask(colour)
                if r["all coloured"] != "yes":
                    r["alone"] = {rt.name(t): ask((t,)) for t in ts}
                    r["all coloured, any order"] = ask(colour, weak=True)
            else:
                r["one covector for each L"] = ask((), separate=True)
            rec["H_u"][f"{h[0]}.{h[1]}"] = r
        rec["seconds"], rec["peak MB"] = round(time.time() - t0), round(cm.memory())
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(rec) + "\n")
        print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
