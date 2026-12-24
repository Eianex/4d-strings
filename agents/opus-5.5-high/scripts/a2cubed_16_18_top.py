# ruff: noqa: E501
"""Top quark of contents 16 and 18: every coupling Q u H_u of lowest order over ALL neutral fields, |coefficient| of the cubic
ones, and the lowest order of Q d L with the same Q. When no cubic exists: y / g = sqrt2 C v^n per term for all vevs v = 0.3
(units 1/sqrt(alpha')) and C = 1. D = 0 alone does not bound the vevs: with every neutral field on, the flat space is not compact.
Run: python FILE ROW   (reads data/a2cubed_{ROW}_fields.json)
"""

import itertools
import json
import sys

import a2cubed_51_check_rules as ru
from a2cubed_51_check_cubic import coefficient


def main(row):
    c = ru.Content(ru.DATA / f"a2cubed_{row}_fields.json")
    ids = sorted(c.neutral.values())
    f, res = ru.Finder(c, ids, 2), {"row": int(row)}
    q, u, h = ru.legs(c, "Q u H")
    for n in range(4):
        got = {(a[0], b[0], d[0]): t for a, b, d in itertools.product(q, u, h) if (t := f.terms([a[1], b[1], d[1]], n))}
        print("Q u H with", n, "vevs, all neutral fields on:", len(got))
        if not got:
            continue
        rows = []
        for (a, b, d), ts in got.items():
            r = {"Q": a, "u": b, "H_u": d, "vevs": n}
            if n == 0:
                x = next(tuple(z[1] for z in s) for s in itertools.product(q, u, h) if (s[0][0], s[1][0], s[2][0]) == (a, b, d))
                k, how = coefficient(c, x)
                r |= {"C": round(k, 4), "y / g": round(2**0.5 * k, 4), "how": how}
            else:
                r["terms"] = [[list(c.id[i]) for i in t] for t in ts]
                r["y / g per term, C = 1, v = 0.3"] = round(2**0.5 * 0.3**n, 3)
            rows.append(r)
            print("  ", r, flush=True)
        res["lowest order"], res["couplings"] = n, rows
        break
    qd = {}
    for n in range(4):
        for a, b, d in itertools.product(*ru.legs(c, "Q d L")):
            if a[0] not in qd or qd[a[0]][0] == n:
                t = f.terms([a[1], b[1], d[1]], n, True)
                if t:
                    qd.setdefault(a[0], (n, []))[1].append([b[0], d[0]])
    for k, (n, x) in qd.items():
        print("Q", k, "Q d L first at", n, "vevs:", x[:8], len(x))
    res["Q d L, lowest order and pairs"] = [[k, n, x[:8]] for k, (n, x) in qd.items()]
    (ru.DATA / f"a2cubed_{row}_top.json").write_text(json.dumps(res, default=int, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
