# ruff: noqa: E501
"""Contents and first tests of the hits of z3xz6_delta_scan.py (task z3xz6-delta).

For each hit with an isolated Y of k_Y = 10/3: extra vector-like pairs, fractional charges, and the U(1)
part of the D-terms with the Fayet-Iliopoulos term, sum |v|^2 q = -Tr q over the Standard Model
singlets (floating-point linear program, not an exact certificate). `left` = U(1)s orthogonal to every
singlet that can be on, hypercharge included: 1 is wanted. This is necessary, not sufficient: B10 passes it and
fails with the hidden non-abelian D-terms (R6573). Filters 4 to 7 are NOT computed here.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE OUT.json SCAN.jsonl ...
"""

import json
import sys
from collections import Counter

import numpy as np
import z3xz6_check_content as ct
import z3xz6_delta_fast as fa
import z3xz6_delta_model as dm
import z3xz6_search_y as sy
from scipy.optimize import linprog


def flat(x, single, y):
    """(is there a solution, U(1)s left)."""
    a = (x.q[single] @ x.u.T).T
    b = -(x.trace / np.abs(x.trace).max())
    n = a.shape[1]
    if linprog(np.zeros(n), A_eq=a, b_eq=b, bounds=(0, None)).status:
        return False, None
    on = [
        i for i in range(n) if -linprog(-np.eye(n)[i], A_eq=a, b_eq=b, bounds=(0, 1e4)).fun > 1e-6
    ]
    return True, len(x.u) - int(np.linalg.matrix_rank(a[:, on], tol=1e-6))


def study(r):
    """h and s are rebuilt from c, d, x: "216 h" of the scan is rounded and not exact for p = 3, 6."""
    fr = dm.Frame(r["type"], "B" if r["type"] == 0 else None)  # type 0 was scanned from case B
    h = fr.shift(r["c"], fa.TwoParts(fr).rows[r["d"]]) + (0, 1, -1)[r["lift"]] * fr.w
    m = dm.Model(fr, h, fr.shift(r["x"]), r["kappa"])
    v = sy.clean(m.vectors()[0], m.case)[0]
    x = sy.Spec(*sy.fields(m), v)
    assert sy.fingerprint(x) == r["fp"]
    co, out = np.array(r["co"]).T, []
    for s in r["Y"]:
        if s["free"] or abs(s["kY"] - 10 / 3) > 1e-4:
            continue
        y = np.array(s["y"])
        lab = np.round(np.column_stack([x.q @ co, 6 * x.q @ y]), 3)
        assert np.abs(v @ y).max() < 1e-6 and abs(x.trace @ (x.u @ y)) < 1e-4
        c = Counter()
        for t in np.unique(lab[:, 3]):
            k = lab[:, 3] == t
            for w, n in ct.multiplets(
                [(*map(int, a), 0) for a in lab[k, :3]], x.n[k].tolist()
            ).items():
                c[(*w[:3], float(t) + 0.0)] += n
        q = c[0, 1, 1, 1.0] - c[1, 0, 1, -1.0] or c[1, 0, 1, 1.0] - c[0, 1, 1, -1.0]
        assert abs(q) == 3
        pairs, net = {}, {}
        both = {*c, *((w[1], w[0], w[2], -w[3] + 0.0) for w in c)}
        for w in both:
            n = c[w]
            b = (w[1], w[0], w[2], -w[3] + 0.0)
            if w == (0, 0, 0, 0.0) or w < b:
                continue
            pairs[w] = n // 2 if w == b and w[2] == 1 else n if w == b else min(n, c[b])
            net[w] = 0 if w == b else n - c[b]
        assert sorted(abs(n) for n in net.values() if n) == [3] * 5, net
        single = np.abs(lab).max(1) < 1e-3
        # not the zero weights of weak triplets and octets
        sm = v[np.abs(v @ co).max(1) > 1e-3]
        have = {tuple(np.round(a, 3) + 0.0) for a in x.q}
        for i in np.flatnonzero(single):
            single[i] = not any(tuple(np.round(x.q[i] + a, 3) + 0.0) in have for a in sm)
        ok, left = flat(x, single, y)
        out.append(
            {
                "extras (one Higgs pair removed)": sum(pairs.values()) - 1,
                "pairs": {str(w): n for w, n in pairs.items() if n},
                "colour singlets of fractional charge": sum(
                    n for w, n in pairs.items() if w[0] == w[1] == 0 and (w[3] - 3 * w[2]) % 6
                ),
                "singlets": int(x.n[single].sum()),
                "U(1) D-terms solvable": ok,
                "U(1)s left": left,
            }
        )
    return out


def main(out, *paths):
    seen, rows = set(), []
    for p in paths:
        for line in open(p, encoding="utf8"):
            r = json.loads(line).get("Y")
            if not r or not r["Y"] or (r["fp"], tuple(r["frame"])) in seen:
                continue
            seen.add((r["fp"], tuple(r["frame"])))
            z = study(r)
            if z:
                keep = (
                    "type",
                    "lift",
                    "kappa",
                    "group",
                    "frame",
                    "fp",
                    "full",
                    "fields",
                    "c",
                    "d",
                    "x",
                )
                rows.append({k: r[k] for k in keep} | {"co": r["co"], "Y": r["Y"], "readings": z})
                print(r["type"], r["group"], r["frame"], r["fp"], json.dumps(z), flush=True)
    with open(out, "w", encoding="utf8") as f:
        json.dump(rows, f)


if __name__ == "__main__":
    main(*sys.argv[1:])
