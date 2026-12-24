# ruff: noqa: E501
"""The "least v" table of a2cubed-two-loops with vevs in 1/sqrt(alpha') (units-rerun).

Every type stays at or below the geometric mean over its copies of min(M_s, e^SHIFT M_s v^k); only the gap changes.
Old rule: total orders 22, 17, 14, 3, 5 of d, L, e, sextet, triplet. New rule: the same totals shared among the copies,
because a copy with e^SHIFT v^k > 1 stops at M_s.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;FOLDER_OF_a2cubed_two_loops python FILE [equal] PUBLISHED.json OUT.json
"""

import json
import sys
from math import log

import a2cubed_two_loops_heavy as h
import a2cubed_units as un
import numpy as np

# d and e: a2cubed_28_challenge_sizes.json. L: that table gives 18 (1 1 1 1 3 3 4 4), the published run used 17; only the
# number of copies with k = 1 matters here, and it is four in both.
COPIES = {"d": [1, 1, 2, 2, 2, 3, 3, 4, 4], "L": [1, 1, 1, 1, 3, 3, 3, 4], "e": [1, 1, 2, 2, 2, 3, 3], "6": [3], "T": [5]}


def gap(ks, v, shift):
    return float(np.mean([max(0.0, k * log(1 / v) - shift) for k in ks]))


def capped(ms, v, d, ks, shift, content=h.M28):
    """h.capped with the new gap."""
    m = h.Heavy(ms, content=content, floors={"6": 2.5e3, "d": d})
    m.xmin = 4 * h.pi / 1.5**2
    m.gap = np.array([0.0, *(gap(ks[t], v, shift) for t in m.names[1:])])
    top = m.end(10.0) - m.gap
    best = None
    for x in (7.0, 10.0, 13.0):
        for u in (0.0, 0.5, 1.0):
            t = m.lo + u * np.maximum(np.minimum(m.hi, top) - m.lo, 0)
            s = m.solve1(None, np.r_[x, t], None)
            if s and (best is None or s[0] < best[0]):
                best = s
        if best and best[0] <= 1e-3:
            break
    return m, best or (9.0, np.r_[10.0, m.lo])


def least(ms, d, ks, shift):
    lo, hi, ok = 0.05, 1.0, None
    for _ in range(9):
        v = (lo + hi) / 2
        m, (f, z) = capped(ms, v, d, ks, shift)
        if f <= 1e-3:
            hi, ok = v, h.gev(m.names, z)
        else:
            lo = v
    return round(hi, 3), ok


def main(published, out):
    ks = COPIES
    assert {t: sum(v) for t, v in ks.items()} == h.TOTAL and all(len(v) == h.M28[t] for t, v in ks.items())
    old = json.load(open(published, encoding="utf8"))["challenge"]
    res = {"orders of the copies": ks}
    for ms in h.GRID[12:19]:
        r = res[f"{ms:.1e}"] = {}
        for d in (1e16, 1e15):
            r[f"d >= {d:.0e}: least v, published"] = old[f"{ms:.1e}"][f"d >= {d:.0e}: least v"][0]
            r[f"d >= {d:.0e}: least v, old unit"] = least(ms, d, ks, 0.0)[0]
            r[f"d >= {d:.0e}: least v, new unit"] = least(ms, d, ks, un.SHIFT)
        for v in (0.2, 0.25, 0.3, 0.4):
            m, (f, z) = capped(ms, v, 1e16, ks, un.SHIFT)
            r[f"d >= 1e+16, v = {v}: miss old, new"] = [old[f"{ms:.1e}"][f"d >= 1e+16, v = {v}"]["miss"], round(f, 4), h.gev(m.names, z)]
        print(f"{ms:.1e}", json.dumps(r), flush=True)
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo, indent=1)
            fo.write("\n")


def equal(published, out):
    """The other natural rule of that report: every type AT c e^SHIFT M_s eps^k (at most M_s), c in 1/3..3, d >= 1e16."""
    old = json.load(open(published, encoding="utf8"))["orders"]
    res = json.load(open(out, encoding="utf8"))
    for ms in h.GRID[12:19]:
        row = [old[f"{ms:.1e}"]["D"]["c in [1/3, 3]: miss, eps"]]
        for shift in (0.0, un.SHIFT):
            best = (9e9,)
            for u in np.linspace(log(0.05), 0, 25):
                m = h.Heavy(ms, floors=h.FLOORS["D"])
                k = np.array([h.ORDER[t] for t in m.names[1:]])
                end = float(m.end(10.0))
                m.lo[1:] = np.maximum(m.lo[1:], np.minimum(end, end + shift + k * u - log(3)))
                m.hi[1:] = end + shift + k * u + log(3)
                if (m.lo > m.hi).any() or (m.lo[1:] > float(m.end(12.0))).any():
                    continue
                s = m.solve(z=np.r_[10.0, m.lo[0], np.minimum((m.lo[1:] + m.hi[1:]) / 2, m.end(12.0))])
                if s and s[0] < best[0]:
                    best = s[0], h.exp(u), h.gev(m.names, s[1])
            row.append([round(best[0], 3), round(best[1], 3), best[2]])
        res[f"{ms:.1e}"]["masses equal to c U eps^k: published, old unit, new unit (miss, eps, at)"] = row
        print(f"{ms:.1e}", json.dumps(row), flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=1)
        fo.write("\n")


if __name__ == "__main__":
    (equal if sys.argv[1] == "equal" else main)(*sys.argv[-2:])
