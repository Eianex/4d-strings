# ruff: noqa: E501
"""Exact sum of a covector y (n = 0) over the neutral fields when H_u is protected (mu-nogo, third part).

For every charge y with Green-Schwarz at levels (2, 2, 10/3) and three families, with m = y(H_u) + y(H_d) and
  Du, Dd   minus the charge of the determinants of the up and down matrices enlarged with the heavy pairs,   P8, PW, PL  the same for octets, weak triplets and H_u L pairs,
  N        the sum of the charges the three singlets of L H_u N would have, -(sum of the three light L) - 3 y(H_u):
      sum of y over the neutral fields  =  N - 7 m - 3 Du - 2 Dd - 10 P8 + PL + PW / 2        (contents whose charged fields are Q, u, d, L, e, their conjugates, octets, weak triplets)
All of Du, Dd, P8, PW, PL are >= 0 when the matrices are complete. Checked in whole numbers on every covector of the certificates.
Run: python FILE CACHE.jsonl SETS.jsonl
"""

import json
import sys
from fractions import Fraction as Fr

import zero_scan as zs

KNOWN = {t for x in (zs.Q, zs.U, zs.D, zs.L, zs.E) for t in (x, zs.bar(x))} | {(1, 1, 0, 0), (0, 0, 2, 0), zs.ONE}


def main(cache, sets):
    rows = {}
    for s in map(json.loads, open(sets, encoding="utf8")):
        rows[s["key"]] = s
    good = n = low = 0
    other, bad, trace = [], [], 0
    for c in zs.cache(cache, set(rows)):
        s = rows.pop(c.key, None)
        if s is None:
            continue
        if set(c.set) - KNOWN or c.eat:
            other.append(c.key)
        at = {x: i for i, x in enumerate(c.name)}
        h, j = at[s["H_u"]], at[s["H_d"]]
        for y in {tuple(v) for v in s["covectors"].values()}:
            k = c.qi.shape[1]
            assert not any(y[k:])
            v = [int(sum(int(a) * b for a, b in zip(q, y[:k], strict=True))) for q in c.qi]
            t = lambda *ts: sum(v[i] for x in ts for i in c.st(x))  # noqa: B023, E731
            m = v[h] + v[j]
            du = -(t(zs.Q, zs.U, zs.bar(zs.Q), zs.bar(zs.U)) + 3 * v[h])
            dd = -(t(zs.Q, zs.D, zs.bar(zs.Q), zs.bar(zs.D)) + 3 * v[j])
            p8, pw = -2 * t((1, 1, 0, 0)), -2 * t((0, 0, 2, 0))
            # any three of the L other than H_d stand for the light ones: only the sum of N - with PL + N - matters
            pl_n = -t(zs.L) - t(zs.HU) + v[h] + v[j] - 3 * v[h]  # N + PL
            left = t(zs.ONE)
            right = pl_n - 7 * m - 3 * du - 2 * dd - 10 * p8 + Fr(pw, 2)
            tr = sum(int(a) * b for a, b in zip(c.ti, y[:k], strict=True))
            a3 = 2 * t(zs.Q, zs.bar(zs.Q)) + t(zs.U, zs.bar(zs.U), zs.D, zs.bar(zs.D)) + 6 * t((1, 1, 0, 0))
            trace += tr == 6 * a3
            n += 1
            if c.key in other:
                continue
            good += left == right
            low += left < 0
            if left != right:
                bad.append((c.key, left, str(right)))
    print(n, "covectors; Tr y = 6 A3 in", trace, "; contents with other charged fields or eaten pairs:", len(other), "; identity holds in", good, "; sum < 0 in", low, "; fails", bad[:10], len(bad))


if __name__ == "__main__":
    main(*sys.argv[1:])
