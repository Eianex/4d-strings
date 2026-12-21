"""Small-side H vetoes with the full massless charge catalogue."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement

import sympy as sp
from opus_b46_su9_flavor_monoid import rebuild
from opus_b46_su9_star_w18_isolated_support import expected_labels
from opus_b46_su9_w5_screens import helper


def external_types(saved):
    _, _, _, _, tab, w, _ = saved
    q, _ = helper(saved)
    fam = [(g, s, r) for (g, s, r), c in tab.items() if c["9"]]
    assert len(fam) == 9
    f = [
        (g, q(tuple(a + b for a, b in zip(w[5], s, strict=True))), tuple(x - F(1, 2) for x in r))
        for g, s, r in fam
    ]
    c = [
        (
            g,
            q(tuple(-sum(w[i][j] for i in (5, 6, 7)) for j in range(len(w[0])))),
            (F(-1, 2), 0, F(-1, 2)),
        )
        for g in ((3, 1), (3, 0))
    ]
    a = [
        (g, q(tuple(u - v for u, v in zip(w[8], w[5], strict=True))), (F(-1, 2), 0, F(-1, 2)))
        for g in ((3, 1), (3, 0))
    ]
    return f + c + a


def analyse(saved):
    d, _, _, st, _, w, _ = saved
    G = d[1]
    _, split = helper(saved)
    w0 = G * sp.Matrix(w[0])

    @cache
    def quotient(q):
        v, s = split(q)
        c = -18 * (sp.Matrix([v]) * w0)[0]
        assert c.is_Integer
        return s, int(c) % 9

    spinq = defaultdict(set)
    for g, ss in st.items():
        for q, r, _pl in ss:
            spinq[g, tuple(q)].add(tuple(r))
    table = defaultdict(set)
    for (g, q), rows in spinq.items():
        s, c = quotient(q)
        for r in rows:
            # N=1 spinor superpartners; other NS/R states are overincluded.
            x = F(r[0])
            H = tuple(F(v) for v in r[1:])
            if x == 0:
                chir = (F(-1, 2), *(a + F(1, 2) for a in H)) in rows
                anti = (F(1, 2), *(a - F(1, 2) for a in H)) in rows
                ds = ({0} if chir else set()) | ({1} if anti else set())
            elif x == F(-1, 2):
                chi = (0, *(a - F(1, 2) for a in H)) in rows and H != (F(-1, 2),) * 3
                ds = {1} if chi else {0, 1}
            elif x == F(1, 2):
                anti = (0, *(a + F(1, 2) for a in H)) in rows and H != (F(1, 2),) * 3
                ds = {0} if anti else {0, 1}
            else:
                ds = {0, 1}
            table[g, s, c].add((x, H, tuple(sorted(ds or {0, 1}))))
    types = external_types(saved)
    ext = [(g, *quotient(q), h) for g, q, h in types]
    names = [*(f"F{i}" for i in range(9)), "Cs", "Ct", "As", "Bt"]
    assert [c for g, s, c, h in ext] == [1] * 9 + [6] * 2 + [0] * 2
    labels = expected_labels()
    assert len(labels) == 960
    # all supports from the isolated W18 map
    pairs = set()
    for n, c, a in labels:
        nn = (*n, 4 - c, c, a, 2 - a)
        pairs |= {
            (i, j)
            for i, j in combinations_with_replacement(range(len(nn)), 2)
            if nn[i] and nn[j] and (i != j or nn[i] >= 2)
        }
    assert pairs == set(combinations_with_replacement(range(len(names)), 2))
    failures = []
    helicity_support = []
    kcounts = Counter()
    for i, j in sorted(pairs):
        g, s, c, h = ext[i]
        gg, ss, cc, hh = ext[j]
        key = (
            ((-g[0] - gg[0]) % 6, (-g[1] - gg[1]) % 2),
            tuple(-a - b for a, b in zip(s, ss, strict=True)),
            (-c - cc) % 9,
        )
        states = table[key]
        if states:
            print(
                "quotient candidate", names[i], names[j], key[0], key[2], sorted(states), flush=True
            )
        for k in (0, 1):
            for x, H, ds in states:
                if x.denominator != (1 if k == 0 else 2):
                    continue
                total = tuple(a + b + c + F(k, 2) for a, b, c in zip(h, hh, H, strict=True))
                if sum(abs(v) for v in total) > 1 - k:
                    continue
                # Check that a hypothetical chiral residue with internal scalar/fermion
                # has small-side degree at least two (large side generic ≥2).
                kcounts[(k, "H-survives")] += 1
                helicity_support.append((names[i], names[j], key[0], key[2], k, x, H, ds, total))
                if 1 - k in ds:
                    failures.append(helicity_support[-1])
    assert len(pairs) == 91 and not failures
    assert [(a, b, g, c, k, x, ds) for a, b, g, c, k, x, h, ds, H in helicity_support] == [
        ("Cs", "As", (0, 0), 3, 1, F(-1, 2), (1,)),
        ("Ct", "Bt", (0, 0), 3, 1, F(-1, 2), (1,)),
    ]
    print("H AND SPECTRUM PASS", kcounts, "number of distinct pair-types", len(pairs), flush=True)
    for e in helicity_support:
        print("SEW", e, flush=True)
    print("POTENTIAL SIMPLE MASSLESS CUBIC RESIDUES", failures, flush=True)
    return table, ext, helicity_support, failures


if __name__ == "__main__":
    data, _, _ = rebuild()
    analyse(data)
