"""Exact certificates for local-larger-groups.

`su3 ROW ...`  models whose hidden group is one SU(3) with triplets only: D = 0 has a solution if
  and only if - Tr u is a positive combination of the U(1) charges of the invariants 1, 3 3bar,
  3 3 3 and 3bar 3bar 3bar (three different fields). Exact simplex: a solution or a Farkas vector.
`light ROW KMAX`  least k of the types without full rank at k = 4, with all the singlets.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE MODE SPECTRA TABLE FLAT ...
"""

import itertools
import json
import sys
from collections import Counter, defaultdict

import larger_groups_deep as ld
import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_flat as fl
import z3xz6_sib_deep as dp
import z3xz6_sib_flat as sf
from larger_groups_flat import Model


def su3(spectra, table, flat, *rows):
    want = {tuple(r["model"]): r for r in ld.todo(table, flat, rows)}
    for line in open(spectra, encoding="utf8"):
        d = json.loads(line) if line[:20].split('"')[3] in {k[0] for k in want} else None
        r = d and want.get((d["name"], d["torsion"], d["lift"]))
        if not r:
            continue
        m = Model(d, r)
        h = m.r[m.hid]
        assert [n for n, _, _ in ct.factors(h)] == ["A2"]
        s = ct.simple_roots(h)
        co = 2 * s / (s**2).sum(1)[:, None]
        by = defaultdict(Counter)
        for i in np.flatnonzero(m.neutral):
            w = np.round(m.q[i] @ co.T).astype(int)
            by[tuple(int(a) for a in m.ui[i])][tuple(w.tolist())] += int(m.n[i])
        one, three, bar = [], [], []
        for u, c in by.items():
            t, b = c.pop((1, 0), 0), c.pop((0, 1), 0)
            assert c.pop((-1, 1), 0) == t + 0 and c.pop((1, -1), 0) == b
            assert c.pop((0, -1), 0) == t and c.pop((-1, 0), 0) == b
            one += [u] * c.pop((0, 0), 0)
            assert not c, c
            three += [u] * t
            bar += [u] * b
        inv = {u for u in one if any(u)}

        def add(*x, inv=inv):
            v = tuple(map(sum, zip(*x, strict=True)))
            if any(v):
                inv.add(v)

        for a, b in itertools.product(three, bar):
            add(a, b)
        for x in (three, bar):
            for t in itertools.combinations(x, 3):
                add(*t)
        ans, x = sf.simplex([list(u) for u in inv], [-t for t in m.tr])
        op = sf.simplex([list(u) for u in inv], list(m.tr))[0]
        print(r["row"], r["model"], "singlets", len(one), "3", len(three), "3bar", len(bar),
              "invariants", len(inv), "| D = 0:", ans, "| opposite sign:", op,
              "| Farkas" if ans == "no" else "|", [str(a) for a in x][:14])  # fmt: skip


def light(spectra, table, flat, row, t, lift, kmax, *types):
    ld.adapt()
    for r in ld.todo(table, flat, [row]):
        if r["model"][1:] != [int(t), int(lift)]:
            continue
        x = fl.Flat(dp.register(r))
        for w in types:
            print(row, t, lift, w, "all singlets", x.ranks(x.s, int(kmax), [w]), flush=True)


if __name__ == "__main__":
    {"su3": su3, "light": light}[sys.argv[1]](*sys.argv[2:])
