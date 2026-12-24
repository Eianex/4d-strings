"""Test 3 (cubic up matrix) for one model of data/det192_36_1527_model.json.

Fields from the code of det192-check; rules, couplings, masses and forces from det192-tests.
  cubic MODEL          cubic Q u H_u: neutral and allowed monomials, up tensor, best direction,
                       cubic rank of the pairs, hidden factors; the same with index-audit's fields
  exact MODEL          neutral Yukawa triples in exact integers, charges alone
  first MODEL N        lowest orders of Q u H_u S^k, k <= N - 3, by selection rules only
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;X python FILE MODE MODEL ...
X: scripts of local-det192-check 6b4c56fa, local-det192-tests 54285925, local-index-audit d3d6a99b
"""

import json
import sys
from collections import Counter
from pathlib import Path

import det192_tests_rules as ru
import det192_tests_scan as sc
import det192_tests_vacuum as va
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
WORK = Path("local/h")


def fields(name):
    """ru.Fields of the model from the independent spectrum, with its stored D-flat point."""
    d = WORK / "check"
    d.mkdir(parents=True, exist_ok=True)
    (d / "det192_check_models.json").write_text((DATA / "det192_36_1527_model.json").read_text())
    r = json.loads((DATA / f"det192_36_1527_vev_{name.replace(':', '_')}.json").read_text())
    (d / "det192_check_vevs.json").write_text(json.dumps([r]))
    return ru.from_check(ru.Right(), name, d)


def cubic(name):
    row = json.loads((WORK / f"row{name.replace(':', '_')}.json").read_text())
    for tag, f in (("own fields", fields(name)), ("index-audit fields", sc.from_audit(
            ru.Right(), WORK, row))):
        rec, vac, inv = sc.study(f)
        print(tag, json.dumps(rec, default=float), flush=True)
        good, other = ru.monomials3(f)
        lab = [tuple(x) for x in vac.lab.tolist()]
        c = Counter()
        for ok, ms in ((True, good), (False, other)):
            for m in ms:
                c[ok, tuple(sorted(lab[i] for i in m[:3]))] += 1
        want = [(1, 0, 1, 1), (-1, 0, 0, -4), (0, 0, -1, 3)]
        print("  Q u H: allowed", c[True, tuple(sorted(want))], "neutral but forbidden",
              c[False, tuple(sorted(want))])
        print("  Q, u, H_u by sector", [dict(Counter(int(f.k[i]) for i, x in enumerate(lab)
                                                     if x == t)) for t in want])


def exact(name):
    """Neutral triples of the Yukawa types in exact integers, from the charges alone: no sector,
    H-momentum or P_R rule. Types by the labels of det192_check_breaking (all weights)."""
    import det192_check_breaking as br
    import det192_check_spectrum as sp
    sp.DATA = DATA / "det192_36_1527_model.json"
    m = sp.Model(name)
    tot = m.summary()
    em = br.Embedding(m)
    y = {}
    for p in tot:
        t = em.label(p)
        y.setdefault((int(t[3]), t[2] % 2), set()).add(p)
    # (6Y, 2T mod 2): weights of colour triplets and singlets differ in 6Y mod 6
    kind = {"Q": (1, 1), "u": (-4, 0), "d": (2, 0), "L, Hd": (-3, 1), "Hu": (3, 1), "e": (6, 0),
            "D": (-2, 0)}
    print(name, {k: len(y.get(v, ())) for k, v in kind.items()}, "different weights")
    for a, b, c in (("Q", "u", "Hu"), ("Q", "d", "L, Hd"), ("L, Hd", "e", "L, Hd"),
                    ("u", "d", "d"), ("Q", "Q", "D")):
        A, B, C = (y.get(kind[z], set()) for z in (a, b, c))
        n = sum(tuple(-i - j for i, j in zip(p, q, strict=True)) in C for p in A for q in B)
        print("  neutral weight triples", a, "x", b, "x", c, ":", n, flush=True)


def first(name, top=6):
    """Monomials Q u H_u S^k (S: any field of zero Standard Model weight) by order: neutral under
    the 22 charges, and allowed by the sector, H-momentum and P_R rules. Necessary conditions."""
    import det192_tests_orders as od
    f = fields(name)
    vac = va.Vacuum(f, v=f.vev)
    o = od.Orders(f, vac)
    o.s = np.flatnonzero((vac.lab == 0).all(1))
    heads = od.heads(vac, va.TYPES["Q"], (-1, 0, 0, -4), (0, 0, -1, 3))
    for k in range(1, top - 2):
        n = ok = 0
        pairs = set()
        for h in heads:
            rows = o.match(h, k)
            n += len(rows)
            r = o.rules(h, rows) if len(rows) else []
            ok += len(r)
            if len(r):
                pairs.add(h)
        print(name, "order", k + 3, "neutral", n, "allowed by all rules", ok,
              "| (Q, u, H_u) weight states that couple", len(pairs), "of", len(heads),
              "| Q", len({h[0] for h in pairs}),
              "u", len({h[1] for h in pairs}), "H_u", len({h[2] for h in pairs}), flush=True)


def main():
    if sys.argv[1] == "first":
        first(sys.argv[2], int(sys.argv[3]))
    if sys.argv[1] == "exact":
        exact(sys.argv[2])
    if sys.argv[1] == "cubic":
        cubic(sys.argv[2])


if __name__ == "__main__":
    np.set_printoptions(precision=3, suppress=True)
    main()
