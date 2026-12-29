# ruff: noqa: E501
"""The R characters of the seven A2^3 strings with supersymmetry broken: how many powers of m_S / M the missing masses and the proton operators cost (task light-masses).

Class s = w (1 - k): k powers (light_masses_orders.py).  Light states: W gives mass to every pair it can (massless() of generic_count_sets.py); mu from K.  Kept: characters whose only light pair is the Higgs pair.
powers of the masses: powers();  p = least k(lambda') + k(lambda'') of the exchange of a d scalar with the same light d class:  amplitude x^p / m_S^2, x = m_S / M, so
p = 1 needs a large m_S, p >= 2 does not depend on m_S or falls with it.  Also least k of QQQL, uude, L H_u of the light leptons, and the identity k(uude) + k(QQQL) = k(up) + k(up') + k(down) + k(lepton) - 2 k(mu) mod 3.
Run: python FILE OUT.json KEY LABELS.pkl CLASSES.pkl [KEY LABELS CLASSES ...]
"""

import itertools
import json
import pickle
import sys
from collections import Counter

import numpy as np
from generic_count_lib import Model, reduce
from generic_count_sets import Count


def spread(c):
    return [np.array(v) for v, n in sorted(c.items()) for _ in range(n)]


def powers(t):
    """Powers of m_S / M of the three masses of a 3 x 3 matrix with entries x^k: differences of the least totals of k over matchings of 1, 2 and 3 entries (9 = absent).
    The entries alone do not say it: two entries with k = 1 can give one mass of order one and the other of order x^2."""
    tot = [0]
    for n in (1, 2, 3):
        tot.append(min(sum(t[a][c] for a, c in zip(i, j, strict=True)) for i in itertools.combinations(range(3), n) for j in itertools.permutations(range(3), n)))
    return [b - a for a, b in itertools.pairwise(tot)]


def main(out, *files):
    res = {}
    for key, labels, classes in itertools.batched(files, 3):
        ct = Count(Model(labels))
        m, rows, seen = ct.m, [], Counter()
        with open(classes, "rb") as h:
            recs = pickle.load(h)
        for i, r in enumerate(recs):
            b = m.lattice(ct.neu[r["on"]])
            red = lambda v, b=b: reduce(b, v)  # noqa: E731
            of = {red((1 - k) * m.t): k for k in range(3)}
            lost, light = ct.massless(b)
            seen["characters"] += 1
            if len(of) < 3 or any(v for k, v in lost.items() if k in "Qude") or lost["L"] != 1:
                continue
            seen["one light Higgs pair only"] += 1
            k = lambda *v, of=of, red=red: of.get(red(sum(v)), 9)  # noqa: E731
            f = {t: spread(light[t]) for t in ("Q", "u", "d", "e", "L", "H")}
            if any(len(f[t]) != 3 for t in "Qude") or len(f["L"]) != 4 or len(f["H"]) != 1:
                seen["not three families in the count"] += 1
                continue
            hu = f["H"][0]
            hd = [j for j, z in enumerate(f["L"]) if k(hu, z) == 1]
            if not hd:
                seen["mu not from K"] += 1
                continue
            hd = f["L"].pop(hd[0])
            y = {"up": [[k(a, c, hu) for c in f["u"]] for a in f["Q"]], "down": [[k(a, c, hd) for c in f["d"]] for a in f["Q"]], "leptons": [[k(a, c, hd) for c in f["e"]] for a in f["L"]]}
            pw = {n: powers(t) for n, t in y.items()}
            di = range(3)
            lpp = {(z, w): min(k(u, f["d"][z], f["d"][w]) for u in f["u"]) for z in di for w in di if z != w}
            lp = {w: min(k(q, f["d"][w], a) for q in f["Q"] for a in f["L"]) for w in di}
            for a, b2, c, d in itertools.product(di, di, di, di):  # control of the identity
                z = [k(f["Q"][a], f["u"][a], hu), k(f["Q"][b2], f["u"][b2], hu), k(f["Q"][c], f["d"][c], hd), k(f["L"][d], f["e"][d], hd)]
                l1, l2 = k(f["Q"][a], f["Q"][b2], f["Q"][c], f["L"][d]), k(f["u"][a], f["u"][b2], f["d"][c], f["e"][d])
                assert max(*z, l1, l2) == 9 or (l1 + l2 - sum(z) + 2) % 3 == 0
            rows.append({"character": i, "powers of the masses": pw, "powers of the neutrinos (L L H_u H_u)": powers([[k(a, c, hu, hu) for c in f["L"]] for a in f["L"]]), "p of the d exchange": min(lp[w] + n for (_, w), n in lpp.items()), "least k of udd": min(lpp.values()), "least k of QdL": min(lp.values()),
                         "least k of QQQL": min(k(a, c, d, z) for a, c, d in itertools.combinations_with_replacement(f["Q"], 3) for z in f["L"]), "least k of uude": min(k(a, c, d, z) for a, c in itertools.combinations_with_replacement(f["u"], 2) for d in f["d"] for z in f["e"]),
                         "k of L H_u": sorted(k(a, hu) for a in f["L"])})
        res[key] = {"counts": seen, "rows": rows}
        print(key, dict(seen), flush=True)
        t = Counter((*(tuple(r["powers of the masses"][n]) for n in ("up", "down", "leptons")), r["p of the d exchange"], r["least k of QQQL"], r["least k of uude"], tuple(r["k of L H_u"]), tuple(r["powers of the neutrinos (L L H_u H_u)"])) for r in rows if max(map(max, r["powers of the masses"].values())) <= 1)
        print("   every mass with at most one power:", sum(t.values()), "of", len(rows), " d exchange p of all:", dict(Counter(r["p of the d exchange"] for r in rows)))
        for q, n in sorted(t.items(), key=lambda z: -z[0][3])[:8]:
            print("      powers up, down, leptons", q[:3], "p", q[3], "QQQL, uude", q[4:6], "L H_u", q[6], "neutrinos", q[7], ":", n)
    with open(out, "w") as h:
        json.dump(res, h)


if __name__ == "__main__":
    main(*sys.argv[1:])
