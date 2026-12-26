# ruff: noqa: E501
"""Second count of the products parity x triality in the wide contents (task wide-hexality), and what the invariant singlets leave unbroken.

`second KEYS`  characters of a2cubed_filters_all.characters (branch a2cubed-filters-91: other labels, other extraction of the charges; only the 91);
               the products are counted here on its charge lattice (vectors that eat a Higgs doublet are not subtracted). Prints parities, trialities, products with three equal families and all pairs massive,
               and the rank that the invariant singlets reach (needed: gauge rank - 4), without any use of the Fayet-Iliopoulos sign.
`left DEFS SCAN KEY`  for every product with good charges of SCAN: integer rank of ALL invariant neutral fields, and whether baryon number or B - L
               (modulo hypercharge) is a combination of the U(1)s that annihilate them; charges of every neutral field under that U(1).
"""

import itertools
import json
import sys
from collections import Counter

import numpy as np


def second(keys):
    import a2cubed_check_models as cm
    import a2cubed_filters_all as fa
    import a2cubed_filters_second as se
    for key in keys.split(","):
        c = se.case(key)[0]
        ty = fa.types(c)
        two = [x for x, h, el in fa.characters(c, 2) if (h, el) == (1, 0)]
        three = [x for x, h, el in fa.characters(c, 3) if (h, el) in ((1, 2), (2, 1))]
        fam = {(0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 0, 6), (0, 0, 1, -3)}
        bar = lambda t: (t[1], t[0], t[2], -t[3])  # noqa: E731
        good, ranks, nohiggs = 0, Counter(), 0
        for a, b in itertools.product(two, three):
            v = (3 * (c.co @ a) + 2 * (c.co @ b)) % 6
            ok, k = True, {}
            for t in {*ty, *map(bar, ty)}:
                if not any(t) or (bar(t) in fam and t not in fam):
                    continue
                z = np.bincount(v[ty.get(t, [])], minlength=6) - np.bincount((-v[ty.get(bar(t), [])]) % 6, minlength=6)
                ok = (z.max() == 3 and np.abs(z).sum() == 3) if t in fam else not z.any()
                k[t] = int(z.argmax())
                if not ok:
                    break
            if ok:
                hu = (-k[0, 1, 1, 1] - k[1, 0, 0, -4]) % 6
                if hu not in v[ty[0, 0, 1, 3]] or -hu % 6 not in v[ty[0, 0, 1, -3]]:   # no Higgs doublet with the charge of the Yukawa couplings
                    nohiggs += 1
                    continue
                good += 1
                ev = [i for _, i in c.neutral if not v[i]]
                ranks[c.rk - 4 - int(np.linalg.matrix_rank(c.a[ev], 1e-8) if ev else 0)] += 1
        print(key, "parities", len(two), "trialities", len(three), "products", len(two) * len(three), "good", good, "good but for the missing Higgs", nohiggs, "U(1) that no invariant singlet breaks: characters", dict(sorted(ranks.items())), round(cm.memory()), "MB", flush=True)


def left(defs, scan, key):
    import a2cubed_proton_sym as ps
    import a2cubed_rank_fields as rf
    ms = json.load(open(defs, encoding="utf8"))["models"]
    row = [m["key"] for m in ms].index(key)
    rec = next(r for r in map(json.loads, open(scan, encoding="utf8")) if r["row"] == row)
    g = ps.Group(rf.load(defs, row, *ms[row]["order, torsion"]))
    free = [k for k, d in enumerate(g.div) if d == 0]
    q = np.array([[int(v) for v in r] for r in g.co], float)[:, free]
    s = np.array(g.s)
    names = {ps.Q: ("Q", 0, 0), ps.U: ("u", -1, -1), ps.D: ("d", 1, 1), ps.E: ("e", 2, 1), ps.L: ("L", -1, 0), ps.HU: ("Hu", 1, 1)}
    tab, neut = Counter(), {}
    for z in rec["hexality"]["found"]:
        c6 = np.array([int(v) for v in z["chi6"]], dtype=object)
        ph = np.array([int(v) % 6 for v in g.co @ c6])
        on = s[ph[s] == 0]
        rank = len(ps.echelon([[int(v) for v in g.co[i][free]] for i in on]))
        sv = np.linalg.svd(q[on])
        null = sv[2][int((sv[1] > 1e-8 * sv[1][0]).sum()):]
        assert len(null) == len(free) - rank
        x = np.c_[q @ null.T, [t[3] for t in g.type]]   # labels are taken modulo hypercharge with the first Q neutral: a multiple of 6 Y is free
        # light families: charges of net number three, chosen among the fields whose hexality phase is that of the family
        want = {t: z["charges / 6"][n if n != "Hu" else "Hu"] for t, (n, *_) in names.items()}
        found = []
        for name, j in (("B", 1), ("B - L", 2)):
            cand = []
            for t, (_, *y) in names.items():
                rows = [i for i in g.set[t] if ph[i] == want[t]]
                cand.append((rows, y[j - 1], 1 if t == ps.HU else 3))
            # least squares on the fields of a type that the solution itself selects: start from every triple of the type with fewest fields
            sol = fit(x, cand)
            if sol is not None:
                found.append(name)
                ch = x @ sol
                key2 = name, tuple(sorted(Counter(int(round(6 * v)) / 6 for v in ch[s]).items()))
                neut[key2] = neut.get(key2, 0) + 1
        tab[z["D"], len(null), " and ".join(found) or "neither"] += 1
    print(key, "products with good charges", sum(tab.values()))
    for k, n in sorted(tab.items()):
        print("  D = 0", k[0], "| U(1) that no invariant neutral field breaks:", k[1], "| contains", k[2], ":", n)
    for (n, c), m in sorted(neut.items(), key=lambda v: -v[1])[:12]:
        print("  ", n, "charges of all neutral fields", c, "in", m)


def fit(x, cand):
    """c with x[i].c = y for at least the wanted number of fields of every type, or None. Search over distinct charge vectors, type by type."""
    k = x.shape[1]

    def go(level, a, b):
        if level == len(cand):
            c = np.linalg.lstsq(np.array(a), np.array(b), rcond=None)[0]
            return c
        rows, y, need = cand[level]
        groups = {}
        for i in rows:
            groups.setdefault(tuple(np.round(x[i], 10)), []).append(i)
        gs = list(groups)
        for m in range(1, min(need, len(gs)) + 1):
            for cc in itertools.combinations(gs, m):
                if sum(len(groups[v]) for v in cc) < need:
                    continue
                aa, bb = [*a, *cc], [*b, *([y] * m)]
                c = np.linalg.lstsq(np.array(aa), np.array(bb), rcond=None)[0]
                if np.abs(np.array(aa) @ c - bb).max() < 1e-6:
                    r = go(level + 1, aa, bb)
                    if r is not None:
                        return r
        return None
    return go(0, [], []) if k else None


if __name__ == "__main__":
    {"second": second, "left": left}[sys.argv[1]](*sys.argv[2:])
