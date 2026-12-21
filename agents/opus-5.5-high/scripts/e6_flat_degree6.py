"""Do the flat directions of e6_flat_directions.py survive degree 6? (R6013)

Degree-6 terms with three theta^1 and one theta^3 field are filtered with `right_momentum_ok`.
Those with 3 + 3 or 6 + 0 twisted fields are not covered by that rule and are kept as if present,
which is conservative for flatness and optimistic for masses (both are reported apart).
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_flat_degree6.py [--all-shifts]
"""

import itertools
import sys

import e6_flat_directions as fd  # also sets the path of exotics
import exotics as ex
import numpy as np

from strings4d import e6_three_three_one as m


def degree6(model, classes, names):
    """[(term, covered)]: nonvanishing degree-6 terms with at most two fields outside names."""
    fs, rng, out = model.fs, np.random.default_rng(1), []
    names = set(names)
    for c in ex.allowed_multisets(fs, 6):
        if sum(fs[i].name not in names for i in c) > 2:
            continue
        tw = [fs[i] for i in c if fs[i].tw == 1]
        n3 = sum(fs[i].tw == 3 for i in c)
        covered = not tw or (len(tw) == 3 and n3 == 1)
        if tw and covered:
            k = [classes[int(f.name[1])][int(f.name.split("_")[1])] for f in tw]
            if not m.right_momentum_ok(tuple(sorted(x[0] for x in k)),
                                       tuple(sorted(x[1] for x in k)),
                                       m.net_steps([fs[i].r for i in c]), 3):
                continue
        out += [(t, covered) for t in ex.contractions(fs, c) if ex.nonvanishing(fs, t, rng)]
    return out


def search(model, names, conds, want, groups):
    """Largest V, then subsets of its family antitriplets, with the fewest unbroken U(1)."""
    v = fd.solve(model, names, conds, want=want, groups=groups)
    if v is None:
        return None
    fam = [f"X{model.f}_{i}" for i in range(9)]
    single = [n for n in v if n not in fam]
    best = None
    for k in (6, 5, 4, 3):
        for sub_f in itertools.combinations(fam, k):
            s = set(single) | set(sub_f)
            if any(c <= s for c in conds):
                continue
            vals, sub = fd.full_d_flat(model, s)
            if sub is not None:
                n = fd.unbroken(sub)
                if best is None or n < best[0]:
                    best = (n, sorted(s), vals)
                if n == 1:
                    return best
    return best


def main(all_shifts=False):
    sym, tab = m.load_symmetry(), m.load()
    for key in (tab if all_shifts else [ex.CANON]):
        model = fd.build(key)
        cats = model.vev_categories()
        names = [x for k, v in cats.items() if k != "W3" for x in v]
        six = degree6(model, m.right_classes(sym, tab[key], sym["shifts"][key]["h"]), names)
        model.terms[6] = [t for t, _ in six]
        conds = fd.f_conditions(model, names)
        print("\n==", key, "degree-6 terms", len(six), "minimal conditions", len(conds))
        fam = [f"X{model.f}_{i}" for i in range(9)]
        neutral = cats["S3n"] + cats["M"]
        plus = [n for n in cats["U2s"] if frozenset(["M_0", n]) not in conds]
        for title, want, groups in (
                ("U2, neutral singlet, family breaking", plus, [neutral, fam]),
                ("the same with the weak adjoint", plus, [neutral, fam, cats["Aw"]]),
                ("neutral singlet and family breaking only", [], [neutral, fam])):
            r = search(model, names, conds, want, groups)
            print(title, "->", "none" if r is None else (r[0], " ".join(r[1])))
            if r:
                print("   ranks deg 3, 4, 5, 6:", ex.ranks(model, r[1], [3, 4, 5, 6], check=True))
                keep = model.terms[6]
                model.terms[6] = [t for t, ok in six if ok]
                print("   same, covered terms only:", ex.ranks(model, r[1], [(3, 4, 5, 6)]),
                      flush=True)
                model.terms[6] = keep


if __name__ == "__main__":
    main("--all-shifts" in sys.argv)
