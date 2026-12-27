"""Mass ranks of the vector-like states with exact right-moving momentum conservation (R6010).

Reuses agents/opus-5.5-high/exotics/exotics.py (charge, point group, H-momentum and su(3)^3) and
drops every term with theta^1 fields that violates `right_momentum_ok`. Up to degree 5 all such
terms have exactly three theta^1 fields and one theta^3 field. Terms without theta^1 fields are
kept as they are. Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_exotics_momentum.py
"""

import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "exotics"))
import exotics as ex  # noqa: E402

from strings4d import e6_three_three_one as m  # noqa: E402


def allowed(fs, classes):
    """The exact right-momentum rule for one multiset of fields (R6008, extended in R6016)."""
    cl = [classes[int(f.name[1])][int(f.name.split("_")[1])] for f in fs if f.tw == 1]
    return m.right_momentum_ok(
        tuple(sorted(c[0] for c in cl)), tuple(sorted(c[1] for c in cl)),
        m.net_steps([f.r for f in fs]), len(fs) - 3, sum(f.tw == 3 for f in fs))


def filter_terms(model, classes):
    seen = {}
    before, after = Counter(), Counter()
    for d, terms in model.terms.items():
        for t in terms:
            if t.slots not in seen:
                seen[t.slots] = allowed([model.fs[i] for i in t.slots], classes)
            before[d] += 1
            after[d] += seen[t.slots]
        model.terms[d] = [t for t in terms if seen[t.slots]]
    return before, after


def main(all_shifts=False):
    sym, tab = m.load_symmetry(), m.load()
    for key in (tab if all_shifts else [ex.CANON]):
        t = tab[key]
        model = ex.Model(t, t["witnesses"][0], 5)
        cats = model.vev_categories()
        print(key, "terms by degree (before, after):",
              *filter_terms(model, m.right_classes(sym, t, sym["shifts"][key]["h"])))
        every = [x for v in cats.values() for x in v]
        flat = [x for x in every if x not in cats["W3"]]
        for title, on in (("3A all vevs", every), ("3B without W3", flat)):
            print(title, ex.ranks(model, on, [3, 4, 5], check=True), flush=True)


if __name__ == "__main__":
    main("--all-shifts" in sys.argv)
