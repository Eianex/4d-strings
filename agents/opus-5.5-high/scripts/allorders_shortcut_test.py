# ruff: noqa: E501
"""Do the own selection rules keep the hidden invariants that one multiplet forms alone (the determinant of a hidden bidoublet and the like)? (task allorders-scan, addendum)

The "hidden-spin shortcut" of a2cubed_51_check_rules.py (found by local-b565-second) drops them. Here: for every neutral multiplet with hidden charge, the products of its own
components of zero hidden weight and degree 2 to 4, and whether Content.product finds an invariant. A bidoublet must give one at degree 2.
Run in agents/opus-5.5-high: python scripts/FILE LABELS.pkl...
"""

import itertools
import sys
from collections import Counter

import e62f_set_rules as R

R.guard()
for path in sys.argv[1:]:
    c = R.Content(path, 0)
    found, kinds = Counter(), Counter()
    for i, m in enumerate(c.d["mult"]):
        if len(m["high"]) < 2 or any(m["types"][0]):
            continue
        comp = [c.at[i, h] for h in range(len(m["high"]))]
        kinds[str(m["hid"])] += 1
        for n in (2, 3, 4):
            if any(not c.hidden[list(f)].sum(0).any() and c.product(list(f)) for f in itertools.combinations_with_replacement(comp, n)):
                found[str(m["hid"]), n] += 1
    print(c.d["key"], "neutral multiplets by hidden label:", dict(kinds))
    print("   with an invariant made of the multiplet alone (label, degree): number of multiplets", dict(found), f"{R.memory():.0f} MB", flush=True)
