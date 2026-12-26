# ruff: noqa: E501
"""Exchange of colour triplets under a matter parity, by phases only, for every set of vevs (task wide2-filters).

A triplet T (type of d-bar conjugate) couples to Q Q and u e, its partner to Q L and u d. With a matter parity (Q, u, d, e, L odd, Higgses even, up to the centre of SU(2)) these couplings need the triplet to be even,
so a character with no even triplet on one of the two sides forbids the exchange with all numbers of vevs. Otherwise the symmetry allows it: nothing is said about its size.
An exact Z3 (baryon triality or B + L - 2Y) forbids it always: the exchange changes B and L by one unit, charge 1 or 2 mod 3.
Run: python wide2_filters_run.py run TREE wide2_filters_triplets KEYS
"""

import json
from collections import Counter

import a2cubed_51_check_rules as ru
import a2cubed_filters_all as al
import a2cubed_filters_protect as pr
import numpy as np
from wide2_filters_ceiling import general


def main(keys):
    ce = general()
    rows = json.loads((ru.DATA / "a2cubed_filters_all.json").read_text(encoding="utf8"))
    for key in keys.split(","):
        v = pr.Vac(key)
        c, out = v.c, Counter()
        bar, d = ru.legs(v.ru, "db d")
        for line, s in rows[key]["symmetries"]["matter parity"].items():
            if line != "D = 0, top":
                continue
            for chi in s["chi"]:
                val, _ = al.even(c, np.array(chi), 2)
                ph, x = ce.phases(c, val, 2), {q: int(val[i]) for q, i in c.top.items()}
                assert (ph["Q"] + ph["L"]) % 2 == (ph["u"] + ph["d"]) % 2 == (ph["u"] + ph["e"]) % 2 == 0, ph
                out[sum(x[a] == 0 for a, _ in bar), sum(x[a] == 0 for a, _ in d)] += 1
        print(key, "characters by (even d-bar, even d):", dict(out), "of", (len(bar), len(d)), flush=True)
