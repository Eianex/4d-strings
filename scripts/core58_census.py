"""core-58 (R932-R933): catalogues and the plane-2 R-symmetry census of P47, P50a, P50b under
the literature selection rules (core_fiftyeight "lit", "lit5") versus the old "H" and "R".

    python scripts/core58_census.py 7 local/core58/census_d7.json

Writes, per model and rule set: terms by degree, the r-symmetry residual by degree (N r = 1 on
the p = 0 terms), the corrected plane-2 sums, and the catalogue terms (variable index tuples
with their allowed p) for later use by scripts/core58_search.py.
"""

import json
import sys
import time
from collections import Counter

from strings4d import core_fiftyeight as c58


def main(dmax, out, rule_sets=("H", "R", "lit", "lit5")):
    res = {}
    for name in c58.MODELS:
        res[name] = {}
        for rules in rule_sets:
            t0 = time.time()
            cat = c58.catalogue(name, dmax, 3, rules)
            res[name][rules] = {
                "by_degree": dict(sorted(Counter(len(t) for t, _ in cat["terms"]).items())),
                "r_residual": c58.r_symmetry(cat),
                "r2_corrected": {f"{d}:{s}": n for (d, s), n in c58.r2_census(cat).items()},
                "terms": [[list(t), ps] for t, ps in cat["terms"]],
                "seconds": round(time.time() - t0, 1)}
            print(name, rules, res[name][rules]["by_degree"],
                  {d: f"{v:.2g}" for d, v in res[name][rules]["r_residual"].items()},
                  res[name][rules]["seconds"], flush=True)
            json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2])
