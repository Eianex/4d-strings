"""Front A-10 (R1171): reproduce the MILP vacuum scan of model B (seed 1, 400 objectives).

Usage: PYTHONPATH=src python scripts/front_a10_scan.py [n_obj] [out.json]
About 40 s for the spectrum, 1 min for the directions and ~25 min for the scan (one CPU).
Prints the status counts, how many flat vacua have each kind of Yukawa, and the best vacua.
"""
from __future__ import annotations

import json
import sys
from collections import Counter

from strings4d import front_a8 as f8
from strings4d import front_a10 as fa


def main(argv: list[str]) -> int:
    n_obj = int(argv[1]) if len(argv) > 1 else 400
    out = argv[2] if len(argv) > 2 else None
    st, s, ph = f8.model_b()
    roots = fa.all_roots()
    t20 = fa.t20_state(st, ph)
    sups = fa.d_flat_directions_milp(st, s, n_obj=n_obj, seed=1, must=(t20,), roots=roots)
    res = fa.scan(st, s, ph, sups, roots=roots)
    print("directions", len(sups), Counter(r["status"] for r in res))
    flat = [r for r in res if r["status"] == "flat"]

    def full(r, k):
        return any(all(v is not None for v in o) for o in r["yuk"][k].values())

    def anyy(r, k):
        return any(o[0] is not None for o in r["yuk"][k].values())

    print("flat", len(flat), "off-diagonal safe", sum(r["offdiag_safe"] for r in flat))
    for k in "ude":
        print(k, "some family", sum(anyy(r, k) for r in flat), "three families",
              sum(full(r, k) for r in flat))
    print("(u rank, Q rank, u rank without R)", Counter(r["uq_rank"] for r in flat))
    nine = [r for r in flat if all(full(r, k) for k in "ude")]
    print("all nine Yukawas", len(nine))
    for r in nine:
        print(" ", r["vevs"], {k: r["yuk"][k] for k in "ude"})
    if out:
        with open(out, "w") as f:
            json.dump([{k: (str(v) if k == "yuk" else v) for k, v in r.items()} for r in res], f)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
