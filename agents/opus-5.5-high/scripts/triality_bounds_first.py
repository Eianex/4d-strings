# ruff: noqa: E501
"""First real order of single mass or Yukawa entries beyond the files of triality_bounds_terms.py (triality-bounds): all rules, every invariant field on, orders KMIN to KMAX.

`none up to K` is exact (all monomials are enumerated). Run: python FILE DEFS.json a2cubed_wide.json CLASSES.json OUT.jsonl KMIN KMAX SECONDS KEY:CLASS:a,b[,c] ...
"""

import json
import os
import sys
import time

import a2cubed_check_models as cm
import protected_two_fzero as fz
import triality_bounds_terms as tt


def main(defs, wide, classes, out, k0, k1, seconds, *which):
    fz.watch(float(os.environ.get("CAP", 118)))
    last = None
    for w in which:
        key, c, e = w.split(":")
        if last != (key, c):
            m = tt.setup(defs, wide, classes, key, int(c))
            t, last = tt.Orders(m), (key, c)
            idx = {m.name(i): i for i in range(len(m.g.comp))}
        ids, t0 = tuple(idx[x] for x in e.split(",")), time.time()
        assert m.ok(*ids)
        got, k = [], int(k0) - 1
        while not got and k < int(k1) and time.time() - t0 < float(seconds):
            k += 1
            got = t(ids, k, k)
        r = {"key": key, "class": int(c), "entry": e, "searched": [int(k0), k], "first order": got[0][0] if got else None, "supports": [[o, [m.name(m.vev[i]) for i in sorted(s)]] for o, s in got]}
        with open(out, "a", encoding="utf8", newline="\n") as fo:
            fo.write(json.dumps(r, separators=(",", ":")) + "\n")
        print(key, c, e, "searched", r["searched"], "first order", r["first order"], "supports", len(got), r["supports"][:1], f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
