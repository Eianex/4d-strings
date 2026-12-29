# ruff: noqa: E402, E501, I001
"""The best strings of guarded-build in the independent engine of m33_engine.py: second code for spectrum, signs and cubic terms  (task guarded-build, step 3)

G1: V = (17, 0, 43, 73, 72, 1);  G2: V = (17, 0, 43, 75, 26, 1);  G3: V = (17, 0, 43, 23, 72, 3);  G4: V = (18, 0, 52, 34, 51, 2), all on N(D4^6) minus A2.  Internal names only.
Run: python guarded_build_engine.py G1|G2|G3|G4
"""
import json
import sys
from pathlib import Path

import m33_engine as ME

V = {"G1": (17, 0, 43, 73, 72, 1), "G2": (17, 0, 43, 75, 26, 1), "G3": (17, 0, 43, 23, 72, 3), "G4": (18, 0, 52, 34, 51, 2)}
for k, v in V.items():
    ME.SHIFT[k], ME.NAME[k], ME.TAG[k] = v, "D4^5", "d4"
ME.CACHE = Path("/tmp/guarded-build")
_old = ME.entry


def entry(name="G1"):
    if name not in V:
        return _old(name)
    o = next(o for o in json.loads((ME.DATA / "guarded_build_lists.json").read_text())["rows"] if tuple(o["V"]) == V[name])
    return dict(o, y=[round(x * 60) / 60 for x in o["y"]], confining=[], z=[0] * 40)


ME.entry = entry

if __name__ == "__main__":
    from collections import Counter
    from sixth_susy_engine import cubics
    nm = sys.argv[1]
    s = ME.New(nm)
    M, _, _, perm = ME.coordinates(s)
    c = {tuple(sorted(int(perm[i]) for i in t)) for t in cubics(M.ch)}
    print(nm, V[nm], "fields", len(s.P), "stored", len(M.P), "matched", int((perm >= 0).sum()), "k_Y", 2 * s.Y @ s.Y)
    print("signs (violation, identities)", s.gauge_check(), "cubic terms", len(s.triples), "stored", len(c), "same list", c == set(s.triples))
    d = {"1": 1, "3": 3, "3b": 3}
    print({k: v / d[k[0]] / k[1] for k, v in sorted(Counter(s.kind).items(), key=str)})
