# ruff: noqa: E501
r"""Order 9 with up to four pairs from K in the 205 stored contents (task relations-6): reads the output of relations3_order9.py CACHE OUT KEYS 4 and keeps the patterns with mu from K, no dangerous operator in W and D = 0 with every charge broken.

k = n_Q + n_d + 4 n_8 - n_L - n_e - n_W,  l = n_Q - n_u - n_d + n_L - 3 n_8 + 2 n_W  (R8442).  Order 9 needs k = 1 and l = 0 or 2 mod 3; order 3 needs k = l = 1 mod 3.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT.jsonl ...   (data/relations6_order9.json)
"""

import json
import sys

from relations6 import DATA

K = {"Q": 1, "u": 0, "d": 1, "L": -1, "e": -1, "(0, 0, 2, 0)": -1, "(1, 1, 0, 0)": 4}
ELL = {"Q": 1, "u": -1, "d": -1, "L": 1, "e": 0, "(0, 0, 2, 0)": 2, "(1, 1, 0, 0)": -3}


def main(*files):
    keep, seen = {}, set()
    for r in (json.loads(z) for f in files for z in open(f)):
        seen.add(r["key"])
        for p, mu, bad, flat, _ in r["table"]:
            if mu == "mu K" and not bad and flat == "every charge broken":
                keep.setdefault(p, set()).add(r["key"])
    rows, other = [], 0
    for p, v in keep.items():
        n = json.loads(p)
        if set(n) - set(K):
            other += 1                                                           # pairs of other kinds (exotic charges)
            continue
        rows.append({"pairs from K": n, "k": sum(K[a] * b for a, b in n.items()), "l": sum(ELL[a] * b for a, b in n.items()), "contents": sorted(v)})
    rows.sort(key=lambda r: (abs(r["k"] - 1), abs(r["l"]), str(r["pairs from K"])))
    out = {"note": __doc__, "contents scanned": len(seen), "patterns with other kinds of pair, not used": other, "patterns with k = l = 1 mod 3": sum(r["k"] % 3 == r["l"] % 3 == 1 for r in rows), "patterns of order 9": [r for r in rows if r["k"] % 3 == 1 and r["l"] % 3 != 1], "patterns that break k = 1 mod 3": sum(r["k"] % 3 != 1 for r in rows), "rows": rows}
    print({k: v for k, v in out.items() if k not in ("note", "rows")})
    for r in rows:
        if r["k"] == 1:
            print(r["pairs from K"], r["l"], len(r["contents"]))
    (DATA / "relations6_order9.json").write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    main(*sys.argv[1:])
