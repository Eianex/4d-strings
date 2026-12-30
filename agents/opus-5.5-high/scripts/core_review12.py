# ruff: noqa: E501, E741, N803, N806
"""core-review12: readings of core_filter70.py that rested on a sample, looked at whole.

all DIR n ... : every set of even fields (not 12) of the readings n, for each protection with harmless extra pairs: least number of
                extra pairs without mass, and what the protection forbids (dimension four: Q L d, u d d; dimension five: Q Q Q L, u u d e)
signs         : commuting groups of right turns in which every element has SOME signs with a whole sum but no common signs exist

DIR must hold readings.json and sym*.npy written by `core_filter70.py build DIR` and `core_filter70.py again DIR`.
"""

import json
import sys
import time
from collections import Counter
from itertools import combinations, product
from math import gcd
from pathlib import Path


def every(D, *ns):
    import core_filter70 as C
    R, t0 = json.load(open(D / "readings.json")), time.time()
    for n in map(int, ns):
        M = C.get(R[n])
        M.top = {int(M.at["Hu-"][h]) for _, _, h in M.cubic(M.at["Q+"], M.at["u"], M.at["Hu-"])}
        T = C.Case(M, n, D)
        for nm in ("matter parity alone", "baryon triality alone", "baryon and lepton triality"):
            k, res = C.route(T, C.ROUTES[nm], 10**6)
            if not k["safe"]:
                continue
            lost = Counter(r[0] for r in res)
            law = Counter(str({x: r[2][x] for x in ("QLd", "udd", "QQQL", "uude")}) for r in res)
            print(n, R[n]["tag"], R[n]["small"], nm, "| safe", k["safe"], "looked", len(res), "| pairs without mass: cases", dict(sorted(lost.items())),
                  "| allowed", dict(law), "| worst kinds", {a: c for a, c in res[0][4].items() if c[1]}, round(time.time() - t0), "s", flush=True)


def signs():
    S = [(1, 1, 1), (-1, 1, 1), (1, -1, 1), (1, 1, -1)]
    for n in (2, 3, 4, 6, 8, 12):
        def whole(v, n=n):
            e = sorted([x % n for x in v] + [-x % n for x in v])
            return all(sorted(u * x % n for x in e) == e for u in range(1, n) if gcd(u, n) == 1)
        ok = lambda s, v, n=n: sum(a * b for a, b in zip(s, v, strict=True)) % n == 0      # noqa: E731
        V = [v for v in product(range(n), repeat=3) if any(v) and whole(v) and any(ok(s, v) for s in S)]
        good, bad = {(0, 0, 0), *V}, set()
        for a, b in combinations(V, 2):
            if not any(ok(s, a) and ok(s, b) for s in S):
                H = frozenset(tuple((i * x + j * y) % n for x, y in zip(a, b, strict=True)) for i in range(n) for j in range(n))
                if good >= H:
                    bad.add(H)
        print("order", n, "| turns", len(V), "| groups without common signs", len(bad))


if __name__ == "__main__":
    signs() if sys.argv[1] == "signs" else every(Path(sys.argv[2]), *sys.argv[3:])
