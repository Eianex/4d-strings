# ruff: noqa: E501
r"""Can a further symmetry of order 2 or 3 leave fewer F equations than unknowns when the full class-0 set has too many?  (task relations-4, part 3)

For every character chi of order N of the charges (W of value w): vevs only on the class-0 fields with chi = 0; the fields X of class t with chi different from w then have F = 0 at every degree.
Counted as in relations4_count.py.  Kept: D = 0 with every charge broken (all hidden generators), as many mass terms from W for every kind of field as the full set, and all three eigenvalues of each Yukawa matrix.
Run: python FILE DEFS CACHE HIDDEN SCRATCH KEYS N OUT.jsonl MOST [CHARACTERS]
"""

import json
import sys
import time

import numpy as np
from relations3_hidden import dterms, load
from relations3_order9 import HU, Content, L
from relations4_count import count
from relations4_light import judge, left
from relations4_minors import study


def characters(n, N):
    for s in range(0, N**n, 1 << 18):
        k = np.arange(s, min(N**n, s + (1 << 18)))
        yield (k[:, None] // N ** np.arange(n)) % N


def main(defs, cache, hidden, tmp, keys, N, out, most, each="2"):
    cs, N = {r["key"]: r for r in map(json.loads, open(cache))}, int(N)
    for h in map(json.loads, open(hidden)):
        if h["key"] not in keys.split(","):
            continue
        t0 = time.time()
        r = cs[h["key"]]
        ct, c, seen = load(defs, h["key"], tmp), Content(r), []
        co, d, w = np.array(r["co"]), np.array(r["div"]), np.array(r["w"])
        free = np.flatnonzero(d == 0)
        for z in h["kept"]:
            if z["D"] != "every charge broken" or z["zero"] in seen or judge(left(c, np.array(z["x"])), z["classes"])[0] != "kept" or len(seen) >= int(each):
                continue
            seen.append(z["zero"])
            on, X = np.array(z["zero"]), np.array(z["class t"])
            v = c.co[:, c.free] @ np.array(z["x"]) + 3 * c.s * c.co[:, c.tors[0]]
            ud = [[i for i, t in enumerate(c.type) if t == q and (v[i] - k) % 9 == 0] for q, k in ((HU, z["classes"][5]), (L, z["classes"][6]))]
            full = study(ct.m, list(on), *ud)
            rk = {k: q[0] for k, q in full["masses by kind"].items()}
            best, done = [], set()
            for x in characters(len(free), N):
                a, b = (co[on][:, free] @ x.T) % N, (co[X][:, free] @ x.T - w[free] @ x.T) % N
                n0, nf = (a == 0).sum(0), (b == 0).sum(0)
                for i in np.argsort(nf - n0, kind="stable")[: 50 * int(most)]:
                    s = tuple(on[a[:, i] == 0].tolist())
                    if s not in done and len(s) > 15:
                        done.add(s)
                        best.append((int(nf[i] - n0[i]), s, tuple(X[b[:, i] == 0].tolist())))
            best.sort(key=lambda q: (q[0], -len(q[1])))
            tally = {"too few charges": 0, "D": 0, "masses": 0}
            good = []
            for _, s, xs in best[: 20 * int(most)]:
                pos = [[int(j) for j in ct.neu].index(j) for j in s]
                if np.linalg.matrix_rank(ct.dq[pos], 1e-8) < np.linalg.matrix_rank(ct.dq, 1e-8):
                    tally["too few charges"] += 1
                    continue
                if dterms(ct, pos, 3)[0] > 1e-18:
                    tally["D"] += 1
                    continue
                try:
                    e = study(ct.m, list(s), *ud)
                except ValueError:
                    tally["masses"] += 1
                    continue
                if any(e["masses by kind"].get(k, [0])[0] < q for k, q in rk.items()) or any(None in e[k]["eigenvalues"] for k in ("up", "down", "lepton") if None not in full[k]["eigenvalues"]):
                    tally["masses"] += 1
                    continue
                o = count(ct, list(s), xs)
                good.append({"key": h["key"], "from K": z["from K"], "character": len(seen) - 1, "N": N, "on": [ct.m.c.name[j] for j in s]} | o | {"Yukawas": {k: e[k]["eigenvalues"] for k in ("up", "down", "lepton")}, "masses by kind": e["masses by kind"]})
                if len(good) >= int(most):
                    break
            good.sort(key=lambda q: -q["unknowns - equations"])
            print(h["key"], z["from K"], "character", len(seen) - 1, "subsets", len(best), tally, f"{time.time() - t0:.0f} s", flush=True)
            for o in good[:3]:
                print("   ", {k: o[k] for k in ("vevs", "unknowns", "equations", "unknowns - equations", "Yukawas", "masses by kind")}, list(o["first degree of each F"].values()), flush=True)
            with open(out, "a") as f:
                for o in good:
                    f.write(json.dumps(o) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
